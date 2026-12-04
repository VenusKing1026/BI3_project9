# TCR 持续扩增检测 benchmark

使用团队模拟数据比较 DP、CloneTrack-style 和 Adjacent Fold Change（FC）对持续扩增克隆（`sustained_up`）的检测表现。正式结果包含固定 2-fold 和按开发集 FPR 校准的两条 Adjacent FC 规则。

## DP 选型

在 `dev mixed_ctms` 上比较 16 个配置（Fisher 或 Bootstrap × linear 或 log × c 为 0.1、1、10 或 100）。候选切点统一按 `p_value_bh <= 0.05` 筛选。按 F1 优先、Precision 次之选型，同时记录 `dev` 两个纯 null 场景的克隆级 FPR。Fisher 和 Bootstrap 的 linear × 1 均得到 F1 20.57%、Precision 17.48% 和纯 null FPR 0.00625%（1/16,000）。并列时采用无需重采样的 Fisher 版，输入为 `train_fisher_linear_c1.csv`，有效 penalty 为 9。

在 `dev` 上用入选 DP 的实测 FPR 校准 CloneTrack-style 和 Adjacent FC。冻结规则后，在独立的 `validation` 受试者上统计各指标。CloneTrack-style 取随访与基线比较中的最小原始 Fisher p 值。Adjacent FC 比较相邻已观测访视，使用平滑频率 `(count + 0.5) / (depth + 1)`，取扩增和收缩中较大的倍数。两次计数均为零时，倍数记为 1。

## 复现正式比较

将预测参数设为目录，即可从候选配置开始复现。目录内的预测文件沿用 `train_fisher_linear_c1.csv` 或 `train_bootstrap_b1000_log_c0p1.csv` 的命名格式。程序先按开发集 F1、Precision、纯 null FPR 排序，前三项并列时优先 Fisher，再用入选文件运行 validation。开发集比较表 `dev_candidates.csv` 和验证集结果写在同一个输出目录。

```bash
python 04_benchmark/run_benchmark.py path/to/dp_candidates CTMS1_team_simulated.zip benchmark/results/batch_selection/validation.csv --bh-alpha 0.05
python 04_benchmark/plot_results.py benchmark/results/batch_selection/dev_candidates.csv --validation-csv benchmark/results/batch_selection/validation.csv
```

也可以直接传入已入选的预测文件：

从工作区根目录运行，使用 Python 3.12、SciPy 和 Pillow。预测 CSV 提供候选切点，模拟 ZIP 提供完整克隆名单、真值、逐访视计数和深度。建议使用包含 `change_points.tsv` 的团队 ZIP，以便计算定位误差。

```bash
python 04_benchmark/run_benchmark.py path/to/dp_candidates/train_fisher_linear_c1.csv CTMS1_team_simulated.zip benchmark/results/dp_config_selection/fisher_linear_c1/validation.csv --bh-alpha 0.05
```


## 输出与指标

- `validation.csv` 共 44 行，对应 4 条判定规则 × 11 个场景。包含 TP、FP、FN、TN、Recall、Precision、F1、场景内 FPR 和定位误差。汇总纯 null FPR 时合并 `null_fixed` 和 `null_ctms` 的 FP 和 TN。混合场景以 `sustained_up` 为阳性目标。
- `dp_sensitivity_12_configs.png` 读取 `dev_candidates.csv`，比较 c = 0.1、1、10 下 Linear/Log × Fisher/Bootstrap 的四项指标。纯 null FPR 合并两个纯 null 场景，其余指标使用开发集 `mixed_ctms`。绘图依赖 Pillow（10.1 或更新版本）。
- `validation_method_comparison.png` 读取 `validation.csv`，对比四种配置的纯 null FPR、Recall、Precision、F1 和定位误差。同一方法的 Precision 使用原色，F1 使用浅色。
- 定位误差是已检出且有定位真值的目标克隆，其首次预测边界与首次真实可观测边界之间的平均绝对访视编号差。CloneTrack-style 使用首次达到阈值的随访作为检测时间代理。无可评估目标时留空。

## DP 校验与性能测量

正式运行命令可额外传入 `--dp-source 01_project/src/DP.py --repeats 5`。程序输出 `dp_brute_force_validation.csv`，逐例对照穷举最优目标值和切点，并输出 `benchmark_runtime_memory.csv`。性能表记录 DP 候选切点搜索、两条 baseline 打分的耗时与 Python 峰值分配内存。DP 的 Fisher 与 BH 后处理时间未计入。

| 脚本 | 职责 |
|---|---|
| [data_io.py](data_io.py) | 读取预测、模拟队列与定位真值。 |
| [benchmark_functions.py](benchmark_functions.py) | baseline 打分、阈值校准、指标、穷举与计时函数。 |
| [run_benchmark.py](run_benchmark.py) | 加载入选的预测 CSV，运行 dev 校准、validation 比较及可选 DP 校验。 |
| [plot_results.py](plot_results.py) | 读取 dev_candidates.csv 和 validation.csv，生成参数敏感性图和验证集方法对比图。 |
