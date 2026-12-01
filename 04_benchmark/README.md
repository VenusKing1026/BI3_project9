# TCR 持续扩增检测 benchmark

本目录用团队模拟数据比较三种方法检测持续扩增克隆（`sustained_up`）的能力。DP 直接读取预计算的切点 CSV，CloneTrack-style 和 Fold change 从同一批受试者的逐访视计数打分。正式流程使用 Fisher + BH 版 DP 预测。

## 四个脚本

| 文件 | 职责 |
|---|---|
| [data_io.py](data_io.py) | 读取模拟 ZIP 和切点 CSV，核对 subject、克隆标识及观测次数，将多个切点汇总成克隆级判定。 |
| [benchmark_functions.py](benchmark_functions.py) | 计算 CloneTrack-style 和 Fold change 分数，校准阈值、处理同分，并计算混淆矩阵与检测指标。 |
| [run_benchmark.py](run_benchmark.py) | 在 dev 校准，在 validation 评估，输出每种方法在各场景的结果。 |
| [plot_results.py](plot_results.py) | 从结果 CSV 生成主结果图和各场景 Recall 图，可以独立重画。 |

## 准备输入

以下命令从仓库根目录运行。请先将这两个团队输入文件放到根目录，或在命令中替换为实际路径。

- `train_dp_fisher_bh.csv` 提供切点预测。每行对应一个候选切点，正式版按 `p_value_bh <= 0.05` 筛选。克隆由 `subject_id`、`cdr3_nt`、`v_gene` 和 `j_gene` 联合标识。输入应覆盖完整的开发与验证队列，并使用同一个 penalty。
- `CTMS1_team_simulated.zip` 提供对应的真值、克隆全集、测序深度和计数。脚本读取 `benchmark_manifest.tsv`、`samples.tsv`、`clonotype_counts.tsv`、`truth.tsv`，支持位于 ZIP 根目录的 train 数据或合并包内的 `simulated data/train/`。

## 运行与绘图

使用 Python 3.12，在仓库根目录执行：

```bash
python -m pip install -r 04_benchmark/requirements.txt
python 04_benchmark/run_benchmark.py train_dp_fisher_bh.csv CTMS1_team_simulated.zip 04_benchmark/results/train_dp_fisher_bh_validation.csv --bh-alpha 0.05
python 04_benchmark/plot_results.py 04_benchmark/results/train_dp_fisher_bh_validation.csv --output-dir 04_benchmark/results/fisher_bh
```

正式版运行时请显式传入 `--bh-alpha 0.05`。省略筛选选项时，脚本会将每个候选切点都纳入判定。历史 Holm 文件可用 `--holm-alpha 0.05` 读取其 `p_value_holm` 列，两个选项互斥。

## 评估口径

1. **DP 判阳。** 一个克隆只要有一个切点通过筛选，即记为阳性。模拟克隆全集中没有通过切点的克隆记为阴性预测，从而保留完整分母。
2. **Dev 校准。** 在 `dev_` 受试者的 `null_fixed` 和 `null_ctms` 场景中测量 DP 的逐克隆 FPR，并以此为共同目标，为两条 baseline 分别选择阈值。CloneTrack-style 取各随访相对 baseline 的最小原始 Fisher p 值，Fold change 使用相邻两次随访均支持的扩增倍数。边界同分按校准概率和可复现的哈希规则判定。
3. **Validation 评估。** 固定阈值和同分规则，在 `validation_` 受试者上按场景合计 TP、FP、FN、TN。Recall = TP/(TP+FN)，Precision = TP/(TP+FP)，FPR = FP/(FP+TN)。混合场景中，其他真实变化也属于 `sustained_up` 终点的负类。纯 null FPR 则专指所有克隆频率均恒定时的误报率。

## 输出

- `train_dp_fisher_bh_validation.csv`：正式数据产生 33 行（3 种方法 × 11 个场景）。`target_fpr` 和 `dev_null_fpr` 记录开发集目标与实测值，`endpoint_fpr`、`recall`、`precision` 为该行 validation 场景的指标。分母为零时留空。
- `validation_summary.png`：合并两个 validation 纯 null 场景的 FPR，以及 `mixed_ctms` 场景的 Recall 和 Precision。
- `validation_recall_by_scenario.png`：对含有持续扩增真阳性的场景，分别比较三种方法的 Recall。
