# Project 9 benchmark 交接

以下命令从工作区根目录运行。Python 3.12 可使用本目录固定的 NumPy、SciPy 和 Matplotlib 版本。CloneTrack 快照需要旧版 SciPy 提供的 `binom_test`。

```powershell
python -m pip install -r 04_benchmark/requirements.txt
python -m 04_benchmark.run_benchmark --smoke
python -m 04_benchmark.run_benchmark --smoke --methods fold_change
python -m 04_benchmark.run_benchmark --input prepared_cohorts.json --output outputs/results.json
```

## 已有入口

| 模块 | 当前可用功能 |
|---|---|
| `brute_force.py` | 独立枚举最多 12 个已观测时间点的分段，返回最大目标值及容差内的全部最优边界。`check_dp` 检查单个结果，`verify_dp` 接受 DP 回调并生成固定案例和随机案例的对照结果表。边界是从 0 开始的新段首样本索引。 |
| `fold_change.py` | 返回时间点级频率倍数和持续扩增分数。分数为每对相邻后续样本的较小 FC，再取所有相邻对中的最大值。零基线默认用 0.5 个计数替代。 |
| `clonetrack_adapter.py` | 调用工作区固定快照的纵向 Fisher 检验。可通过 `prepare_clonetrack` 和 `score_clonetrack` 分别计时。 |
| `calibrate.py` | 用稳定克隆的分数选择校准 FPR 不高于目标的阈值。同分同时进入。JSON 中阈值 `null` 表示保留所有符合最低判定条件的克隆。提供经验 p 值和 BH 校正函数供 DP 接入。 |
| `evaluate.py` | 计算混淆矩阵、precision、recall、F1、FPR、PR 曲线和阶梯积分 AUPRC。提供一对一变化点匹配，以及按独立重复 bootstrap 得到的中位数区间。 |
| `timing.py` | 预热后重复计时，返回中位数和四分位数。可选内存指标是 Python 分配峰值。 |
| `plot_results.py` | 从结果行绘制 recall–FPR、变化点误差与召回率、运行时间图。 |
| `run_benchmark.py` | 从队列 JSON 或模拟 ZIP 运行三种主比较方法，保存软件版本、阈值、测试集指标和独立重复汇总。 |

## 数据接口

输入 JSON 顶层包含 `tuning` 和 `held_out` 两个列表。每个列表元素是一个独立模拟受试者的完整 repertoire，格式如下。

```json
{
  "replicate_id": "seed-17",
  "sample_counts": [{"A": 10, "B": 990}, {"A": 40, "B": 960}, {"A": 45, "B": 955}],
  "sample_totals": [1000, 1000, 1000],
  "labels": {"A": true, "B": false}
}
```

样本按采样顺序排列。整份缺失的样本由上游移除。已采样样本里没有出现的克隆默认计数为 0。背景克隆也应包含在 `sample_counts`，使整数计数之和等于对应的样本总量。`labels` 使用各方法共用的评估集合，每个克隆一个布尔标签。真实变化点和原始时间轴将在 DP 联调时接入。

两队列使用独立种子和唯一重复 ID，各自应包含全稳定重复。基线校准用全稳定调参重复，给每个重复相同权重。fold change 在校准时保留至少 2 倍的要求，CloneTrack 保留 `p < 1`。主比较按独立记录的可复现哈希抽取边界同分克隆。输出分别报告稳定重复的 FPR 和有信号重复的检测表现。`--smoke` 使用固定的手写计数，适用于验证数据流。

## 已验证

- 用手算案例和 60 组随机小输入检查穷举结果。用 60 组随机输入检查变化点的一对一匹配。
- 用同一份小样本比较 CloneTrack 原生 Adaptive TSV 和计数适配器的 p 值，并直接用 SciPy Fisher 检验核对两层校正。
- 跑通两条基线的 smoke，以及 fold change 的准备好队列 JSON 输入。用示例结果生成并读取了三种 PNG 图。
- 验证环境为 Python 3.12.14、NumPy 1.26.4、SciPy 1.11.4、Matplotlib 3.8.4。


## 团队数据主比较

从工作区根目录执行：

```powershell
python -m 04_benchmark.run_benchmark --zip-input 01_project/data/example/simulated_data.zip 01_project/data/example/simulated_data.zip --output 04_benchmark/results/team_matched_full.json
```

同一个 ZIP 含独立的 train/ 和 test/ 目录。输入来自团队仓库提交 43d3ea88 的 01_project/data/example/simulated_data.zip。176 个训练对象中使用 32 个纯零假设对象校准阈值。220 个测试对象涵盖 11 个场景。每个对象的 1000 个克隆都进入评估。共享 pair_id 的场景是配对模拟。

- DP 改编自同一提交的 01_project/src/DP.py、cost.py 和 penalty_log.py。按仓库代价函数使用合并计数的二项对数似然。初始化和递推使每增加一个切点只收取一次惩罚。预先固定系数 c=1，惩罚为 log(计划访视数)，按最优分段相对单段的惩罚后似然增益排序。DP 分数对上升和下降都敏感。
- clonetrack_style 使用各随访相对基线的最小原始双侧 Fisher p。采用团队 CloneTrack 快照的二倍扩增筛选与基线深度缩放。无证据的 p=1 不参与判阳。上游校正版本需要在 Python 路径上另行提供 CloneTrack 源码快照，可通过 --methods clonetrack 单独运行。
- fold_change 沿用持续两次随访的分数及至少两倍的门槛。每个方法都在纯零假设训练对象上针对 5% 逐克隆 FPR 单独选阈值。正证据边界同分使用冻结的概率及以方法、对象、克隆为键的 SHA-256 决策；tuning_fpr 和 held_out_mean_null_fpr 是实际观测值。这里没有对这些调用作跨克隆 FDR 控制。
- 主检测终点沿用既有代码的 sustained_up。其他轨迹即使有真实变化，也计入该特定终点的负类。全恒定对象用于报告零假设 FPR。preexisting_positive 和 preexisting_tp 只统计模拟基线真实频率大于零的持续扩增克隆。

## 从团队 DP 切点 CSV 运行 benchmark

```powershell
python -m 04_benchmark.csv_benchmark train_dp.csv PATH_TO_TEAM_SIMULATION.zip 04_benchmark/results/train_dp_validation.csv
```

CSV 提供固定 penalty 下的全部预测切点。运行时按 subject 和 clonotype 合并切点，并从完整 train manifest 与 truth 恢复分母。假定输入覆盖整个 split，缺行表示无预测切点。原始计数只用于 Fold change 与 CloneTrack-style 打分。DP 预测无需重新拟合。以 dev 的两个纯 null 场景测得的 DP FPR 为基准校准两条 baseline，冻结后对 validation 分场景汇总。阳性真值为 sustained_up，跨场景共享 pair_id 的记录应当作配对数据。旧的 run_benchmark 入口可用于复现历史拟合实验。

运行前将 PATH_TO_TEAM_SIMULATION.zip 替换为本地团队模拟数据包路径。
