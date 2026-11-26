# Project 9 benchmark 交接

以下命令从工作区根目录运行。Python 3.12 可使用本目录固定的 NumPy、SciPy 和 Matplotlib 版本。CloneTrack 快照需要旧版 SciPy 提供的 `binom_test`。

```powershell
python -m pip install -r benchmark/requirements.txt
python -m benchmark.run_benchmark --smoke
python -m benchmark.run_benchmark --smoke --methods fold_change
python -m benchmark.run_benchmark --input prepared_cohorts.json --output outputs/results.json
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
| `run_benchmark.py` | 从准备好的队列 JSON 运行两条基线，保存软件版本、阈值、测试集指标和独立重复汇总。 |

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

两队列使用独立种子和唯一重复 ID，各自应包含全稳定重复。基线校准用全稳定调参重复，给每个重复相同权重。fold change 在校准时保留至少 2 倍的要求，CloneTrack 保留 `p < 1`。零假阳性分数与边界并列可能导致实际 FPR 低于 5%。输出分别报告稳定重复的 FPR 和有信号重复的检测表现。`--smoke` 使用固定的手写计数，适用于验证数据流。

## 已验证

- 用手算案例和 60 组随机小输入检查穷举结果。用 60 组随机输入检查变化点的一对一匹配。
- 用同一份小样本比较 CloneTrack 原生 Adaptive TSV 和计数适配器的 p 值，并直接用 SciPy Fisher 检验核对两层校正。
- 跑通两条基线的 smoke，以及 fold change 的准备好队列 JSON 输入。用示例结果生成并读取了三种 PNG 图。
- 验证环境为 Python 3.12.14、NumPy 1.26.4、SciPy 1.11.4、Matplotlib 3.8.4。

## 待完成的关键接线

1. **等 `data.py` 和 `simulate.py`。** 将归一化数据、模拟真值和种子接到上述队列接口。接入真实采样时间与缺失样本索引，按实验场景生成分层结果，并运行正式的调参和留出场景网格。
2. **接通团队仓库的 DP。** 团队仓库已有 `01_project/src/DP.py` 和 `cost.py`，详细阻塞如下。DP 跑通后，将最小化的固定惩罚 cost 取负，连同新段起始索引传给 `check_dp`。随后用稳定模拟校准完整 DP 搜索的零分布，选择惩罚参数，确定持续扩增判定和跨克隆校正规则。
3. **接入定位、计时和绘图运行。** `match_change_points` 接受已观测时间点索引。正式定位需要真值和 DP 边界。CloneTrack 的检测时刻代理需要先确定规则。计时模块目前由调用方传入操作，最后需在相同场景里批量测量三种方法并区分解析、转换和算法时间。绘图行接口为 `series/fpr/recall`、`series/errors/recall` 和 `series/clones/median_seconds/q1_seconds/q3_seconds`。
4. **真实数据扩展。** 核实可用的纵向样本、克隆级计数、计数单位和总量后，再转换为共同接口。

### 团队仓库 DP 对接核对

核对的是团队仓库 `main` 的 `d2e41a9`。[DP.py](https://github.com/VenusKing1026/BI3_project9/blob/d2e41a911cda1819a226042e19020c16d6f83764/01_project/src/DP.py) · [cost.py](https://github.com/VenusKing1026/BI3_project9/blob/d2e41a911cda1819a226042e19020c16d6f83764/01_project/src/cost.py)

- DP 入口接收按时间排序的单克隆 DataFrame，返回从 0 开始的变化点位置。当前只返回位置。对照测试还需要最优目标值，持续扩增判定还需要分段频率或从原计数重算。
- `DP.py` 依赖 `segment_cost` 和 `penalty.get_penalty`，此提交尚缺这两个接口。类内的 `get_seg` 也被当前递推当作模块级函数调用。
- 已核验 `get_seg_binomial(K, N)` 的单段 cost 和本地 oracle 的单段对数似然取负一致。现有 oracle 的验收范围是每个变化点使用固定非负惩罚的普通二项模型。对于依赖整条分段的惩罚，需要单独定义目标并验证 DP 递推能否维持全局最优。

