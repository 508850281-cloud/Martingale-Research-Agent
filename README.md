# 有限鞅市场中的最坏模型切换

《人工智能与数学》课程项目 · [期末汇报 PPT（25 页）](期末汇报-有限鞅市场中的最坏模型切换.pptx)

已知两个观察日各自的价格分布，联合分布仍可能不唯一。卖方要在所有满足鞅条件的联合概率表中找出平均赔付最高的一张。当合约对大幅价格变动的权重改变时，原表能沿用到哪里？

$$
V(p)=\max_{\pi\ge 0}\sum_{i,j}\pi_{ij}|y_j-x_i|^p,\qquad 1<p<2
$$

约束为每行的概率和等于 $\mu_i$，每列的概率和等于 $\nu_j$，每行还须满足 $\sum_j y_j\pi_{ij}=x_i\mu_i$。如果另一张表只在某一点追平，原表仍能用于定价。出现严格反超时才必须换表

[研究日志（6 章，41 条）](docs/README.md) · [11 份市场输入](examples/) · [六组实验结果与证书](results/) · [市场 D 的换表清单](results/g06_schedule/pricing_schedule_D.json)

## 研究问题与阶段性结果

Jourdain 与 Shao 的论文 [Non-decreasing martingale couplings](https://doi.org/10.1051/ps/2024012) 讨论了幂次支付下鞅耦合的最优性。受此启发，本项目固定两期边际，研究整个指数区间上最优模型集合的变化，并进一步考察卖方手中的模型何时必须更换

- **一般结论**　将联合概率表的可行域视为有界多面体，结合顶点收益差的零点上界，证明相容有限市场只有有限个临界指数。对候选点，用线性规划对偶与矩阵秩判断最优集合是否变化
- **实例结果**　市场 D 在区间内需要换表两次。对同一组价格位置下的相容正边际，进一步给出一次或两次换表的分类
- **尚未解决**　有限性本身没有给出找全所有临界点的通用算法。未知位置的纯相切和极窄反超仍可能导致部分区间无法认证

汇报中第 1–4 页介绍问题，第 5–12 页介绍 Agent 开发与分工，第 13–22 页展示数学方法和结果，第 23–24 页说明剩余问题

## 快速复现 PPT 第 22 页

在仓库根目录运行以下命令。已在 Python 3.13、NumPy 2.4.4、SciPy 1.17.1 环境验证。SciPy 通过 linprog 调用 HiGHS，以下演示不需要大模型 API、GPU 或额外数据文件

```bash
python -m pip install -r requirements.txt
cd 研究工具
python -B demo_D.py
```

[市场 D 演示](研究工具/demo_D.py) 计算换表区间，用独立枚举得到的顶点编号核对结果。编号从 0 开始，显示的指数是隔离区间中点的六位小数近似

```text
Market D: 5 -> 2 -> 1
Switches: 1.384698, 1.826671
```

同一目录下还可以运行两个不依赖外部文件的早期算例

```bash
python -B -m g01_probe.critical_exponent_example
python -B -m g01_probe.critical_exponent_2x4
```

## Agent 如何工作

项目在 Codex 中使用[研究规则](AGENTS.md)和[金融数学技能](.agents/skills/martingale-critical-exponent/SKILL.md)，借鉴 Moonshine 的子目标分解、反例与失败复盘方法。Codex 根据问题选择动作，Python 工具返回数值线索、数学核验结果或尚未解决的区间。[Moonshine 适配](研究工具/moonshine_extension/)是可选的离线测试，需另装教师版 Moonshine

## 代码与 PPT 第 6 页的对应关系

[统一入口](研究工具/critical_agent_tool.py) 保留输入校验、凸序检查与动作分派。各组通过 Python 包互相引用，用同一套市场定义和数学判据

| 功能目录 | 研究动作 | 用途 |
|---|---|---|
| [01 数值探测与解析核验](研究工具/g01_probe/) | `probe`、`certify` | 比较区间两端的表，核验指定 2×4 市场族的 L < U 条件 |
| [02 候选搜索与核验](研究工具/g02_search/) | `discover`、`judge`、`trace` | 枚举小市场、判断单根、追踪全区间最优面 |
| [03 全局最优判断](研究工具/g03_optimality/) | `check_support`、`lock_face` | 检查候选表是否同时最优，确定容纳最优解的可行面 |
| [04 上界与邻近市场搜索](研究工具/g04_bounds/) | `line_upper`、`line_bound`、`neighbor_search` | 在两行市场收紧候选上界，用邻近市场提供线索并回到原市场核验 |
| [05 模型失效判断](研究工具/g05_first_loss/) | `first_loss`、`first_loss_local` | 从给定指数出发，检查旧表向左或向右能沿用到哪里 |
| [06 区间证明与输出](研究工具/g06_schedule/) | `amgm_interval`、`pricing_schedule` | 尝试证明区间非负，按严格反超输出换表清单 |

## 使用自己的市场数据

将下列内容保存为 `研究工具/market.json`。价格须严格递增、非负，两组概率分别为正、和为 1，均价相等且满足凸序。分数建议用字符串表示

```json
{"x":[1,2,3],"mu":["1/3","1/3","1/3"],"y":[0,1,7],"nu":["5/14","5/12","19/84"]}
```

在 `研究工具` 目录运行

```bash
python -B critical_agent_tool.py --action pricing_schedule --input market.json
python -B critical_agent_tool.py --action first_loss --input market.json --anchor 1.5
python -B critical_agent_tool.py --help
```

- `probe` 和 `certify` 还需 `candidate_interval`，例如 `[1.76,1.78]`。解析判据只适用于首日价格 1、2 等概率，次日价格 0、1、2、5 的相容市场中指定的根
- `judge` 还需候选区间与 `candidate_equation`，按“正变动幅度、系数”排列数对。`check_support` 另需 `candidate_models`，每张表按行展开。`amgm_interval` 使用候选区间和一张或两张候选表
- `first_loss_local` 支持 `--side left`、`right`、`both`。两个失效动作都可用 `model` 提供展平的原表
- `numerical_probe` 仅报告端点现象。`certified` 限于该动作覆盖的命题。`proof_needed` 表示还有证明缺口，不能据此排除遗漏。任意有限市场中未知相切点的自动完备搜索仍待解决


## 复核历史实验

以下命令均在 `研究工具` 下执行。[输入索引](examples/README.md) 说明各市场适用的动作，[结果索引](results/README.md) 列出了数据来源及核验方法

```bash
python -B critical_agent_tool.py --action probe --input ../examples/critical_market_1.json
python -B critical_agent_tool.py --action certify --input ../examples/critical_market_1.json
python -B critical_agent_tool.py --action pricing_schedule --input ../examples/discovery_D.json
python -B -m g02_search.verify_discovery ../examples/discovery_D.json ../results/g02_search/discovery_D_result.json
python -B -m g06_schedule.verify_D_phases
python -B -m g06_schedule.verify_amgm_certificate --replay
```

多数命令将结果打印到终端。自行写文件的专项脚本把新结果保存在 `results/reruns/`，不会覆盖六组原始证书
