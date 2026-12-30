---
name: martingale-critical-exponent
description: 给定两期有限鞅市场，搜索并隔离幂次支付的真实临界指数，或核验指定候选根。报告最优面、可复核运算及证明缺口。
---

# 有限鞅市场的临界指数

先读根目录 README.md 和 docs/README.md 中的历史研究记录，若已有 research_log.md，再查与输入相关的最新推导。下列 Python 命令以项目下的 `研究工具` 文件夹为工作目录，市场样例位于 `../examples/`，原始证书位于 `../results/`。可用其他市场文件替换示例输入。固定输入支撑和两期边际，写明要解决的是全区间搜索还是指定候选核验。市场 JSON 的字段与范例见 README.md。

全区间研究优先用 `python -B critical_agent_tool.py --action trace --input ../examples/discovery_F.json`，把输入换为所研究的市场。只用支撑和边际，按最优基的对偶松弛覆盖 (1,2)，以最优面上的幅度秩判据筛选真根。报告 certified 时的根数、隔离区间及两个秩；candidate_points 包含失效候选，regions 可能把同一最优面分段。proof_needed 表示全区间覆盖尚有缺口。小市场可用 --action discover 枚举独立对照，再用 python -m g02_search.verify_discovery 输入文件 枚举结果文件 复查该枚举证书。

已知一个候选的方程和括区时，用 --action judge，只核验该指定根。除市场数据外需提供 candidate_equation 和 candidate_interval。仅有区间或需要复现旧 2×4 解析证书时沿用以下步骤。

1. 用终端运行 `python critical_agent_tool.py --input "<市场文件路径>" --action probe`。核对退出状态，比较返回的两端最优概率表。两端同解仍可能在内部出现并列或切换，两端异解也不能定位指定的根。
2. 根据返回的 next_reason 写明尚待核验的判断，再对同一市场运行 `python critical_agent_tool.py --input "<市场文件路径>" --action certify`。如返回 certified_by_family_theorem，报告精确上下界、是否满足严格不等式及 scope。区间里的其他根需要各自的证明。
3. 如返回 proof_needed，指出不满足的定理假设或根隔离条件，把缺口写成可独立检验的子命题。输入或求解失败时读取错误原因，保留原市场条件。按项目 AGENTS.md 将实际动作、依据与结论状态追加到研究日志。

该流程沿用 Moonshine 的子目标分解、计算核验与失败定位思路。两个宿主共用项目的 Python 数学工具；Moonshine 入口在 moonshine_extension/critical-exponent/AGENT.md。
