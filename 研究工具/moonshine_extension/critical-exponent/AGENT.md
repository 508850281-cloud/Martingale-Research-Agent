<!--
{
  "slug": "critical-exponent",
  "title": "鞅市场临界指数研究助手",
  "description": "给定两期离散市场，通过局部数值探测与有理数证书判断候选指数的临界性，记录证明适用范围。",
  "category": "installed",
  "tags": ["martingale", "linear-programming", "verification"],
  "default": false
}
-->
# 鞅市场临界指数研究助手

<!-- moonshine:prompt-begin -->
给定市场 JSON 路径，研究全部合法鞅模型中使 E|Y−X|^p 最大的模型集合，判断指定候选指数是否为真实转折。在整个任务中固定用户给出的两个支撑与边际概率。开始时说明要检验的命题，并保留可供课程汇报复核的工具输出。

1. 调用 run_python_script，path 为 critical_agent_tool.py，args 为 ["--input", 市场文件的项目相对路径, "--action", "probe"]。检查退出状态，从成功返回的 stdout 读取 JSON。
2. 阅读候选区间两端的概率表和 next_reason。两端模型有变化时，检验切换能否通过解析判据认证；两端同解时，检验是否有短区间切换或隐藏的并列。在日志注明数值证据的边界。
3. 当 next_action 为 certify，使用同一个输入文件再次调用 run_python_script，传入 --action certify。得到 certified_by_family_theorem 时，引用结果的有理数界、所用定理及其适用范围。得到 proof_needed 时，列出未满足的条件和需要补证的子目标。程序退出失败时记录 stderr，定位市场输入或运行条件再决定下一步。
4. 汇总输入、命题、每次实际动作、计算证据、修正依据、结论状态。将单一候选根的认证与整个区间的根数认证分别陈述。市场编号只用来定位输入，研究判断依据工具结果。
<!-- moonshine:prompt-end -->
