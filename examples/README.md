# 市场输入

每份文件给出两个观察日的价格 `x`、`y` 和对应概率 `mu`、`nu`。部分文件还指定候选方程、待检验的表或起始指数。保留分数字符串可避免预先舍入

| 输入 | 适合演示的内容 | 建议动作 |
|---|---|---|
| [市场 A](critical_market_1.json) 和 [市场 B](critical_market_2.json) | 固定价格，改变次日概率，核验同一个根在两市场是否有效 | `probe` → `certify`，A 还可用 `check_support` |
| [A](discovery_A.json)、[B](discovery_B.json)、[C](discovery_C.json) | 不预设候选位置，比较枚举和全区间追踪 | `discover`、`trace` |
| [D](discovery_D.json) | PPT 第 22 页，两次切换及三段最优表 | `pricing_schedule`、`first_loss --anchor 1.5` |
| [E](discovery_E.json)、[F](discovery_F.json) | 两个 5×6 市场，在较多价格状态下检查最优面 | `trace` |
| [G](discovery_G.json) | 两行十三列的市场，计算候选数量上界并复核邻近市场线索 | `line_upper`、`line_bound`、`neighbor_search` |
| [极近切换](first_loss_near_contact.json) | 从指定指数沿单侧搜索失效位置 | `first_loss_local --anchor 1.9 --side left` |
| [区间非负性](amgm_incumbent.json) | 检验给定表在指定区间内能否沿用 | `amgm_interval` |

在仓库的 `研究工具` 目录运行，例如

```bash
python -B critical_agent_tool.py --action trace --input ../examples/discovery_F.json
```

[查看对应结果](../results/README.md) · [返回项目首页](../README.md)
