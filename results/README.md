# 实验结果与数学证书

24 份 JSON 结果与 1 份 Moonshine 离线记录按 PPT 第 6 页的六组功能归档。各组末尾给出一条复核示例，工作目录为 `研究工具`。第 1 组的适配测试需另装教师版 Moonshine

复现期末汇报第 22 页可直接对照 [市场 D 输入](../examples/discovery_D.json)、[独立枚举](g02_search/discovery_D_result.json) 和 [换表清单](g06_schedule/pricing_schedule_D.json)。候选根数上界不代表实际切换次数，判断时需区分最优集合改变和旧表严格失效

## 01 数值探测与解析核验

[对应代码](../研究工具/g01_probe/)

- [native_run.jsonl](g01_probe/native_run.jsonl)　Moonshine 离线测试记录，含角色加载和两个市场各两次调用

```bash
python -B -X utf8 moonshine_extension/check_native.py
```

## 02 候选搜索与核验

[对应代码](../研究工具/g02_search/)

- [discovery_A_result.json](g02_search/discovery_A_result.json)　市场 A 的枚举结果，认证的临界点数为 1
- [discovery_B_result.json](g02_search/discovery_B_result.json)　市场 B 的枚举结果，认证的临界点数为 0
- [discovery_C_result.json](g02_search/discovery_C_result.json)　市场 C 的枚举结果，认证的临界点数为 0
- [discovery_D_result.json](g02_search/discovery_D_result.json)　市场 D 的枚举结果，认证的临界点数为 2
- [trace_A_result.json](g02_search/trace_A_result.json)　市场 A 的最优面追踪结果，认证的临界点数为 1
- [trace_B_result.json](g02_search/trace_B_result.json)　市场 B 的最优面追踪结果，认证的临界点数为 0
- [trace_C_result.json](g02_search/trace_C_result.json)　市场 C 的最优面追踪结果，认证的临界点数为 0
- [trace_D_result.json](g02_search/trace_D_result.json)　市场 D 的最优面追踪结果，认证的临界点数为 2
- [trace_E_result.json](g02_search/trace_E_result.json)　市场 E 的最优面追踪结果，认证的临界点数为 0
- [trace_F_result.json](g02_search/trace_F_result.json)　市场 F 的最优面追踪结果，认证的临界点数为 1

```bash
python -B -m g02_search.verify_discovery ../examples/discovery_D.json ../results/g02_search/discovery_D_result.json
```

## 03 全局最优判断

[对应代码](../研究工具/g03_optimality/)

- [global_optimality_results.json](g03_optimality/global_optimality_results.json)　候选表最优性与两行市场的核验结果
- [market_face_fold_certificate.json](g03_optimality/market_face_fold_certificate.json)　最优面内相切结构与不同规模市场的核验

```bash
python -B -m g03_optimality.verify_global_optimality
```

## 04 上界与邻近市场搜索

[对应代码](../研究工具/g04_bounds/)

- [neighbor_search_results.json](g04_bounds/neighbor_search_results.json)　邻近市场建议及目标市场复核，包括极近切换
- [optimal_tangency_certificate.json](g04_bounds/optimal_tangency_certificate.json)　最优表相切的参数和导数界
- [probability_neighbourhood_certificate.json](g04_bounds/probability_neighbourhood_certificate.json)　固定价格后扰动概率对相切的影响
- [square_move_bound_results.json](g04_bounds/square_move_bound_results.json)　平方变动判据及根数上界对照
- [tangency_continuation_certificate.json](g04_bounds/tangency_continuation_certificate.json)　连续相切族的参数覆盖与导数界
- [two_row_bound_audit.json](g04_bounds/two_row_bound_audit.json)　36 个基准市场的上界和计数对照
- [two_row_refined_audit.json](g04_bounds/two_row_refined_audit.json)　改进上界对原市场和新增市场的复核

```bash
python -B -m g04_bounds.audit_two_row_bounds --refined
```

## 05 模型失效判断

[对应代码](../研究工具/g05_first_loss/)

- [local_first_loss_results.json](g05_first_loss/local_first_loss_results.json)　逐侧搜索、极近反超与扰动测试
- [model_first_loss_results.json](g05_first_loss/model_first_loss_results.json)　从既定模型出发的失效边界与对照实验

```bash
python -B -m g05_first_loss.verify_local_first_loss
```

## 06 区间证明与输出

[对应代码](../研究工具/g06_schedule/)

- [amgm_results.json](g06_schedule/amgm_results.json)　区间分解、相切族及对照市场的证据
- [D_phase_certificate.json](g06_schedule/D_phase_certificate.json)　固定 D 的价格位置，检验边际概率分区和边界样本
- [pricing_schedule_D.json](g06_schedule/pricing_schedule_D.json)　三段最优表、两次换表位置及原表失效的格子

```bash
python -B critical_agent_tool.py --action pricing_schedule --input ../examples/discovery_D.json
```

[查看输入说明](../examples/README.md) · [返回项目首页](../README.md)
