# Moonshine 可选适配

在安装了教师版 Moonshine、NumPy 和 SciPy 的环境中运行。以 `研究工具` 为工作目录，仓库的 [examples](../../examples/) 已包含 `critical_market_1.json` 与 `critical_market_2.json` 两个市场输入

```bash
python -B -X utf8 moonshine_extension/check_native.py
```

测试在临时目录加载 `critical-exponent/AGENT.md`，复制统一入口与 `g01_probe`，通过 Moonshine 原生 Python 工具依次调用 probe、certify，核对两个市场的判断。脚本驱动检查，不请求模型服务。此目录只含项目适配代码，教师版 Moonshine 需另行安装。历史运行记录见 [native_run.jsonl](../../results/g01_probe/native_run.jsonl)

手动配置时将角色目录复制到 Moonshine 的 `agents/installed/`，将 `critical_agent_tool.py`、`g01_probe/` 和 `examples/` 放到 `projects/finance/`。运行其他动作还需要相应的代码组
