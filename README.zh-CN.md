# ARKHE

ARKHE 是一个 analysis-first、面向整合分类学研究的项目化可复现分析框架。Project 保存 specimen、taxon 和 sequence repository；每个 `runs/<analysis_id>/` 目录就是一个独立的 `AnalysisInstance`，拥有自己的 `DatasetSnapshot`、workflow DAG、参数、日志、artifact 和报告。没有新增多余的 Analysis→Run 层。

新建分析时，交互顺序是：

```text
分析类型 -> 科学目标 -> 创建/选择 Project -> 选择 Dataset
         -> 选择模块 -> 创建 AnalysisInstance
```

同一 Project 中，不同分析可以冻结不同 marker、taxon 和 specimen 集合。例如，多基因系统树可以使用 COI+16S+18S+28S 的 57 个 taxa，而 COI barcode 分析只纳入有 COI 的序列。

COI workflow 为显式分支 DAG：

```text
DatasetSnapshot -> 输入检查 -> Marker QC -> COI 密码子感知比对
                                            |-> p-distance ---------|
                                            |-> K2P ----------------|
                                            |-> ASAP ---------------|-> barcode report
                                            `-> COI ML tree -> bPTP-|
```

K2P 与 ASAP 是兄弟节点，不是 K2P→ASAP；bPTP 只依赖当前 AnalysisInstance 生成、带枝长且 tip 集合与 DatasetSnapshot 一致的 COI ML tree。任一兄弟节点失败不会抹掉其他结果，报告会明确区分 `COMPLETED`、`FAILED`、`BLOCKED_TOOL_MISSING` 和 `NOT_SELECTED`。

Marker QC 保留每条序列的 PASS/WARN/FAIL 原因，不会静默删除失败序列。ASAP 和 bPTP 只调用本地程序，不上传序列；其结果始终标记为单基因探索性物种界定假说，不能自动解释为正式物种结论。ABGD 只预留接口，GMYC 不在当前范围内。

## 快速安装

```bash
python3 -m pip install .
arkhe --version
arkhe analysis new
```

ARKHE 0.7 开发版支持 macOS 和 Linux。WSL2 在所有依赖都安装于 WSL 内部时预计可以运行，但尚未列入正式宿主机验证矩阵；暂不支持原生 Windows。旧 0.6 Project 和 schema-1 run 保持兼容，不会在打开时被隐式改写。

Linux 服务器、批处理和 WSL2 的边界及注意事项见 [Linux、服务器与 WSL2 说明](docs/linux_wsl.md)。

外部科学软件 MAFFT、ClipKIT、IQ-TREE、MrBayes、ASAP、bPTP 和 MPI 不随 ARKHE 一起分发。缺少可选工具时相应节点标记为 `BLOCKED_TOOL_MISSING`，其他分支与 partial report 仍可完成。安装后先运行：

```bash
arkhe preflight
arkhe tools validate-mrbayes
```

完整的中文安装、输入、COI 密码子流程、服务器运行、MPI MrBayes、断点恢复、结果检查和常见问题说明见 [ARKHE 中文使用教程](ARKHE_中文使用教程.md)。

科研使用时必须区分技术执行完成与科学结果可靠。ARKHE 会报告实际命令、参数、版本、输入哈希、比对与矩阵统计、MCMC 收敛指标和警告；这些记录不能替代研究者对比对、模型、树、ASDSF、PSRF、ESS 和 trace 的检查。
