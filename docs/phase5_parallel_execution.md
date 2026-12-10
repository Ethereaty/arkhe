# Phase 5 parallel execution

ML+BI 并行只在拼接矩阵、partition、IQ-TREE 模型设置、MrBayes `-mset mrbayes` 模型映射和 checked NEXUS 已完成后启动。

`parallel_runner.py` 为每个任务建立独立 `subprocess`、工作目录、stdout、stderr、前缀、预期输出、完成标志、return code 和时间。并行使用有界线程池仅负责同时等待两个独立外部进程，不把 IQ-TREE 或 MrBayes 变成共享内存任务，也不使用无限 AUTO threads。

成功同时要求：return code 为 0、全部预期输出非空、日志含正常完成标志。IQ-TREE 失败不会终止 MrBayes；MrBayes 失败不会删除 ML。失败分支的定根被 BLOCKED，成功分支结果保留，ML/BI comparison 因依赖不完整而 BLOCKED，最终 warning 报告仍可生成。阶段 5 不自动 retry，也不实现 timeout、崩溃恢复或 checkpoint 调度。

动态暂停点：

- IQ-TREE only：运行前、运行后；
- MrBayes only：运行前、运行后；
- ML+BI parallel：同时启动前、两者结束后、树处理前；
- ML+BI sequential：第一个分析前、两分析之间、第二个分析后、树处理前。

COI 饱和度是自带人工等待的步骤，不在主动暂停列表重复出现。暂停状态、已批准暂停和每步 artifact ID 均持久化在 run 内。
> TreeWeaver was renamed to ARKHE after Phase 5. Historical names and paths below are retained for provenance.
