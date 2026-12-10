# Phase 5 user flow

## 启动顺序

无参数启动时，TreeWeaver 第一屏只问运行方式：半自动、全自动或退出。选择方式后才进入“新建项目、打开项目、最近项目”。新建项目会先创建完整项目目录与唯一 `project_id`，再询问 accession 或本地 FASTA；不会要求用户先把文件放进尚不存在的目录。

半自动模式保留 12 个单步入口，适合检查或重做某一步。它仍使用项目、run、Artifact Registry、hash 和统一预设，但不会生成完整 workflow。

全自动模式先选分析终点，再补齐前置步骤，然后选择 MAFFT、IQ-TREE、MrBayes、资源和动态暂停点。完整任务单只确认一次。确认后生成：

- `workflows/<workflow_name>.yaml`；
- `runs/<run_id>/workflow.original.yaml`；
- `runs/<run_id>/workflow.resolved.json`；
- `runs/<run_id>/run_config.json`。

原始 workflow 开始后不改写。实际运行状态在 `workflow_execution_status.json`，已确认参数不会在后续重复询问。

## 项目、run 和标签

项目保存输入、`taxa.tsv`、可靠 prepared data 和历史 runs。run 是一次不可混写的分析实例。TEST 只检查流程；EXPLORATORY 用于探路；FORMAL_CANDIDATE 使用正式参数但尚未完成全部质量判断；只有所有正式要求通过、且启用 MrBayes 时 MCMC 已达到项目收敛策略，才可成为 FORMAL_COMPLETE。

打开项目后，“基于已有预处理结果创建新任务”只复用 hash 验证通过的矩阵、partition、taxa 和 rooting metadata，不复制 TEST 树。无 `prepared_dataset_manifest.json` 的零散文件夹不能导入。手工复制整个项目时，TreeWeaver 要求把它分类为移动或独立副本；独立副本取得新 `project_id`，旧 runs 被归档而不成为新项目结果。

## 输入和 taxa

accession 可混合粘贴或从 TSV 读取。TreeWeaver 优先使用 GenBank feature 的 gene、product、note、坐标和 strand；普通目标片段、完整线粒体基因组、多 feature、反向 feature、无注释和 expected_gene 冲突分别记录，只有 CONFIRMED 候选进入正式 FASTA。网络失败不会伪装成成功，也不会自动 retry。

本地 FASTA 先原样复制到 `input/original`，再在 `input/raw` 与 `input/cleaned` 生成稳定 `taxon_id` 版本。`cleaned` 在这里表示格式规范化，不代表已通过后续科学 QC。多个 focal 个体保持为不同 taxon，不合并成一条序列。`taxa.tsv` 是 role/focal 的项目真相；FASTA 名称前缀不决定外群。

## AUTO、饱和度和继续

AUTO 只是允许软件选择。报告必须保存请求值、完整命令、软件版本、seed、threads、输入输出 hash、stdout、stderr、退出码和软件实际报告值；软件没有报告内部策略时明确写“软件未报告”，不猜。

启用饱和度时，流程在 COI123、COI12、COI3 生成后进入 `WAITING_FOR_SATURATION_RESULT`。研究者录入 Xia 检验值，TreeWeaver 给建议但不自动删除第三位点。选择两套数据会创建独立 COI123/COI12 runs，不能混入一个 run。

主动暂停只显示与分析形状有关的选项。项目主页的继续操作只批准已保存的主动暂停；失败步骤不自动 retry。MrBayes 继续入口只在真实 checkpoint、manifest、输入/partition/model/hash、nruns、nchains 和运行身份全部验证后出现，并要求明确追加代数。

## 报告

每个 run 的 `reports/` 生成中英文方法草稿、模型、参数、软件版本、命令历史、输入来源、收敛和 warning 汇总。草稿明确要求研究者核对，不能不经检查直接用于论文。

TreeWeaver 只扫描已打开项目内部及已登记 artifact，不扫描父目录、iCloud 其他目录或相邻项目。不同项目可以并行运行；同一项目一次只允许一个 workflow lock。
> TreeWeaver was renamed to ARKHE after Phase 5. Historical names and paths below are retained for provenance.
