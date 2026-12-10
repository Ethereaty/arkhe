# Arkhe analysis-first 架构

状态：**PARTIAL / 核心迁移已实现，整合分类学扩展仍在进行**

适用代码：Arkhe `0.7.0.dev0` analysis-first 开发树（2026-07-30）

配套文档：

- [data_model.md](data_model.md)
- [migration_plan.md](migration_plan.md)
- [cli_flow.md](cli_flow.md)
- [bptp_integration_plan.md](bptp_integration_plan.md)
- [analysis_first_upgrade.md](analysis_first_upgrade.md)

## 1. 已实施的架构决策

Arkhe 现在同时支持两条兼容路径：

```mermaid
flowchart TD
    P["Project<br/>研究资料容器"] --> R["Project repository<br/>specimens + sequences"]
    P --> A["AnalysisInstance<br/>runs/&lt;analysis_id&gt;/"]
    R --> D["DatasetSnapshot<br/>本次冻结选择"]
    D --> A
    A --> W["ResolvedWorkflow"]
    W --> X["Artifacts / logs / provenance"]
    X --> Q["Analysis-level report"]

    L["0.6 ProjectConfig + RunConfig v1"] -. "只读 adapter / 原位恢复" .-> A
    L -. "workflow semantics v1" .-> W
```

实现后的不变量：

1. 没有增加 `Project → Analysis → Run` 三层。旧 Run 的语义直接升级为
   `AnalysisInstance`。
2. `analysis_id == run_id == runs/<目录名>`；`run_id` 是兼容别名。
3. 新旧配置都继续使用 `run_config.json`。schema 1 是旧 Run，schema 2 是原生
   AnalysisInstance。
4. 新 AnalysisInstance 必须绑定一个 `dataset_snapshot.json` 和一个冻结 workflow。
5. Project 保存资料全集；不同 AnalysisInstance 可以选择不同 marker、taxon、
   specimen 和 sequence。
6. 新 workflow 使用显式 DAG；旧 workflow 仍使用冻结的 v1 依赖语义。
7. `coi_barcode` 是 analysis type；bPTP 是其中的可选节点，不是独立 analysis。
8. 分析创建会把 DatasetSnapshot 的实际输入物化到
   `runs/<analysis_id>/inputs/`，不再在执行时把整个 Project 当作隐式 Dataset。

## 2. 实现状态

| 能力 | 状态 | 当前边界 |
|---|---|---|
| AnalysisInstance schema 2 | **IMPLEMENTED** | 保留 `runs/` 与 `run_config.json` |
| schema 1 Run 兼容读取 | **IMPLEMENTED** | 通过内存 adapter；不改写旧文件 |
| DatasetSnapshot | **IMPLEMENTED** | 成员、排除原因、hash、repository revision 均冻结 |
| Project specimen/sequence repository | **IMPLEMENTED** | immutable revision + content-addressed sequence payload |
| Project 作为研究容器 | **PARTIAL** | ProjectConfig 仍保留旧 genes/taxa/rooting 兼容字段 |
| workflow semantics v1/v2 | **IMPLEMENTED** | v1 冻结旧依赖；v2 持久化 edges 与 finalizer waits |
| multilocus analysis-first 创建 | **IMPLEMENTED** | 复用稳定的 0.6 phylogeny 执行节点 |
| COI barcode DAG | **IMPLEMENTED** | QC、codon-aware alignment、distance、ASAP、tree、bPTP |
| Analysis-level partial report | **IMPLEMENTED** | COI report 可在兄弟节点失败时生成 |
| Project-level summary report | **NOT IMPLEMENTED** | 后续版本 |
| morphology metadata/analysis | **NOT IMPLEMENTED** | 后续设计，不在当前核心 |
| ABGD provider | **RESERVED** | 接口已声明，执行器未实现 |

## 3. Project 与 repository

Project 现在是长期研究资料容器，但为保证 0.6 兼容，没有原地升级
`project.json` schema。新能力由 Project 目录中的 repository 提供：

```text
repository/
├── current.json
├── objects/
│   └── sha256/...
└── revisions/
    └── repo_<sha256>/
        ├── specimens.json
        ├── sequences.json
        └── reference.json
```

- `SpecimenRecord` 和 `SequenceRecord` 使用独立 ID；
- 同一 taxon 可以有多个 specimen，同一 specimen 可以有多个 marker；
- sequence payload 按内容寻址，repository revision 不可变；
- 旧 FASTA header 无法证明 voucher/specimen 时标记为
  `legacy_unresolved`，不会猜测生物学身份；
- 仅打开旧 Project 不会创建 repository。新建 analysis 时必须显式允许
  bootstrap，或由新的 Project 创建流程建立 repository。

当前 `ProjectConfig.genes`、`focal_taxa`、`biological_outgroups` 和
`rooting_reference` 仍是 0.6 兼容信息。它们不是新 AnalysisInstance 数据集的事实
来源；新分析的实际成员以 DatasetSnapshot 为准。

## 4. AnalysisInstance 与 DatasetSnapshot

一个新分析的持久化关系为：

```mermaid
erDiagram
    PROJECT ||--o{ ANALYSIS_INSTANCE : owns
    PROJECT ||--|| REPOSITORY : contains
    REPOSITORY ||--o{ SPECIMEN_RECORD : indexes
    REPOSITORY ||--o{ SEQUENCE_RECORD : indexes
    ANALYSIS_INSTANCE ||--|| DATASET_SNAPSHOT : freezes
    DATASET_SNAPSHOT }o--o{ SEQUENCE_RECORD : selects
    ANALYSIS_INSTANCE ||--|| RESOLVED_WORKFLOW : executes
    RESOLVED_WORKFLOW ||--o{ ARTIFACT : produces
    ARTIFACT }o--o{ ARTIFACT : derives_from
```

AnalysisInstance schema 2 保存：

- `analysis_id` / `run_id`；
- `project_id`；
- `analysis_type` / `analysis_goal`；
- `dataset_id` / `dataset_hash`；
- `workflow_id`；
- requested `parameters` 及 hash；
- 初始状态、artifact registry、logs 和 provenance 路径。

DatasetSnapshot 保存：

- included/excluded sequence IDs；
- exclusion reasons；
- marker、specimen 和 taxon 集合；
- selection rules；
- sequence input hashes 和 payload references；
- repository revision；
- `dataset_hash` 与 `snapshot_integrity_hash`。

`dataset_hash` 标识科学输入集合；`snapshot_integrity_hash` 还覆盖排除记录、selection
rules 与完整审计内容。Project 后续新增资料不会改变已经冻结的 snapshot。

## 5. Workflow semantics

### 5.1 semantics v1

旧 workflow JSON 没有 `workflow_semantics_version` 时按 v1 读取。Executor 使用冻结的
legacy dependency policy，其中包括旧 `K2P → ASAP` 调度关系。这样做只为保持 0.6
resume 结果一致，不代表该科学关系正确，也不会用于新分析。

### 5.2 semantics v2

新 AnalysisInstance 使用 v2，并在 resolved workflow 中持久化：

- `selected_nodes`；
- `dependency_edges`；
- `finalizer_waits_for`；
- Dataset/Analysis context；
- 实际解析参数。

Executor 验证节点、边、拓扑顺序和 finalizer 合法性。普通 dependency 表示“上游成功
才可运行”；finalizer waits 表示“等待已选择节点进入终态”，不要求所有节点成功。

## 6. COI barcode DAG

```mermaid
flowchart TD
    D["COI DatasetSnapshot"] --> V["Input validation"]
    V --> Q["Marker QC"]
    Q --> A["COI-aware alignment<br/>translate → protein alignment → back-translate"]

    A --> P["p-distance"]
    A --> K["K2P"]
    A --> S["ASAP"]
    A --> T["COI ML tree"]
    T --> B["bPTP"]

    P -. "terminal state" .-> R["Barcode report finalizer"]
    K -. "terminal state" .-> R
    S -. "terminal state" .-> R
    T -. "terminal state" .-> R
    B -. "terminal state" .-> R
```

科学与调度边界：

- p-distance、K2P、ASAP 和 COI ML tree 是 alignment 的兄弟节点；
- ASAP 可以自行使用某种距离模型，但不读取 Arkhe 的 K2P artifact；
- bPTP 只依赖当前 AnalysisInstance 生成的 COI ML tree；
- bPTP 被选择时 builder 自动加入 COI ML tree；
- 一个兄弟节点失败不会阻断其他兄弟节点；
- Barcode report 等待所有已选择节点进入终态并生成 partial report；
- ABGD 仅保留 extension contract，当前不能选择执行；
- 所有 delimitation 结果均标记为
  `exploratory_single_locus_hypothesis`，不得自动解释为正式物种结论。

## 7. 持久化布局

```text
project_root/
├── project.json                         # 0.6-compatible ProjectConfig
├── taxa.tsv                             # 兼容视图
├── input/                               # 旧项目输入，保留
├── repository/                          # Project specimen/sequence repository
└── runs/
    ├── <legacy_run_id>/
    │   ├── run_config.json              # schema 1，原样保留
    │   └── ...
    └── <analysis_id>/
        ├── run_config.json              # schema 2 AnalysisInstance
        ├── dataset_snapshot.json
        ├── inputs/
        │   └── materialization_manifest.json
        ├── workflow.original.yaml
        ├── workflow.resolved.json
        ├── workflow_execution_status.json
        ├── artifact_registry.json
        ├── logs/
        ├── marker_qc/
        └── coi_exploration/              # COI outputs/report when applicable
```

## 8. 恢复与兼容边界

```mermaid
flowchart LR
    O["Open saved work"] --> S{"run_config schema"}
    S -->|"1"| L["LegacyAnalysisConfigAdapter<br/>in-memory only"]
    L --> V1["workflow semantics v1<br/>resume in place"]
    S -->|"2"| N["AnalysisInstanceConfig"]
    N --> C["verify DatasetSnapshot<br/>IDs + hashes"]
    C --> V2["workflow semantics v2<br/>resume in place"]
```

- 打开、列出或恢复 schema 1 run 不会写入 schema 2 文件；
- schema 1 run 不要求存在 `dataset_snapshot.json`；
- schema 2 analysis 缺少或篡改 DatasetSnapshot 时拒绝打开；
- retry/resume 不允许改变冻结 Dataset、workflow 或请求参数；
- 需要改变数据或科学参数时应创建新的 AnalysisInstance；
- 旧 Project 和旧 workflow 均不删除、不批量重写。

## 9. 当前非目标

以下能力尚未实现，不能在 UI 或报告中宣称可用：

- Project-level summary report；
- morphology repository、形态性状矩阵或形态分析；
- ABGD 执行 provider；
- GMYC、mPTP、BPP 等算法集合；
- 任意外部树导入后直接运行 bPTP；
- 把单基因 delimitation 自动提升为正式分类学结论。
