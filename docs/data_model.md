# Arkhe analysis-first 数据模型

状态：**PARTIAL / 核心领域模型已实现，Project 与 Artifact 的 v2 化仍为兼容式**

## 1. 总关系

```mermaid
erDiagram
    PROJECT ||--|| PROJECT_CONFIG : compatibility_config
    PROJECT ||--|| SEQUENCE_REPOSITORY : contains
    SEQUENCE_REPOSITORY ||--o{ SPECIMEN_RECORD : indexes
    SEQUENCE_REPOSITORY ||--o{ SEQUENCE_RECORD : indexes
    SPECIMEN_RECORD o|--o{ SEQUENCE_RECORD : represented_by
    PROJECT ||--o{ ANALYSIS_INSTANCE : owns
    ANALYSIS_INSTANCE ||--|| DATASET_SNAPSHOT : binds
    DATASET_SNAPSHOT }o--o{ SEQUENCE_RECORD : selects
    ANALYSIS_INSTANCE ||--|| RESOLVED_WORKFLOW : binds
    RESOLVED_WORKFLOW ||--o{ ARTIFACT : produces
    ARTIFACT }o--o{ ARTIFACT : source_lineage
```

实现没有新增 Run 层：

```text
AnalysisInstance == historical Run
analysis_id == run_id == runs/<id>
```

## 2. Project

### 2.1 当前实现

Project 仍由项目目录、`ProjectStore` 和 schema-1 `ProjectConfig` 共同表示，没有新增
第二份 Project 配置文件。这样 0.6 项目可以原样打开。

Project 目录包含：

- `project.json`：旧字段与项目身份；
- `taxa.tsv`：旧 taxon metadata 兼容视图；
- `input/`：旧输入；
- `repository/`：新的 specimen/sequence repository；
- `runs/`：旧 Run 与新 AnalysisInstance 共存。

### 2.2 Project repository

`SequenceRepository` 同时管理 specimen index、sequence index 和不可变 payload。

`RepositoryReference` 保存：

| 字段 | 含义 |
|---|---|
| `schema_version` | repository schema；当前为 1 |
| `revision` | 内容派生的 immutable revision ID |
| `specimen_index` | specimen index 相对路径 |
| `sequence_index` | sequence index 相对路径 |
| `objects_dir` | content-addressed payload 目录 |
| `specimen_index_hash` | specimen index SHA-256 |
| `sequence_index_hash` | sequence index SHA-256 |

repository revision 以 `repository/current.json` 指向当前版本；历史 revision 不覆盖。

### 2.3 SpecimenRecord

已实现的主要字段：

- `specimen_id`；
- `taxon_id`；
- `display_name`；
- voucher / source / identity status 等 metadata。

同一 taxon 可对应多个 specimen。旧 FASTA 无法证明 specimen/voucher 时保留
`legacy_unresolved`，不能从 header 猜测正式凭证身份。

### 2.4 SequenceRecord

已实现的主要语义：

- `sequence_id` 与 `specimen_id` 独立；
- marker 名规范化但不强迫所有分析使用同一 marker 集合；
- 保存 taxon、accession、原始 header、length、来源与身份状态；
- 保存 canonical sequence hash 与 payload path；
- payload 以 SHA-256 内容寻址，不覆盖历史输入。

Marker QC 的 PASS/FAIL 不写成 SequenceRecord 的永久属性。QC 是一次分析在一组参数下
生成的 artifact。

## 3. AnalysisInstance

### 3.1 schema 2

原生 AnalysisInstance 保存于 `runs/<analysis_id>/run_config.json`，字段如下：

| 字段 | 规则 |
|---|---|
| `schema_version` | 当前原生值为 2 |
| `analysis_id` | canonical ID |
| `run_id` | 兼容别名，必须等于 `analysis_id` |
| `project_id` | 所属 Project |
| `analysis_type` | `multilocus_phylogeny` 或 `coi_barcode` |
| `analysis_goal` | 本次科学目标 |
| `dataset_id` / `dataset_hash` | 绑定唯一 DatasetSnapshot |
| `workflow_id` | 绑定冻结 workflow |
| `parameters` | 用户请求参数 |
| `requested_parameters_hash` | 防止请求参数静默变化 |
| `status` | 创建时的领域状态，当前新实例为 `READY` |
| `artifacts` | registry 位置 |
| `logs` | 日志目录 |
| `provenance` | manifest 与 workflow status 位置 |
| `project_snapshot` | 0.6 兼容 superset，不是本次 Dataset 的事实源 |

运行中状态不反复写回不可变配置。`ProjectRun.status` 优先读取
`workflow_execution_status.json`，再读取旧 `status.json`，最后才回退到 config
初始状态。

### 3.2 schema 1 adapter

schema-1 `RunConfig` 原样保留。`LegacyAnalysisConfigAdapter` 在内存中派生：

- `analysis_id=run_id`；
- legacy analysis type/goal；
- 合成的 legacy dataset/workflow ID；
- `dataset_provenance=unresolved`；
- `migration=in_memory_only`。

adapter 不创建 `dataset_snapshot.json`，也不改写旧 `run_config.json`。

## 4. DatasetSnapshot

`DatasetSnapshot` schema 1 是新 analysis 的强制一等实体：

| 字段 | 含义 |
|---|---|
| `dataset_id` | snapshot ID |
| `analysis_id` / `project_id` | 所属关系 |
| `input_mode` | 当前主要为 `sequence_records`；模型支持 prepared artifacts |
| `included_sequence_ids` | 本次候选/执行输入 |
| `excluded_sequence_ids` | 选择阶段排除的 sequence |
| `exclusion_reasons` | 每个排除 sequence 的明确原因 |
| `selection_rules` | marker/taxon/sequence 选择与 header 物化规则 |
| `input_hashes` | included sequence 的 SHA-256 |
| `payload_references` | included sequence 的 immutable payload |
| `markers` | 本次 marker 集合 |
| `specimen_ids` / `taxon_ids` | 派生集合 |
| `repository_revision` | 创建 snapshot 时的 Project repository revision |
| `dataset_hash` | 科学输入内容 hash |
| `snapshot_integrity_hash` | 完整选择与审计记录 hash |
| `provenance_status` | `exact` 或 legacy 限制状态 |

约束：

- included 与 excluded 不得重叠；
- 每个 included sequence 必须有 input hash；
- 每个 excluded sequence 必须有 reason；
- sequence-record 模式必须有 payload reference；
- analysis/project/dataset ID 不一致或 hash 篡改时拒绝打开；
- materialization manifest 必须与 snapshot 的 IDs/hashes 一致。

### 4.1 Dataset 与 QC 的边界

DatasetSnapshot 回答“用户提交了哪些候选序列”；Marker QC 回答“这些序列在当前 QC
policy 下是否合格”。

当前实现采用保守策略：

- QC 检查 length、ambiguity、frame、translation/stop codon 等；
- `automatic_exclusion=false`；
- QC FAIL 时不生成下游 validated FASTA，节点失败；
- PASS/WARN 时生成 `validated_marker_fasta`，但不静默删除单条 sequence；
- COI-aware alignment 必须消费当前 AnalysisInstance 的 validated Marker QC FASTA。

自动逐条排除与人工 override revision 尚未实现，因此不能把当前 QC 描述为一个可自动
改写 DatasetSnapshot 的过滤器。

## 5. Workflow

`WorkflowSource` 文件 schema 仍为 1，以保持已有文档兼容；实际执行语义由
`workflow_semantics_version` 决定。

### 5.1 semantics v1

- 未持久化 explicit edges；
- reader 对缺失 semantics 字段默认 v1；
- executor 使用冻结的 `LEGACY_V1_DEPENDENCIES`；
- 旧序列化形状保持不变。

### 5.2 semantics v2

`ResolvedWorkflow` 额外保存：

| 字段 | 含义 |
|---|---|
| `selected_nodes` | 本分析全部节点 |
| `dependency_edges` | 成功依赖边 |
| `finalizer_waits_for` | 终态等待，不等于成功依赖 |
| `resolved_parameters.analysis_context` | analysis/dataset identity |
| `resolved_parameters.dataset` | snapshot input scope |
| `reportable_nodes` | 即使未选择也要在报告中显示的可选模块 |

v2 校验节点唯一性、未知端点、自环、拓扑顺序、循环和 finalizer 约束。

## 6. Artifact

Artifact registry 仍使用 schema 1，保留 `run_id` 字段。对新 analysis，
`run_id` 即 `analysis_id`。

已实现 lineage：

- source artifact IDs；
- input/output hashes；
- producer step；
- parameters；
- software name/version；
- project ID 与 analysis/run ID；
- validation 与 artifact status。

Dataset lineage 当前通过 AnalysisInstance、run-local registry、source artifacts、
`parameters`/`input_hashes` 和 COI provider manifest 共同表达；Artifact dataclass
尚未新增顶层 `dataset_id`/`dataset_hash` 字段。因此 Artifact v2 的完全字段化迁移是
**PARTIAL**，但 current-analysis-only 选择与文件 hash 校验已经实施。

COI 新增 artifact 类型包括：

- `validated_marker_fasta`、`codon_alignment`；
- p-distance/K2P matrix、pairs、summary；
- `asap_result` / `delimitation_result`；
- `coi_ml_tree` / `coi_tree_manifest`；
- `bptp_result` / `species_partition`；
- `barcode_report` / `barcode_report_json`。

## 7. Analysis type 与 goal

### 7.1 `multilocus_phylogeny`

当前 goals：

- `maximum_likelihood`；
- `bayesian_inference`；
- `ml_bi`；
- `prepared_matrix`。

它从独立 DatasetSnapshot 选择 marker/taxa/sequences，并允许 taxon 缺 marker。

### 7.2 `coi_barcode`

当前 goals 是用户意图标签；实际节点以 modules 冻结：

- `barcode`；
- `qc_only`；
- `genetic_distance`；
- `species_delimitation`。

modules：

- Marker QC 与 COI-aware alignment；
- `p_distance`；
- `k2p`；
- `asap`；
- `coi_ml_tree`；
- `bptp`。

ABGD 在 workflow contract 中为 `reserved_not_implemented`；请求执行会在创建阶段被
拒绝。GMYC 没有进入模型。

## 8. 尚未实现的数据模型

- 独立的 Project schema 2 / Project class；
- 完整 project metadata 与 morphology repository；
- Project-level summary report model；
- Artifact 顶层 `analysis_id`、`dataset_id`、`dataset_hash` schema；
- 自动 QC exclusion / manual override revision；
- ABGD provider 与其规范化 artifact。
