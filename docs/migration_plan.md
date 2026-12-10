# Arkhe 0.6 → analysis-first 迁移与兼容策略

状态：**IMPLEMENTED / 采用增量兼容迁移，不进行破坏性原地重写**

## 1. 迁移原则

迁移的目标不是把所有 0.6 文件批量改成新格式，而是让当前 Arkhe 同时可靠读取两代
模型：

```mermaid
flowchart TD
    P["0.6 project.json"] --> O["ProjectStore.open/load"]
    O --> R{"run_config schema"}
    R -->|"1"| A["LegacyAnalysisConfigAdapter<br/>read-only, in-memory"]
    R -->|"2"| N["AnalysisInstanceConfig<br/>native v2"]
    A --> V1["legacy workflow semantics v1"]
    N --> D["verify dataset_snapshot.json"]
    D --> V2["explicit workflow semantics v2"]
```

原则：

1. 不删除或覆盖旧 input、run、artifact、report；
2. 不新增 Analysis 下的第二层 Run；
3. 保留 `runs/<run_id>/` 和 `run_config.json`；
4. 打开旧 Project/Run 是只读兼容，不触发隐式迁移；
5. 新 analysis 以新目录写入 schema 2；
6. 旧 workflow 的调度语义冻结为 v1；
7. 修改 Dataset 或科学参数时创建新 AnalysisInstance，不篡改历史实例。

## 2. 版本读取矩阵

| 对象 | 旧格式 | 新格式 | 当前 reader 行为 |
|---|---|---|---|
| Project | `ProjectConfig` schema 1 | 仍使用 schema 1 兼容外壳 | 两者相同，不原地升级 |
| Repository | 不存在 | repository schema 1 | 仅显式 bootstrap/新建 Project 时创建 |
| Run/AnalysisInstance | `run_config.json` schema 1 | `run_config.json` schema 2 | schema dispatch |
| Dataset | 隐式 | `dataset_snapshot.json` schema 1 | schema-2 analysis 强制；schema-1 run 不要求 |
| Workflow | file schema 1，无 semantics 字段 | file schema 1 + semantics 2 | 缺字段默认 semantics 1 |
| Artifact | schema 1 | 仍为 schema 1 | `run_id` 作为 `analysis_id` 兼容别名 |

“兼容 0.6 项目”指当前 Arkhe 能打开和恢复 0.6 保存的数据；不保证旧的 Arkhe 0.6
二进制能理解新建的 schema-2 AnalysisInstance。

## 3. ProjectConfig 字段迁移

旧字段不会从 `project.json` 删除。它们在新分析中的归属如下。

| 旧字段 | 新归属 | 当前实现 |
|---|---|---|
| `genes` | Project SequenceRepository + DatasetSnapshot marker/sequence selection | 新建 analysis 时显式 bootstrap；旧字段继续保留 |
| `focal_taxa` | Analysis-scoped taxon role / workflow source | 从 snapshot taxa 中过滤后写入本次 workflow |
| `biological_outgroups` | Analysis-scoped taxon role / workflow source | 从 snapshot taxa 中过滤后写入本次 workflow |
| `rooting_reference` | Analysis parameters/workflow rooting | multilocus v2 从 snapshot taxa 中过滤；COI 不继承 Project rooting |

### 3.1 `genes`

`SequenceRepository.bootstrap_project()` 读取旧 gene FASTA，建立：

- specimen records；
- sequence records；
- immutable sequence payload；
- repository revision。

原始 `ProjectConfig.genes` 和 FASTA 不移动、不删除。旧 header 只能恢复 taxon label
时，specimen/identity 标记为 legacy unresolved；不得推测 voucher。

### 3.2 focal/outgroup/rooting

这些字段不再决定所有分析的全局 taxon 集：

- DatasetSnapshot 决定实际包含的 sequence/taxon；
- multilocus workflow 只保留 snapshot 内适用的 focal/outgroup/root；
- COI barcode 可以拥有不同 taxon 集，且其 tree/bPTP rooting 参数独立；
- ProjectConfig 值在当前阶段仍可作为兼容默认候选，但不是 Dataset 事实源。

## 4. 旧 Run 的转换策略

旧 Run **不在磁盘上转换**。读取时：

1. `ProjectStore.open_run/open_analysis()` 检查 `run_config.json` schema；
2. schema 1 读取为原 `RunConfig`；
3. `ProjectRun.analysis_config` 返回 `LegacyAnalysisConfigAdapter`；
4. adapter 派生 analysis type/goal 和 legacy IDs；
5. provenance 明确标记 `dataset_provenance=unresolved`、
   `migration=in_memory_only`。

旧 Run 仍在原目录恢复，使用 workflow semantics v1。不会伪造
`dataset_snapshot.json`，也不会重算旧 artifact ID/hash。

如用户需要一个真正的 v2 AnalysisInstance，应通过 `arkhe analysis new` 从
repository 重新选择数据。该操作生成新的 analysis ID、DatasetSnapshot 和 workflow，
而不是修改旧 Run。

## 5. Repository bootstrap

### 5.1 触发边界

- 仅打开/list/show 旧 Project：不创建 repository；
- interactive new analysis：缺 repository 时必须由用户确认 bootstrap；
- non-interactive new analysis：必须显式传
  `--bootstrap-repository`；
- 新建 Project + FASTA：创建 Project 后建立 repository。

### 5.2 写入边界

bootstrap 是 additive：

```text
旧 input/*.fasta                保留
旧 project.json                 保留
repository/current.json         新增
repository/revisions/...        新增
repository/objects/sha256/...   新增
```

repository index 与 payload 通过 hash 校验。当前 revision 已初始化时，请求 bootstrap
不会替换现有 repository。

## 6. 新 AnalysisInstance 的原子创建

```mermaid
sequenceDiagram
    participant U as User/CLI
    participant S as Analysis service
    participant R as Repository
    participant P as ProjectStore

    U->>S: analysis type + goal + selection
    S->>R: create DatasetSnapshot
    R-->>S: dataset ID/hash + members
    S->>S: resolve workflow semantics v2
    S->>P: create_analysis(...)
    P->>P: create temporary staging directory
    P->>R: materialize snapshot inputs
    P->>P: write run_config + snapshot + workflow
    P->>P: atomic rename to runs/<analysis_id>
    P-->>U: READY AnalysisInstance
```

如果 materialization 或文档写入失败，staging directory 被清理，最终
`runs/<analysis_id>/` 不发布。已有同名目录时拒绝覆盖。

新 analysis 目录至少含：

```text
run_config.json
dataset_snapshot.json
inputs/materialization_manifest.json
workflow.original.yaml
workflow.resolved.json
```

## 7. Workflow 迁移

### 7.1 v1 冻结

旧 workflow 缺少 `workflow_semantics_version`，读取为 1。其依赖由
`LEGACY_V1_DEPENDENCIES` 提供，保持 0.6 resume 行为，包括历史上的
`K2P → ASAP` 调度关系。

该关系只是 compatibility policy，不进入新科学 DAG。

### 7.2 v2 显式 DAG

新 workflow 写出：

- `workflow_semantics_version=2`；
- `selected_nodes`；
- `dependency_edges`；
- `finalizer_waits_for`。

COI 新关系：

```mermaid
flowchart LR
    A["COI-aware alignment"] --> P["p-distance"]
    A --> K["K2P"]
    A --> S["ASAP"]
    A --> T["COI ML tree"]
    T --> B["bPTP"]
    P -.-> R["partial report"]
    K -.-> R
    S -.-> R
    T -.-> R
    B -.-> R
```

旧 `coi_exploration` workflow 不自动改成该 DAG。用户要使用新关系时创建新的
`coi_barcode` AnalysisInstance。

## 8. 恢复、重试与回滚边界

### 8.1 原位恢复

- schema-1 run：使用 v1 workflow semantics 和旧文件；
- schema-2 analysis：先验证 config、DatasetSnapshot、repository revision、
  materialized input 与 workflow identities；
- `BLOCKED_TOOL_MISSING` 可在安装/配置工具后重试；
- retry 不更改 frozen Dataset 或 requested parameters；
- partial report 可在独立节点失败后继续生成。

### 8.2 不允许的原位变更

以下变更需要新 AnalysisInstance：

- included/excluded sequence 集；
- marker/taxon/specimen selection；
- 会改变科学结果的参数；
- 从 v1 COI dependency policy 切换到 v2 DAG；
- 用另一棵 tree 替换 bPTP 输入。

### 8.3 回滚

当前没有自动“降级为 0.6 格式”的命令。安全回滚边界是：

- 旧 run 和旧 input 从未被迁移器覆盖，可以继续由当前兼容 reader 打开；
- 新 repository 和新 schema-2 analysis 是附加数据；
- 不应手工删除 repository revision，因为 v2 DatasetSnapshot 可能引用它；
- 如需撤销一个新 analysis，应先确认该目录不是其他 provenance 的引用目标，再执行
  独立、可恢复的归档操作。

## 9. 已实施与后续

### 已实施

- schema-1/2 run config dispatch；
- `LegacyAnalysisConfigAdapter`；
- immutable Project repository；
- DatasetSnapshot 创建、验证和物化；
- atomic AnalysisInstance 创建；
- workflow semantics v1/v2；
- analysis-first multilocus 与 COI 创建服务；
- COI sibling DAG、strict tree/bPTP lineage、partial report。

### 尚未实施

- 将 Project 本体升级为独立 schema 2；
- 自动迁移所有历史 Run 为 exact DatasetSnapshot；
- Project-level summary report；
- morphology metadata integration；
- ABGD provider；
- 图形化 migration/clone wizard。

## 10. 兼容验收标准

1. 旧 Project 的 `project.json`、input 和 runs 保持不变；
2. 打开 schema-1 run 不产生新文件；
3. schema-1 workflow 恢复使用 v1 dependency policy；
4. schema-2 analysis 必须通过 DatasetSnapshot identity/hash 验证；
5. 新 analysis 不覆盖同名 run 目录；
6. 同一 Project 的 COI 与 multilocus analysis 可拥有不同 taxa/sequence 集；
7. v2 ASAP 不依赖 Arkhe K2P artifact；
8. bPTP 不能消费其他 analysis 或任意外部 tree；
9. partial report 不把缺工具或分支失败伪装成完整成功。
