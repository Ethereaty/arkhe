# Arkhe analysis-first CLI/UI 流程

状态：**PARTIAL / analysis-first CLI 已实现；默认无参 home 暂保留 0.6 兼容界面**

## 1. 公共入口

当前实现：

```text
arkhe analysis new
arkhe analysis list
arkhe analysis show <analysis_id>
arkhe analysis resume [analysis_id]
```

`arkhe analysis new` 是新的科学入口，顺序是：

```mermaid
flowchart LR
    G["Analysis type"] --> Q["Scientific goal"]
    Q --> P["Choose/create Project"]
    P --> D["Dataset input/selection"]
    D --> M["Type-specific modules"]
    M --> I["Analysis ID"]
    I --> C["Create immutable AnalysisInstance"]
    C --> E["Explicit resume/execute"]
```

兼容边界：

- 无参数 `arkhe` 仍打开 0.6 project home，避免破坏已有交互与脚本；
- 旧 `init/open/run/resume/status/add-accessions` 命令继续可用；
- analysis-first 引导从 `arkhe analysis new` 进入；
- 当前没有 create-and-execute；`new` 只创建，用户再显式 `resume`；
- 当前 Project/data 增量导入仍走已有项目命令，不在 `arkhe analysis` 下复制一套管理
  UI。

因此“analysis-first domain + CLI command”已经落地，“用新首页完全替换 0.6 home”尚未
实施。

## 2. Interactive new

运行：

```bash
arkhe analysis new
```

### Step 1：analysis type

第一问固定为科学分析类型：

```text
1. Multilocus phylogeny
2. COI barcode analysis
```

不会先要求用户导入四基因数据。

### Step 2：analysis goal

Multilocus：

- `maximum_likelihood`；
- `bayesian_inference`；
- `ml_bi`；
- `prepared_matrix`。

COI：

- `barcode`；
- `qc_only`；
- `genetic_distance`；
- `species_delimitation`。

Goal 表示用户问题，具体算法组合由 modules 表示，不为每一种组合增加 analysis type。

### Step 3：Project

```text
1. Use an existing project
2. Create a new project
```

Project 是研究资料容器。选择/创建发生在 analysis type/goal 之后。

新 Project 流程：

1. 输入 Project root/name；
2. 按 `MARKER=FASTA` 输入数据；
3. Arkhe 先验证全部 FASTA；
4. 保存 normalized payload 到 `input/raw/`；
5. 保留源文件 payload 到 `input/original/`；
6. 建立 specimen/sequence repository。

若目标是 COI barcode，新 Project 必须提供 `COI=PATH`；它不要求同时提供
16S/18S/28S。

已有 Project 流程：

- 有 repository：只读取 inventory；
- 0.6 Project 尚无 repository：必须明确输入 yes 允许 bootstrap；
- 未授权时不写文件并取消创建；
- repository 已存在时不允许用 analysis creation 偷偷覆盖 Project 数据。

### Step 4：Dataset selection

用户可以限制：

- marker；
- taxon IDs；
- sequence IDs；
- `sequence_id=reason` 形式的明确排除项。

空选择表示在 analysis type 约束内选择全部 eligible records。COI analysis 自动限制为
COI/COX1；multilocus 可以选择多个 marker，且允许某 taxon 缺少部分 marker。

创建时冻结：

- included/excluded IDs；
- exclusion reasons；
- marker/specimen/taxon set；
- selection rules；
- input hashes；
- repository revision；
- run-local materialized FASTA。

### Step 5：COI modules

可选 nodes：

```text
coi_aware_alignment
p_distance
k2p
asap
coi_ml_tree
bptp
```

Marker QC 与 input validation 是 workflow prerequisite，不需要作为顶层分析类型。

Goal 默认：

| COI goal | 默认节点 |
|---|---|
| `qc_only` | validation + Marker QC + report |
| `genetic_distance` | COI-aware alignment + p-distance + K2P |
| `species_delimitation` | COI-aware alignment + ASAP |
| `barcode` | COI-aware alignment + p-distance + K2P + ASAP |

bPTP 必须显式选择；builder 自动加入 COI ML tree。用户可覆盖默认 modules，但不能选择
downstream node 而禁用 COI-aware alignment。

ABGD 不在可执行 module 列表。它只保留未来接口。

### Step 6：创建

确认后的结果是 schema-2 AnalysisInstance：

```text
runs/<analysis_id>/
├── run_config.json
├── dataset_snapshot.json
├── inputs/
├── workflow.original.yaml
└── workflow.resolved.json
```

创建完成时显示 `NOT_STARTED` 和明确的下一步命令。该边界避免选择数据后立即启动长
时间 IQ-TREE/MrBayes/bPTP。

## 3. Non-interactive new

主要参数：

```text
--type
--goal
--project-root
--project-name
--create-project
--input MARKER=PATH                 # 可重复
--bootstrap-repository
--marker
--taxon
--sequence-id
--exclude-sequence ID=REASON
--modules
--coi-aware-alignment / --no-coi-aware-alignment
--p-distance / --no-p-distance
--k2p / --no-k2p
--asap / --no-asap
--coi-ml-tree / --no-coi-ml-tree
--bptp / --no-bptp
--analysis-id
--genetic-code TABLE
```

以下命令中的 `$TABLE` 是研究者为该数据确认的 NCBI 翻译表号；有一致 CDS 注释时无需传入。示例：从现有 0.6 Project 创建 COI distance analysis：

```bash
arkhe analysis new \
  --type coi_barcode \
  --goal genetic_distance \
  --genetic-code "$TABLE" \
  --project-root /path/to/project \
  --bootstrap-repository
```

示例：新建只含 COI 的研究容器并显式选择 ASAP+bPTP：

```bash
arkhe analysis new \
  --type coi_barcode \
  --goal species_delimitation \
  --genetic-code "$TABLE" \
  --project-root /path/to/new_project \
  --project-name "Limnoplana barcode" \
  --create-project \
  --input COI=/path/to/coi.fasta \
  --modules asap,bptp
```

示例：新建 multilocus analysis：

```bash
arkhe analysis new \
  --type multilocus_phylogeny \
  --goal ml_bi \
  --genetic-code "$TABLE" \
  --project-root /path/to/project \
  --marker COI --marker 16S --marker 18S --marker 28S
```

Non-interactive 约束：

- 必须提供 `--type`；
- 新 Project 必须有至少一个 `--input`；
- 对已有 Project 使用 `--input` 会硬拒绝；
- 旧 Project 无 repository 时必须显式
  `--bootstrap-repository`；
- 输入先完整验证，错误不会发布半成品 AnalysisInstance；
- `new` 只创建；创建后显式调用 `analysis resume`。新分析的资源预设为 AUTO，旧分析沿用冻结值。

## 4. list/show

### list

```bash
arkhe analysis list --project-root /path/to/project
```

列出新旧 work unit，并显示：

- analysis ID；
- analysis type/goal；
- runtime status；
- `v1-adapter` / `v2-native` / legacy directory；
- dataset ID 或 `unresolved`。

操作只读，不 bootstrap repository，不迁移旧 run。

### show

```bash
arkhe analysis show <analysis_id> --project-root /path/to/project
```

schema-2 analysis 显示：

- IDs、type、goal、status；
- Dataset ID/hash；
- repository revision；
- marker；
- included/excluded counts 与 exclusion reasons；
- workflow ID；
- requested parameters。

schema-1 run 显示 adapter 视图，并明确
`Dataset provenance: unresolved`。不会伪造 exact snapshot。

## 5. resume

默认不读取键盘输入，可在终端或批处理脚本中执行：

```bash
arkhe analysis resume <analysis_id> --project-root /path/to/project
```

以下显式写法效果相同：

```bash
arkhe analysis resume <analysis_id> \
  --project-root /path/to/project \
  --non-interactive
```

只重试失败节点：

```bash
arkhe analysis resume <analysis_id> \
  --project-root /path/to/project \
  --non-interactive \
  --retry-failed
```

`resume` 委托经过验证的现有执行入口。schema-1 使用 v1 dependency policy；
schema-2 使用 resolved workflow 中的 explicit DAG。`--retry-failed` 仅在
non-interactive resume 支持。

## 6. COI 错误与 partial report UX

UI/报告区分：

- `COMPLETED`；
- `FAILED`；
- `BLOCKED_TOOL_MISSING`；
- `NOT_SELECTED`。

例如 bPTP executable 缺失：

```text
p-distance: COMPLETED
K2P: COMPLETED
ASAP: COMPLETED
COI ML tree: COMPLETED
bPTP: BLOCKED_TOOL_MISSING
Barcode report: COMPLETED (partial=true)
```

节点缺工具不能显示为算法 FAIL 或科学 PASS；未勾选不能显示为失败。Report 完成也不
等于所有节点完成。

## 7. Project/data management 边界

当前 analysis CLI 负责“选择已有 repository data”，不负责所有 repository CRUD。

- 新 Project 可在 analysis-first flow 中初始导入 FASTA；
- 现有 Project 的 accession/sequence 增量导入继续使用已有项目命令；
- `analysis new --input` 不允许修改已有 repository；
- repository 改变后，历史 DatasetSnapshot 仍引用原 revision/payload；
- 新数据要进入分析时创建新的 AnalysisInstance。

尚未实现：

- `arkhe analysis project ...` 管理子命令；
- recent Project chooser；
- 图形化 specimen/taxon selection table；
- morphology metadata entry；
- Project-level cross-analysis report。

## 8. UX 验收边界

已满足：

1. 用户先选 analysis type/goal，再选 Project 和 Dataset；
2. COI 新 Project 不要求四基因；
3. COI 与 multilocus 可从同一 Project 选择不同 taxa；
4. 旧 run 在 list/show/resume 中可用；
5. 新 analysis 创建不自动启动长任务；
6. tool missing 与 algorithm failure 分开；
7. partial report 可表达独立分支结果。

部分满足：

1. 默认无参 `arkhe` 尚未替换为 analysis-first 首页；
2. Project/data management 仍混合使用 0.6 commands；
3. 当前是终端 CLI，无图形化 Dataset preview/checkbox UI；
4. Project-level summary、morphology 和 ABGD 尚未实现。
