# Arkhe analysis-first upgrade

状态：**PARTIAL / 核心升级已实现，可兼容运行；扩展项明确留后**

日期：2026-07-30

## 1. 升级结果

本次升级把 Arkhe 的新建分析路径从：

```text
Project = 固定多基因建树输入
→ Run
→ 事后选择分析
```

调整为：

```text
analysis type/goal
→ Project research container
→ DatasetSnapshot
→ AnalysisInstance
→ explicit workflow DAG
→ analysis-level report
```

没有删除 0.6 workflow，也没有增加 `Analysis → Run` 第二层。旧
`runs/<run_id>/` 直接成为 AnalysisInstance 的物理目录。

## 2. 当前架构

```mermaid
flowchart TD
    P["Project"] --> REP["Immutable specimen/sequence repository"]
    P --> AI["AnalysisInstance<br/>runs/&lt;analysis_id&gt;/"]
    REP --> DS["DatasetSnapshot"]
    DS --> AI
    AI --> WB["Workflow builder"]
    WB --> DAG["Resolved explicit DAG"]
    DAG --> EX["Executor"]
    EX --> ART["Artifacts + logs + provenance"]
    ART --> REP2["Analysis report"]

    OLD["0.6 RunConfig/workflow"] -. "read-only adapter + semantics v1" .-> AI
```

核心对象：

- Project：研究资料容器；
- repository：immutable specimen/sequence records 与 payload；
- AnalysisInstance：一次科学分析，等于历史 Run；
- DatasetSnapshot：该分析使用的数据集合；
- Workflow：执行方法与显式依赖；
- Artifact：输出与 source/hash/software lineage；
- Report：该 AnalysisInstance 的成功、失败、缺工具和未选择节点。

## 3. 已实现组件

### 3.1 Domain 与 persistence

| 组件 | 主要职责 |
|---|---|
| `arkhe/analysis.py` | DatasetSnapshot、AnalysisInstance schema 2、legacy adapter |
| `arkhe/repository.py` | specimen/sequence repository、immutable revisions、snapshot selection/materialization |
| `arkhe/project.py` | schema-1/2 dispatch、atomic `create_analysis`、统一 ProjectRun view |
| `arkhe/analysis_service.py` | 把 Project、Dataset、workflow 和 run directory 组合成一个 AnalysisInstance |

新 AnalysisInstance 保存：

```text
runs/<analysis_id>/
├── run_config.json
├── dataset_snapshot.json
├── inputs/
│   └── materialization_manifest.json
├── workflow.original.yaml
└── workflow.resolved.json
```

### 3.2 Workflow

| 组件 | 主要职责 |
|---|---|
| `arkhe/workflow_schema.py` | workflow semantics v1/v2 与 explicit DAG validation |
| `arkhe/workflow_builder.py` | multilocus/COI type-specific DAG |
| `arkhe/workflow_executor.py` | v1 frozen policy、v2 dependencies、terminal-state finalizer、tool-missing state |
| `arkhe/application.py` | Dataset-bound node handlers 与现有 phylogeny 执行能力衔接 |

v1 没有改变已有序列化形状；v2 持久化 `selected_nodes`、
`dependency_edges` 和 `finalizer_waits_for`。

### 3.3 Analysis-first CLI

| 命令 | 行为 |
|---|---|
| `arkhe analysis new` | type/goal first，随后 Project、Dataset、modules |
| `arkhe analysis list` | 只读列出 v1 adapter 与 v2 native analyses |
| `arkhe analysis show ID` | 检查 config、Dataset 与兼容状态 |
| `arkhe analysis resume ID` | 委托稳定执行入口原位恢复 |

创建与执行刻意分开。`new` 完成后提示用户显式 `resume`，不会在确认 Dataset 的同时
自动启动长任务。

默认无参数 `arkhe` 暂时保留 0.6 home，这是当前兼容迁移的 UI 边界，不代表领域模型
仍是 phylogeny-first。

## 4. COI barcode workflow

```mermaid
flowchart TD
    I["Dataset validation"] --> Q["Marker QC"]
    Q --> A["COI-aware alignment"]
    A --> P["p-distance"]
    A --> K["K2P"]
    A --> S["ASAP"]
    A --> T["COI ML tree"]
    T --> B["bPTP"]
    P -.-> R["Partial barcode report"]
    K -.-> R
    S -.-> R
    T -.-> R
    B -.-> R
```

### 4.1 Marker QC 与 COI-aware processing

已实现：

- sequence length；
- ambiguity；
- frame/ORF/translation；
- premature stop codon；
- invertebrate mitochondrial genetic code（默认 table 9，可冻结参数）；
- translation → protein MAFFT → nucleotide back-translation；
- validated Marker QC artifact；
- codon-preserving alignment artifact。

QC 不静默删除 sequence。FAIL 阻断依赖节点；PASS/WARN 保留完整审计。

### 4.2 Genetic distance

已实现：

- uncorrected p-distance；
- K2P；
- pairwise deletion of non-ACGT sites；
- matrix、pairwise table、summary；
- undefined pair 明确记录。

p-distance、K2P 与 ASAP 均直接消费当前 analysis alignment artifact。

### 4.3 Distance-based delimitation

ASAP 已作为 optional local provider 接入：

- 直接消费 alignment；
- 保存 command、version、stdout/stderr、结果与 artifact lineage；
- executable 缺失为 `BLOCKED_TOOL_MISSING`；
- 不依赖 Arkhe K2P matrix。

ABGD 仅预留 interface，当前不能运行。GMYC 未加入。

### 4.4 Tree-based delimitation

COI ML tree 与 bPTP 已接入：

- tree 由当前 AnalysisInstance 的 COI alignment 生成；
- exact tip set 与 DatasetSnapshot 一致；
- 所有枝长存在、有限、非负；
- bPTP 同时验证 registry artifact、tree manifest、analysis/dataset IDs 和 hashes；
- 缺工具不伪造 partition；
- raw outputs 与 normalized species partition 均保留；
- 结果固定标记为 exploratory single-locus hypothesis。

## 5. Partial report

COI report 不再硬编码要求 K2P、ASAP 和 bPTP 全部成功。

节点状态：

- `COMPLETED`；
- `FAILED`；
- `BLOCKED_TOOL_MISSING`；
- `NOT_SELECTED`。

报告包含：

- Dataset included/excluded sequences；
- exclusion reasons；
- markers/specimens/taxa；
- selection rules 与 input hashes；
- requested/resolved parameters；
- software versions；
- artifacts 与 output hashes；
- node states、reason codes 和 partial flag；
- `taxonomic_conclusion=false`。

Project-level cross-analysis summary 尚未实现。

## 6. 0.6 compatibility

```mermaid
flowchart LR
    R["Open runs/&lt;id&gt;"] --> C{"run_config schema"}
    C -->|"1"| L["LegacyAnalysisConfigAdapter"]
    L --> W1["workflow semantics v1"]
    C -->|"2"| N["AnalysisInstanceConfig"]
    N --> D["DatasetSnapshot integrity check"]
    D --> W2["workflow semantics v2"]
```

兼容保证：

- 旧 `project.json` 不批量改写；
- 旧 input、runs、artifact IDs 和 reports 不删除；
- schema-1 run 不要求 DatasetSnapshot；
- 打开 schema-1 run 不产生迁移文件；
- v1 workflow 恢复使用冻结的 legacy dependency policy；
- schema-2 analysis 缺失/篡改 snapshot 时 fail closed；
- 新 analysis 使用新目录，不覆盖旧 run。

注意：这是“当前 Arkhe 向后读取 0.6 项目”的保证，不是“旧 0.6 binary 向前读取
schema 2”的保证。

## 7. 主要验证范围

新增或扩展的测试覆盖：

- `tests/test_analysis_first_model.py`；
- `tests/test_sequence_repository.py`；
- `tests/test_analysis_service.py`；
- `tests/test_analysis_workflow_builder.py`；
- `tests/test_workflow_v2.py`；
- `tests/test_analysis_cli.py`；
- `tests/test_coi_analysis_nodes.py`；
- `tests/test_analysis_application_integration.py`；
- 既有 `tests/test_coi_exploration.py`。

建议的定向验证命令：

```bash
python3 -m unittest \
  tests.test_analysis_first_model \
  tests.test_sequence_repository \
  tests.test_analysis_service \
  tests.test_analysis_workflow_builder \
  tests.test_workflow_v2 \
  tests.test_analysis_cli \
  tests.test_coi_analysis_nodes \
  tests.test_analysis_application_integration
```

完整回归仍使用：

```bash
python3 -m unittest discover -s tests -p 'test_*.py' -v
```

外部 MAFFT/IQ-TREE/ASAP/bPTP 测试需要在正常主机环境验证；sandbox/tool missing 不能
仅凭步骤名诊断为代码失败。

## 8. 当前边界与下一阶段

### 核心已完成

- Project repository；
- AnalysisInstance = Run；
- DatasetSnapshot；
- workflow semantics v1/v2；
- analysis-first CLI command；
- multilocus workflow adapter；
- COI QC/codon-aware alignment；
- p-distance/K2P/ASAP；
- current-analysis COI tree + bPTP；
- partial reproducible report；
- 0.6 compatibility adapter。

### 明确未实现

- Project-level summary report；
- morphology metadata repository 或形态分析；
- ABGD provider；
- arbitrary imported-tree bPTP；
- automated bPTP convergence verdict；
- 默认无参 analysis-first 首页；
- GUI Dataset selection；
- GMYC/mPTP/BPP 等算法集合。

下一阶段应优先：

1. 用真实 COI 数据和本地工具进行 end-to-end validation；
2. 完善 Project/data management 的 repository 增量导入；
3. 稳定 Artifact 顶层 dataset lineage schema；
4. 在证据成熟后再做 Project-level summary；
5. ABGD 与 morphology 继续保持插件/未来接口，不先扩张核心。

## 9. 定位

升级后的 Arkhe 不再把 Project 等同于“四基因建树项目”。其核心定位可以表述为：

> A project-oriented reproducible integrative taxonomy analysis framework

这个定位成立的原因是架构已经能够让同一 Project 保存研究资料全集，并为 multilocus
phylogeny、COI distance、distance-based delimitation 与 tree-based delimitation
分别冻结 Dataset、workflow、artifact lineage 和报告。

但“integrative”不等于已覆盖所有证据类型。当前实现覆盖分子系统发育与 COI barcode
证据；morphology integration 和 Project-level evidence synthesis 仍明确是后续工作。
