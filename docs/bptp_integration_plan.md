# Arkhe bPTP integration

状态：**IMPLEMENTED / analysis-first COI workflow semantics v2**

适用范围：`analysis_type=coi_barcode`。不修改、不重新解释旧
`analysis_type=coi_barcode` workflow。

## 1. 科学定位

| 方法 | 回答的问题 | 直接输入 | Arkhe 中的角色 |
|---|---|---|---|
| p-distance / K2P | 序列之间遗传差异是多少？ | COI alignment | genetic distance |
| ASAP | 基于距离结构，哪些序列可形成候选单元？ | COI alignment，由 ASAP 自己选择距离模型 | distance-based delimitation |
| ABGD | 与 ASAP 类似的距离分组问题 | COI alignment/distance | **reserved，未实现** |
| bPTP | 基于 gene-tree 枝长，哪些分支可能代表候选单元？ | 带替换量枝长的 COI tree | tree-based delimitation |

bPTP 不读取 Arkhe K2P matrix，也不是 K2P 的下游。它是单基因树上的 exploratory
species-delimitation hypothesis，不是多物种 coalescent，也不能替代形态、地理、
生态和多基因证据。

所有 Arkhe bPTP 输出固定标记：

```text
interpretation = exploratory_single_locus_hypothesis
taxonomic_conclusion = false
```

## 2. 已实现 DAG

```mermaid
flowchart TD
    D["COI DatasetSnapshot"] --> V["Input validation"]
    V --> Q["Marker QC"]
    Q --> A["COI-aware alignment"]

    A --> P["p-distance"]
    A --> K["K2P"]
    A --> S["ASAP"]
    A --> T["COI ML tree<br/>IQ-TREE"]
    T --> B["bPTP"]

    P -. "terminal state" .-> R["Barcode report"]
    K -. "terminal state" .-> R
    S -. "terminal state" .-> R
    T -. "terminal state" .-> R
    B -. "terminal state" .-> R
```

Builder 行为：

- 选择 bPTP 自动选择 `coi_ml_tree`；
- 未选择 bPTP 时不会为了 report 强制建树；
- p-distance、K2P、ASAP 和 tree 是 alignment 的兄弟节点；
- sibling 以独立失败语义执行；当前为避免 artifact registry 并发写入，调度可以顺序，
  但科学依赖不是串联；
- Barcode report 是 terminal-state finalizer，不要求所有分支成功；
- ABGD 请求会在 workflow resolve 阶段明确拒绝，不会伪装为已运行。

## 3. COI ML tree contract

`coi_ml_tree` 由当前 AnalysisInstance 的 COI codon-preserving alignment 生成。当前
provider 是本地 IQ-TREE。

### 3.1 输入验证

- alignment artifact 必须属于当前 `runs/<analysis_id>/` registry；
- artifact status 为 valid，文件 hash 必须匹配；
- alignment IDs 必须与 DatasetSnapshot included sequence IDs 完全一致；
- sequence IDs 唯一且非空；
- alignment 必须等长。

### 3.2 tree 验证

- 输出为可解析 Newick；
- tip ID 唯一且与 DatasetSnapshot 集合完全一致；
- 每个非 root branch 都有 branch length；
- branch length 必须有限且非负；
- branch length 语义记录为
  `expected_substitutions_per_site`；
- topology-only tree 被拒绝。

### 3.3 tree provenance

`coi_tree_result.json` 保存：

- `analysis_id` / `dataset_id`；
- source alignment artifact ID、path 和 SHA-256；
- expected sequence/tip set；
- IQ-TREE command、model、seed、threads；
- executable 与版本；
- tree path/hash/format/branch unit；
- stdout、stderr、timestamps 和 exit code；
- scientific scope。

registry 同时登记 `coi_tree_manifest` 与 `coi_ml_tree` artifact。普通多基因
`iqtree_tree` 不能替代该 contract。

## 4. bPTP strict lineage contract

bPTP node 接收：

```text
current-analysis coi_ml_tree artifact
+ current-analysis coi_tree_manifest artifact
+ DatasetSnapshot ID and exact sequence set
+ bPTP parameters
+ local executable identity
```

运行前逐项验证：

1. tree 与 manifest 都来自当前 AnalysisInstance registry；
2. manifest producer 必须是 `arkhe.coi_tree.run_coi_ml_tree`；
3. tree node state 必须是 `COMPLETED`；
4. manifest `analysis_id`、`dataset_id` 与当前实例一致；
5. tree path 与 SHA-256 匹配 manifest；
6. manifest expected IDs、tree tips 与 DatasetSnapshot 完全一致；
7. manifest 存在 source alignment artifact lineage；
8. tree 科学 scope 是 Arkhe 认可的单基因 COI tree；
9. tree 再次通过 branch-length contract。

因此当前实现明确拒绝：

- 从另一个 AnalysisInstance 借用 tree；
- Project 内多基因 phylogeny tree；
- 用户任意提供、没有 Arkhe lineage manifest 的 tree；
- tip 集与 DatasetSnapshot 不一致的 tree；
- 无枝长或枝长非法的 tree；
- K2P matrix 作为输入。

## 5. 参数与本地执行

当前 adapter 支持并冻结：

- `mcmc_generations`；
- `thinning`；
- `burnin`；
- `seed`；
- `starting_method`：H0/H1/H2/H3；
- `reroot_longest_branch`；
- exact `outgroup_sequence_ids`；
- `remove_outgroups`；
- configured executable 与 source revision。

默认只运行 Arkhe 当前 AnalysisInstance 生成的一棵 ML tree。adapter 寻找用户配置的
executable，或本地 `bPTP.py` / `bptp`；`.py` 文件由当前 Python runtime 调用。没有
配置 web server fallback，也不会上传序列或 tree。

执行命令与 stdout/stderr 均保存。工具缺失时：

- node 为 `BLOCKED_TOOL_MISSING`；
- 写出审计 manifest 和日志；
- 不生成虚假的 species partition；
- 安装/配置工具后可只重试相关节点。

## 6. 输出 contract

成功运行时保留：

- 原始官方 bPTP 输出；
- `bptp_result.json`：command、版本、参数、lineage、exit code 和文件列表；
- `species_partition.json`；
- `species_partition.tsv`；
- stdout/stderr；
- artifact registry lineage。

规范化 partition 必须满足：

- 每个 sequence 只属于一个 group；
- 所有预期 ingroup sequence 都被覆盖；
- 没有额外 sequence；
- group ID、support 和 sequence ID 可审计；
- raw partition 文件 hash 被记录。

若命令 exit code 为 0 但预期 partition 缺失、格式异常或 sequence set 不匹配，节点仍
为 `FAILED`。

`COMPLETED` 仅表示工具执行和输出 contract 通过，不代表 MCMC 已证明收敛，也不代表
候选 partition 在分类学上成立。当前 adapter 保存原始轨迹类输出供人工审阅，但没有
把“存在输出文件”升级为 convergence PASS。

## 7. 状态与 partial report

报告公开状态：

| 状态 | 含义 |
|---|---|
| `COMPLETED` | 节点成功并产生通过 contract 的 artifact |
| `FAILED` | 已选择但执行、上游或输出校验失败 |
| `BLOCKED_TOOL_MISSING` | 所需本地工具不存在 |
| `NOT_SELECTED` | 用户没有选择该节点 |

行为：

| 事件 | bPTP | 其他 distance/delimitation 节点 | report |
|---|---|---|---|
| K2P 失败 | 不受影响 | ASAP/tree 继续 | partial |
| ASAP 失败 | 不受影响 | K2P/tree 继续 | partial |
| COI tree 失败/缺工具 | 未执行，记录 upstream failure | distance/ASAP 不受影响 | partial |
| bPTP 缺工具 | `BLOCKED_TOOL_MISSING` | 不受影响 | partial |
| bPTP 输出 contract 失败 | `FAILED` | 不受影响 | partial |
| bPTP 未选择 | `NOT_SELECTED` | 正常 | 正常 |

报告包含 Dataset included/excluded data、exclusion reasons、参数、软件版本、artifacts、
hashes、node states 和科学 scope。Report 成功不等于所有分析节点成功。

## 8. 数据条件与解释价值

### 可以运行

- 至少有足够序列形成可估计的 COI alignment/tree；
- Dataset IDs 与 tree tips 一致；
- ML tree 有有效替换量枝长；
- 本地 IQ-TREE 与 bPTP 可用；
- 输出通过 Arkhe contract。

### 推荐使用

- 采样覆盖多个近缘候选 species；
- 关键候选单元有多个 specimen/sequence，而非全部 singleton；
- 序列质量、同源性和 frame 通过 QC；
- outgroup/rooting 选择有生物学依据；
- 与距离法、形态、地理和其他 marker 交叉验证；
- 对 MCMC/partition stability 进行人工审阅。

### 不推荐作为主要证据

- 只有一个未知 specimen 加极少量远缘参考；
- 参考 taxon sampling 明显不完整或高度不均衡；
- 大量 singleton，无法评估 within-species variation；
- tree 枝长/拓扑不稳定；
- QC warning/contamination/NUMT 风险未解决；
- 目标是直接形成正式新种结论。

“可以运行”只表示输入和软件条件满足；“具有解释价值”取决于采样设计与独立证据。

## 9. 菜单位置

不提供独立 `bPTP analysis`。用户路径为：

```text
COI barcode analysis
└── Species delimitation
    ├── ASAP
    ├── ABGD [reserved / unavailable]
    └── bPTP
```

CLI 中 bPTP 通过 COI modules 显式选择。它不会进入 multilocus phylogeny Project
创建流程。

## 10. 尚未实现

- ABGD provider；
- posterior tree 集合上的批量 bPTP；
- automated MCMC convergence verdict；
- arbitrary imported-tree bPTP；
- morphology integration；
- Project-level cross-analysis summary；
- GMYC、mPTP、BPP 等算法。

这些项目不属于当前“覆盖常用、可验证、可复现的有限流程”的核心承诺。

## 11. Scientific sources

- Zhang et al. 2013, PTP/bPTP:
  [Bioinformatics](https://doi.org/10.1093/bioinformatics/btt499)
- Official bPTP implementation:
  [zhangjiajie/PTP](https://github.com/zhangjiajie/PTP)
- Puillandre et al. 2021, ASAP:
  [Molecular Ecology Resources](https://doi.org/10.1111/1755-0998.13281)
- Puillandre et al. 2012, ABGD:
  [Molecular Ecology](https://doi.org/10.1111/j.1365-294X.2011.05239.x)
