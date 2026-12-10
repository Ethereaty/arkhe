# 阶段 5 accession 与本地 FASTA 输入

## 普通用户流程

新建项目后先选择输入来源。TreeWeaver 会先建立项目目录，再请求序列；不会要求用户把文件放进一个尚不存在的目录。

### 从 accession 开始

可以直接粘贴 accession，也可以导入 TXT/TSV/CSV 序列号文件。最简单的文件只需每行一个 accession，不需要表头、基因名或物种名，例如：

```text
NC_001566.1
AY123456
MK987654.2
```

旧版带元数据的表格继续兼容。首列使用 `accession`，可选列为：

```text
accession	expected_gene	role	taxon_id	display_name	notes
```

- `expected_gene`：`COI`、`16S`、`18S`、`28S` 或 `auto`。
- `role`：`ingroup`、`outgroup` 或 `unassigned`。
- taxonomy 只产生候选建议，不会自动确定外群。

TreeWeaver 读取 GenBank 注释后，综合 feature 类型、gene、product、definition、molecule 与坐标识别目标片段。完整线粒体记录按 feature 提取 COI/16S，反向 feature 按注释方向提取；不会把整条线粒体基因组当成 COI。

以下情况不会自动进入正式 FASTA：

- 无可靠目标 feature；
- `expected_gene` 与注释冲突；
- 同一基因有多个候选 feature；
- 下载失败、重复 accession 或较旧版本。

它们分别记录为 `NEEDS_REVIEW`、`FAILED`、`DUPLICATE` 或 `VERSION_UPDATE`。用户确认后，只有 `CONFIRMED` 且明确批准的片段才写入 `GENE.raw.fasta`。

审计文件位于：

```text
input/accessions/accessions.original.txt
input/metadata/accession_lookup.tsv
input/metadata/accession_metadata.tsv
input/metadata/feature_extraction.tsv
input/metadata/failed_accessions.tsv
input/metadata/review_required.tsv
```

### 从本地 FASTA 开始

分别选择 COI、16S、18S、28S 文件；允许缺少部分基因。ARKHE：

1. 计算源文件 SHA-256；
2. 复制到 `input/original/`，不移动、不修改源文件；
3. 在 `input/raw/` 与 `input/cleaned/` 写入固定名称；
4. 清理 header、规范 DNA 字符并检查重复/空序列/非法字符；
5. 写入 `input/metadata/local_fasta_name_mapping.tsv`；
6. 把稳定 `taxon_id` 登记到 `taxa.tsv`。

标准文件至少包括：

```text
input/raw/GENE.fasta
input/cleaned/GENE.fasta
```

原始完整 header 只保存在名称映射和 `display_name`；后续 FASTA、NEXUS 与树只使用稳定 `taxon_id`。

## 本地目标物种

可以按基因粘贴多条 focal FASTA，多个个体保持独立末端，不生成共识。新记录写在对应 FASTA 前部便于查看，但顺序不用于判断内外群。新记录默认 `focal=yes`、`role=unassigned`，最终角色仍由研究者在完整 `taxa.tsv` 中确认。允许个体缺少某些基因，跨基因名称差异会作为提示报告。

项目已存在时，可从项目主页的“添加或导入序列”直接进入“添加本地目标物种 FASTA”。路径输入支持一个上级文件夹、一个 FASTA，或同一行粘贴/拖入的多个 FASTA。文件夹扫描当前层和一层子文件夹；同基因多文件会拼接为一次原子导入。文件名中的 `COI`/`CO1`/`COX1`、`16S`、`18S`、`28S` 用于基因识别；无法唯一识别时必须人工选择，不自动猜测。

路径、读取或 FASTA 校验错误不再逃逸到启动器：交互界面保持在当前导入流程并允许重试。已下载的 accession、已生成的项目文件和原有 FASTA 保持不变。

## 边界与复现

- 外部源文件仅在用户明确选择输入时读取，随后复制进当前项目。
- Artifact Registry 不接受项目外文件，也不能登记另一项目的文件。
- 文件名只是便于识别；有效性仍由 `project_id`、run、类型、gene、taxon scope、来源链、哈希和状态共同决定。
- NCBI 网络失败会明确写入失败表；不会把网络不可用伪装成下载成功，也不会自动重试或修改用户环境。
> TreeWeaver was renamed to ARKHE after Phase 5. Historical names and paths below are retained for provenance.
