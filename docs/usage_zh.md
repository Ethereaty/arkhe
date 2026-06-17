# TreeWeaver 中文使用说明

TreeWeaver 是一个交互式多基因系统发育分析流程脚本，面向多种生物类群
的分子系统发育分析项目，可用于从 FASTA 文件整理、比对、修剪、拼接到
ML/BI 建树和方法记录的可重复流程。

这个公开展示版本不包含任何真实序列、真实树文件、日志、未发表或敏感
生物数据，也不包含本地运行结果。

## 基本原则

- 脚本会打印外部软件的完整命令，再询问是否执行。
- 脚本不会替用户决定外群、删 taxon、解释 DAMBE 结果或判断论文结论。
- 真实数据和运行结果应保存在本地工作目录，不应提交到 GitHub。
- 本地路径写入 `phylo_config.json`；公开仓库只保留
  `phylo_config.example.json`。

## 安装与配置

需要准备：

- Python 3.10 或更高版本
- MAFFT
- ClipKIT
- IQ-TREE 2 或 3
- MrBayes

复制示例配置：

```bash
cp phylo_config.example.json phylo_config.json
```

运行：

```bash
python TreeWeaver.py
```

启动后脚本会显示路径和外部软件配置：

- `y`：确认并继续
- `n`：修改路径或软件命令
- `q`：退出

## 菜单

```text
0. 检查运行环境和外部软件
1. Initialize project folders
2. FASTA QC and header cleaning
3. Taxon overlap check
4. Run MAFFT
5. Run ClipKIT
6. Record DAMBE saturation-test notes
7. Generate COI12 by removing third codon positions
8. Concatenate gene matrices
9. Generate MrBayes NEXUS file
10. Run IQ-TREE
11. Run MrBayes
12. Merge ML/BI support values
13. Generate final method summary and archive
14. Exit
```

## 环境检查

菜单 `0` 会检查：

- Python 版本
- MAFFT、ClipKIT、IQ-TREE、MrBayes 是否能找到
- 软件路径和版本/help 输出
- `conda`、`mamba`
- Linux 服务器常见命令，如 `module`、`sbatch`、`srun`、`mpirun`

报告写入：

```text
logs/environment_check.txt
```

如果缺少软件，脚本会给出安装建议。只有用户确认后才会尝试执行安装命令。
在学校 Linux 服务器上，优先使用 `module load` 或自己的 conda 环境；
不要使用 `sudo`，也不要在 login node 上直接跑长时间 IQ-TREE 或 MrBayes。

## IQ-TREE 档位

菜单 `10` 提供：

- 快速测试档：`-B 100`
- 草稿分析档：`-B 1000`
- 正式常用档：`-B 1000 -bnni`
- 高强度正式档：`-B 5000 -bnni`，可改成 10000
- 自定义模式：用户自己选择 bootstrap 类型、次数、线程、模型和额外参数

## MrBayes 安全检查

运行 MrBayes 前，脚本会生成 checked NEXUS 文件，不覆盖原始 NEXUS 文件。
检查内容包括：

- `#NEXUS`
- data block 和 `datatype=dna`
- `ntax`、`nchar`
- taxon 名是否安全
- DNA 字符是否合法
- CHARSET 分区范围和重叠
- MrBayes block 中 `mcmcp`、`mcmc`、`sump`、`sumt` 的存在和顺序

如果 taxon 名被修改，会生成：

```text
taxon_name_mapping.tsv
```

## 不要上传到 GitHub 的内容

- `00_raw/`
- `01_cleaned/`
- `02_mafft/`
- `03_clipkit/`
- `04_saturation_notes/`
- `05_codon_processing/`
- `06_concat/`
- `07_iqtree/`
- `08_mrbayes/`
- `09_final_tree/`
- `logs/`
- `phylo_config.json`
- FASTA、NEXUS、tree、log、tsv、csv 等真实数据和运行结果

## 服务器使用建议

在服务器上建议先运行：

```bash
module avail mafft
module avail iqtree
module avail mrbayes
```

如果学校允许 conda/mamba，可以使用自己的环境：

```bash
conda create -n phylo -c conda-forge -c bioconda python=3.11 mafft clipkit iqtree mrbayes
conda activate phylo
```

正式长任务应按服务器规则提交到计算节点，例如使用 `sbatch`，不要直接在
login node 上长时间运行。
