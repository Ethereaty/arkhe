# ARKHE 中文使用教程

ARKHE 是面向多基因系统发育分析的项目化、可复现命令行平台。它将项目数据、taxon metadata、序列 QC、MAFFT、ClipKIT、COI 密码子处理、多基因拼接、IQ-TREE、MrBayes、树比较和可复现性记录组织成一条可追踪的流程。

> [!IMPORTANT]
> 程序成功结束不等于分析结果已经可靠。MrBayes 结果还必须单独检查 ASDSF、PSRF、ESS 和原始 trace。

## 目录

- [1. 快速开始](#1-快速开始)
- [2. 项目结构](#2-项目结构)
- [3. 添加序列输入](#3-添加序列输入)
- [4. 设置样本角色](#4-设置样本角色)
- [5. 常用命令](#5-常用命令)
- [6. 运行前检查](#6-运行前检查)
- [7. IQ-TREE 资源设置](#7-iq-tree-资源设置)
- [8. MrBayes MPI 与串行版](#8-mrbayes-mpi-与串行版)
- [9. 运行结果和证据](#9-运行结果和证据)
- [10. 正确性与可复现性原则](#10-正确性与可复现性原则)
- [11. 常见问题](#11-常见问题)

## 1. 快速开始

进入你希望保存项目的普通工作目录，然后直接启动 ARKHE：

```bash
mkdir -p ~/Desktop/my_phylo_project
cd ~/Desktop/my_phylo_project
arkhe
```

不带参数的 `arkhe` 会打开交互式项目首页。当前目录没有 ARKHE 项目时，可选择：

```text
1. 创建新项目
2. 打开已有项目
3. 继续最近一次分析
4. 环境检查
5. 退出
```

创建项目后，最省事的方式是直接粘贴 accession：

```text
KC869850
AB123456
```

逗号、空格和换行都可以混用，例如 `KC869850, AB123456`。ARKHE 会完成 accession 解析、NCBI 下载、raw FASTA、cleaned FASTA，并引导设置样本角色，然后回到项目界面继续分析。用户不需要先制作 FASTA 或手动编辑表格。

也可以导入 accession 文本文件、CSV/XLSX 表格或已有 FASTA。已有数据和旧项目不会因此失效。

### 不进入首页的简洁命令

```bash
arkhe init                    # 在当前目录创建项目
arkhe add-accessions          # 添加并下载 accession
arkhe run                     # 启动分析
arkhe resume                  # 继续最近一次分析
arkhe status                  # 查看项目状态
```

ARKHE 默认始终把启动命令时的当前目录作为项目候选，不会从 Python 安装位置推测项目目录。若当前目录不可写，会直接报错；若不是项目，`arkhe` 会进入创建/打开流程，而 `arkhe run` 不会偷偷创建项目或空 run。

单独执行环境检查：

```bash
arkhe preflight
```

该命令不会创建项目、run、日志、状态文件、输出目录或任何报告文件。

建议的首次流程是：

1. 在普通工作目录运行 `arkhe`。
2. 创建项目并粘贴 accession，或导入表格/FASTA。
3. 在向导中设置 ingroup、outgroup 和 focal；需要时再做 taxon audit。
4. 执行环境检查；需要时运行 taxon audit。
5. 从项目界面启动分析并确认科学参数。
6. 核对结果、原始日志和收敛指标。

### 随时取消

- 输入 `q`、`quit` 或 `exit`：安全退出 ARKHE。
- 输入 `0`：取消当前操作或返回上一层。
- 按 `Ctrl-C` 或遇到输入结束：安全退出，不显示 Python traceback。

取消输入向导不会创建 run，也不会把未完成的数据来源写入项目状态。

## 2. 项目结构

新项目使用 `project.json` 保存项目元数据，并保留 `.arkhe_project` 标记以兼容已有识别逻辑。用户看到的典型结构如下：

```text
project_root/
├── .arkhe_project
├── project.json
├── taxa.tsv
├── input/
│   ├── accessions/
│   ├── raw/
│   └── cleaned/
├── runs/
│   └── <run_id>/
│       ├── run_config.json
│       ├── status.json
│       ├── manifest.json
│       ├── logs/
│       └── tmp/
├── results/
└── logs/
```

`input/raw/` 保存导入或下载得到的原始标准化 FASTA，`input/cleaned/` 保存完成格式规范化、等待后续科学 QC 的 FASTA，`input/accessions/` 保存 accession 输入记录。这里的 `cleaned` 不等于已经通过序列质量、翻译或比对检查；正式分析仍会单独执行 QC。ARKHE 会管理这些路径；来源归档、workflow、report 等支持目录只在真正需要时创建。

旧项目中的 `00_raw`、`06_concat`、`07_iqtree`、`08_mrbayes` 等目录仍然兼容；打开旧项目时不会强制迁移或破坏原结果。

### 项目和 run 的边界

| 文件 | 用途 | 是否应手动修改 |
|---|---|---|
| `project.json` | 长期项目配置 | 可在了解 schema 后修改 |
| `taxa.tsv` | taxon 角色和展示信息的项目级真值源 | 可编辑，但必须再次 audit |
| `run_config.json` | 单次 run 的不可变快照 | 不应手动改写 |
| `status.json` | 执行、数据 QC、可靠性和收敛状态 | 不应作为手动配置 |
| `manifest.json` | 命令、版本、时间、退出码和哈希 | 不应手动改写 |

> [!NOTE]
> 从另一个工作目录启动 ARKHE 时，分析文件仍应只写入对应项目的独立 run 目录。

## 3. 添加序列输入

ARKHE 支持四种面向用户的输入方式。

### 3.1 直接粘贴 accession

在创建项目或运行 `arkhe add-accessions` 后，直接输入一个或多个 accession。支持空格、逗号和换行分隔，也会自动去除重复项。

同一物种的不同基因来自不同 accession 时，ARKHE 会询问它们是否属于同一个体/同一拼接单位；只有用户明确确认后才使用共同 `taxon_id`，不会按物种名擅自拼接。

NCBI 下载需要联系人邮箱。首次输入有效邮箱后，ARKHE 可将其保存到用户配置中，后续项目不必反复输入。也可以提前设置：

```bash
arkhe config set-email your.name@example.org
```

### 3.2 accession 文本文件

TXT、TSV 或 CSV 可以有表头，也可以只有 accession 列。ARKHE 会先解析和预览候选项，再执行下载。

### 3.3 Excel/CSV 表格

XLSX、CSV 和 TSV 表格可直接作为 accession 来源，不需要先复制成纯文本。使用清晰的 `accession` 列即可，该列不必排在第一列；无法识别的行会报告给用户，而不是静默忽略。

### 3.4 已有 FASTA

可逐个选择 FASTA，也可选择一个文件夹，让 ARKHE 按文件名识别 `COI`/`CO1`/`COX1`、`16S`、`18S` 和 `28S`。导入前会先验证全部文件，避免后一个文件出错时留下半套输入。

#### 后续添加本地目标物种序列

如果 accession 数据已经下载，又需要补入本地的新种序列，不需要重新建项目或重新下载。在项目文件夹中运行 `arkhe`，依次选择：

1. `添加或导入序列`；
2. `添加本地目标物种 FASTA（支持文件夹/多文件）`；
3. `选择本地 FASTA 文件或文件夹`。

然后可以直接把上一级文件夹拖入 Terminal，也可以一次拖入多个 FASTA，或分几次逐个添加。每次输入后按 Enter；全部添加完后，在空白行再按一次 Enter。ARKHE 会检查文件夹当前层和下一层；同一基因的多个文件会合并导入。

文件名含 `COI`/`CO1`/`COX1`、`16S`、`18S` 或 `28S` 时会自动识别基因；无法识别时会请用户手动指定。路径不存在、文件夹为空、文件无法读取或 FASTA 内容不合格时，ARKHE 会留在当前导入流程要求重试；现有 accession 和项目数据不会丢失。

新项目的默认用户可见文件位置：

| 基因 | 默认文件 | 类型 |
|---|---|---|
| COI | `input/raw/COI.fasta`、`input/cleaned/COI.fasta` | 蛋白编码基因 |
| 16S | `input/raw/16S.fasta`、`input/cleaned/16S.fasta` | rDNA |
| 18S | `input/raw/18S.fasta`、`input/cleaned/18S.fasta` | rDNA |
| 28S | `input/raw/28S.fasta`、`input/cleaned/28S.fasta` | rDNA |

FASTA 中应始终使用稳定的 `taxon_id`：

```fasta
>Focal_taxon
ATGACT...
>Outgroup_A
ATGACC...
```

请遵守以下规则：

- 同一 taxon 在所有基因中使用完全相同的 `taxon_id`。
- 不要在 FASTA header 中通过增加特殊前缀来判断外群。
- `display_name` 只用于报告和 iTOL 展示，不会替代 FASTA、NEXUS 或树文件中的 `taxon_id`。
- 不要把空序列、重复 taxon 或无法解析的非法字符当成可用输入。

### COI 注意事项

COI 需要明确的 `reading_frame` 和 `genetic_code`。ARKHE 会检查翻译、内部终止密码子和完整密码子。只有在密码子相位得到保证后，才能生成 COI123、COI12 和 COI3。

ARKHE 不会自动决定删除第三密码子位点，也不会在普通修剪结果上机械删除第 3、6、9……列。

## 4. 设置样本角色

导入序列后，ARKHE 会显示编号列表并询问 outgroup 和 focal；其余样本会明确设为 ingroup。之后也可以从项目主页选择“修改项目设置”→“交互设置 ingroup / outgroup / focal”，不必打开表格编辑器。

`taxa.tsv` 仍是项目级真值源，适合高级用户批量编辑。示例：


```tsv
schema_version	taxon_id	display_name	role	focal	notes
1	Focal_taxon	目标物种	ingroup	yes	目标样本
1	Ingroup_taxon	内群物种	ingroup	no	无
1	Outgroup_A	外群 A	outgroup	no	无
```

### 字段规则

| 字段 | 规则 |
|---|---|
| `taxon_id` | FASTA、NEXUS 和树文件中的稳定名称；必须唯一 |
| `display_name` | 报告和 iTOL 展示名称 |
| `role` | 只允许 `ingroup`、`outgroup` 或 `unassigned` |
| `focal` | 只允许 `yes` 或 `no` |
| `notes` | 自由备注 |

### 外群和定根参考

- `biological_outgroups` 是项目定义的全部外群。
- `rooting_reference` 是实际用于定根的单个 taxon 或外群 clade。
- 多外群不会被直接拼接成非法的 MrBayes `outgroup` 命令。
- 外群设置不会重建或覆盖 partition model。

## 5. 常用命令

### 查看帮助和版本

```bash
arkhe --help
arkhe --version
```

### 打开交互式项目启动器

```bash
arkhe
```

### 项目操作

```bash
arkhe init
arkhe open "/你的项目路径"
arkhe add-accessions
arkhe download
arkhe run
arkhe resume [RUN_ID]
arkhe status
```

`init`、`add-accessions`、`run`、`resume` 和 `status` 默认操作当前目录。路径中有空格时请用引号包住。

### 用户配置与外部工具

```bash
arkhe config
arkhe config set mafft /路径/mafft
arkhe config unset mafft
arkhe config set-email your.name@example.org
arkhe config unset-email
arkhe tools status
arkhe tools install
```

`arkhe tools install` 是工具管理入口：当前内置安装流程只覆盖 MPI MrBayes；MAFFT、ClipKIT、IQ-TREE 和已有 MrBayes 可用 `arkhe config set TOOL PATH` 登记，不会伪装成已自动安装。

配置文件位置：

- macOS：`~/Library/Application Support/ARKHE/config.json`
- Linux：`~/.config/arkhe/config.json`

工具搜索顺序为：用户配置路径 → ARKHE 用户工具目录 → `PATH` → `/opt/homebrew/bin` → `/usr/local/bin`。最后两个路径同时兼容 Apple Silicon 和 Intel Homebrew 的常见安装位置。

### 旧参数兼容模式

已有脚本无需立即改写。以下参数继续支持：

```bash
arkhe --project-root "/你的项目路径"
arkhe --project-root "/你的项目路径" --input-dir "/你的输入路径"
arkhe --project-root "/你的项目路径" --resume [RUN_ID]
arkhe --project-root "/你的项目路径" --project-info
arkhe --project-root "/你的项目路径" --list-runs
arkhe --project-root "/你的项目路径" --run-info RUN_ID
arkhe --project-root "/你的项目路径" --audit-taxa
arkhe --preflight
```

这些是高级兼容参数。未提供 `--project-root` 时，ARKHE 以当前工作目录为准；相对路径也相对于当前工作目录解析，而不是相对于程序安装目录。`--project-info`、`--list-runs` 和 `--run-info` 等查看操作不会创建新 run 或改写历史 run。但是，单独使用 `--project-root PATH` 或 `--input-dir PATH` 会进入旧执行模式：程序会在显示交互菜单前确保项目存在（必要时创建并登记项目），并立即创建一个 run，因此这两种写法不是只读打开。只查看项目时请使用 `arkhe status` 或上述只读参数；开始分析时优先使用 `arkhe run`，它在用户确认任务前不会创建 run。

taxon metadata 审计会在项目报告目录中生成：

- `taxon_gene_matrix.tsv`
- `ingroup_taxa.txt`
- `outgroup_taxa.txt`
- `focal_taxa.txt`
- `unassigned_taxa.txt`
- `taxon_metadata_validation_report.tsv`

## 6. 运行前检查

环境检查有两个等价入口：

```bash
arkhe preflight
arkhe --preflight
```

preflight 检查：

- Python；
- Biopython；
- MAFFT；
- ClipKIT；
- IQ-TREE；
- MrBayes；
- 用户工具配置是否有效。

典型输出：

```text
ARKHE environment check

Python:
PASS

Biopython:
PASS

MAFFT:
MISSING

Exit code:
0 = all available
1 = missing tools
2 = configuration error
```

preflight 是严格只读操作。它不会创建 `project.json`、`project_state.json`、`runs/`、日志、输出目录或报告，不会生成 run ID，也不会启动 pipeline。即使在一个完全空的目录中运行，目录内容也应保持不变。

preflight 不会因为未检测到外部工具而自动安装软件或修改用户环境。

ARKHE 会拒绝把下列位置作为项目根目录：`site-packages`、`dist-packages`、Python Framework、ARKHE 程序安装目录和系统目录（及其子目录）。

## 7. IQ-TREE 资源设置

| 选项 | IQ-TREE 参数 | 说明 |
|---|---|---|
| 自动 | `-T AUTO` | 不设 ARKHE 人为上限 |
| 最多 8 核 | `-T AUTO -ntmax 8` | 限制自动选择上限 |
| 最多 12 核 | `-T AUTO -ntmax 12` | 常用推荐值 |
| 最多 16 核 | `-T AUTO -ntmax 16` | 适用于资源充足的环境 |
| 自定义 `N` | `-T AUTO -ntmax N` | `N` 必须为正整数 |

“最多 12 核”不等于“实际使用 12 核”。ARKHE 只从 IQ-TREE 明确输出的 `BEST NUMBER OF THREADS` 等字段记录实际线程数。软件未明确报告时，ARKHE 不会猜测。

如果自定义 `N` 超过操作系统报告的逻辑核数，ARKHE 只提示警告，因为服务器调度器、容器和 CPU affinity 可能使系统报告值与实际配额不同。

## 8. MrBayes MPI 与串行版

普通串行 MrBayes 通常只使用 1 个有效进程。MPI 版可以让多个链通过 MPI 进程运行，但文件名中带有 `mpi` 不等于真正通过 MPI 验证。

### 验证条件

ARKHE 同时检查：

- MrBayes 启动或构建信息明确包含 MPI；
- `mpicc` 与 `mpirun`/`mpiexec` 属于同一 MPI 类型、相同版本和同一安装根；
- 可执行文件架构相容；
- 真实 8 进程 smoke test 返回 0；
- 小型 NEXUS 以 `2 runs × 4 chains` 运行并生成非空结果；
- 日志没有明显 MPI 错误并包含正常完成标志。

只有全部通过才显示 `MPI_MRBAYES_VERIFIED`。编译完成但 smoke test 失败，或当前环境无法执行 live test，都不能写成“验证成功”。

### 为什么默认是 8 个 MPI 进程

```text
nruns = 2
nchains = 4
总链数 = 2 × 4 = 8
```

默认 MPI 进程数等于总链数。`nruns`、`nchains`、`temperature` 和 `ngen` 都是科学参数，不是普通资源开关。ARKHE 不会为了占满 CPU 而暗中更改它们。

### 查看工具状态

```bash
arkhe tools status
```

默认用户级工具目录：

```text
~/.local/share/arkhe/tools/
```

可以临时指定另一个目录：

```bash
export ARKHE_TOOL_HOME=/你的个人目录/ARKHE_tools
```

### 登记已有 MPI MrBayes

```bash
arkhe tools configure-mrbayes \
  --mb /路径/mb \
  --mpicc /同一套MPI/bin/mpicc \
  --launcher /同一套MPI/bin/mpirun
```

登记前会执行真实验证，失败时不会将工具标记为可用。

### 在个人目录编译 MPI MrBayes

如果服务器已有配套的 `mpicc` 和 `mpirun`：

```bash
arkhe tools install mrbayes-mpi \
  --mpicc /路径/mpicc \
  --launcher /路径/mpirun \
  --confirm
```

该操作使用用户级 prefix，不需要 `sudo`，不覆盖串行 MrBayes，并记录源码来源、archive SHA-256、构建命令、日志、可执行文件 SHA-256 和验证报告。

> [!WARNING]
> OpenMPI 的 `mpicc` 不能与 MPICH 的 `mpirun` 混用。如果系统没有 MPI runtime，ARKHE 不会自动下载、安装或修改用户环境。

### 串行回退

TEST 流程可以记录：

```text
MrBayes build: serial
Effective processes: 1
Status: SERIAL_MRBAYES
```

探路或正式分析不能静默回退。用户必须选择修复或安装 MPI、明确接受串行版或取消。

## 9. 运行结果和证据

优先检查以下文件：

| 文件 | 内容 |
|---|---|
| `workflow.resolved.json` | 解析后的科学与资源设置 |
| `run_config.json` | 本次 run 的不可变快照 |
| `status.json` | 执行、QC、可靠性与收敛状态 |
| `manifest.json` | 完整命令、版本、时间、退出码和文件哈希 |
| `reports/parameter_summary.tsv` | 请求参数与实际参数 |
| `reports/command_history.tsv` | 完整命令历史 |
| `reports/software_versions.tsv` | 软件版本 |
| `reports/methods_summary_zh.md` | 中文方法草稿 |
| `reports/methods_summary_en.md` | 英文方法草稿 |
| IQ-TREE `.log`/`.iqtree`/stdout/stderr | IQ-TREE 原始证据 |
| `mrbayes_mpi_validation.json` 和 `.log` | MPI smoke test 证据 |

不得仅因为某个输出文件存在，就把对应步骤标记为成功。外部工具至少应同时满足：

1. 退出码为 0；
2. 预期输出存在且非空；
3. 日志包含正常完成证据。

## 10. 正确性与可复现性原则

### 树和支持率

- ML 和 BI taxon 集合不完全一致时，默认停止合并并报告差异。
- 支持率只按完全相同的 bipartition/clade 映射。
- 不匹配的分支标记为 `NA`，不猜测或强制映射。
- 拓扑不一致时保留独立 ML 和 BI 树，另外输出 shared-clades 树。
- 重定根不应改变叶节点集合、非根化拓扑或叶节点间 patristic distance。

### 每次 run 的记录

`manifest.json` 应包含：

- ARKHE 版本；
- 输入文件 SHA-256；
- 完整配置和命令；
- 外部软件版本；
- 随机种子；
- 开始、结束时间和退出码；
- 输出文件哈希。

## 11. 常见问题

### 从任意目录启动后，文件会写到哪里？

没有显式指定项目时，ARKHE 将当前工作目录作为项目候选。该目录已有 `project.json` 时会打开它；没有项目时，无参数 `arkhe` 会提供创建或打开选项。分析产物写入所选项目的 `runs/<run_id>/`，不会写进 ARKHE 或 Python 的安装目录。

### 为什么不能把 site-packages 指定为项目目录？

这是防止污染 Python 安装的安全规则。ARKHE 会拒绝 `site-packages`、`dist-packages`、Python Framework、ARKHE 安装目录、系统目录及其子目录。请切换到桌面、文稿或其他普通可写工作目录。

### 输入一半时不想继续怎么办？

输入 `0` 返回上一层，输入 `q`、`quit` 或 `exit` 退出。取消向导不会生成 run，也不会把半成品输入登记为成功。

### 外群只有部分基因可以吗？

taxon audit 会将其报告为 partial gene coverage。是否可继续应依据实际分析要求和 QC 报告决定；不应将全为 `N`、`-` 或 `?` 的记录当成可用序列。

### 修改 `taxa.tsv` 后需要做什么？

重新运行 `--audit-taxa`，核对新的 taxon-gene matrix 和 validation report。不要手动修改历史 `run_config.json`。

### IQ-TREE 设置了 12 核，为什么日志显示更少？

`-ntmax 12` 只是上限。IQ-TREE 会根据数据和自身 benchmark 选择实际线程数。

### MrBayes 程序退出码为 0，就算收敛了吗？

不算。退出码只表明程序执行层没有以错误结束。必须单独检查 ASDSF、PSRF、ESS 和原始 trace。

### 检测不到外部软件时会自动安装吗？

不会。preflight 只做检查和报告，不会自动修改用户环境。

---

使用 ARKHE 时，应将“流程完成”、“数据通过 QC”、“分析可靠”和“MCMC 已收敛”视为四个需要分别核对的结论。
