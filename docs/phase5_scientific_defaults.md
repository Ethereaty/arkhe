# TreeWeaver 阶段 5 科学默认值审查

状态：阶段 5 实现前的冻结依据  
适用范围：Polycladida 的 COI、16S、18S、28S 单基因及联合系统发育分析  
审查原则：软件官方文档决定“参数是否合法以及具体做什么”；同行评议论文说明“领域内实际怎样使用”；TreeWeaver 策略只代表本项目的可复现默认值，不能冒充软件官方建议或普适生物学结论。

## 1. 结论摘要

1. 普通核糖体基因比对默认使用 `mafft --auto`。这是 MAFFT 官方提供的自动策略选择器，但不是“最准确方法”的保证；需要高级控制时才显式选择 G-INS-i、L-INS-i 或 E-INS-i。
2. COI 不直接做普通核苷酸比对。TreeWeaver 保留既有安全流程：遗传密码表 9、阅读框与内部终止检查、蛋白比对、回译、完整密码子验证、ClipKIT 密码子修剪和列坐标映射。
3. ClipKIT 的固定项目策略为 `-m kpic-gappy --codon --log`。`kpic-gappy`、`--codon`、`--log` 均为合法官方选项；选择该模式是 TreeWeaver 的可复现策略，不是 ClipKIT 对所有数据的唯一推荐。
4. IQ-TREE 联合数据默认采用 `-p <partition_file> -m MFP+MERGE`，ModelFinder 按默认 BIC 选模型并寻找可合并分区。正式分析同时使用 SH-aLRT 和 UFBoot；UFBoot 的 BNNI 优化会增加计算量并可能改变支持率估计。
5. 为 MrBayes 准备模型时，IQ-TREE 可合法使用 `-mset mrbayes` 限定候选模型。IQ-TREE 的最终 ML 模型不能不经检查直接复制成 MrBayes 模型；映射或近似必须逐分区记录并警告。
6. MrBayes 的代数不是收敛证据。TreeWeaver 分别解析 ASDSF、PSRF、ESS，只有全部达到所选阈值时才标记 `FORMAL_COMPLETE`。
7. COI 饱和度检验默认关闭；启用时只负责导出输入和记录 DAMBE/Xia 结果，不自动删除第三密码子位点，也不自动替用户作最终数据集选择。

## 2. MAFFT

### 2.1 官方依据

[MAFFT 官方手册](https://mafft.cbrc.jp/alignment/software/manual/manual.html)说明：

- `--auto` 根据数据规模在 L-INS-i、FFT-NS-i 和 FFT-NS-2 中选择；它不是简单等同于 L-INS-i。
- G-INS-i 的完整命令是 `--globalpair --maxiterate 1000`，适合长度相近且整体可比对的序列，官方建议约 200 条以内。
- L-INS-i 的完整命令是 `--localpair --maxiterate 1000`，适合存在一个可局部比对区域的序列，官方建议约 200 条以内。
- E-INS-i 的完整命令是 `--ep 0 --genafpair --maxiterate 1000`，适合含较大不可比对区域或长内部缺口的序列，官方建议约 200 条以内。

### 2.2 Polycladida 文献中的实际使用

- Aguado et al. (2017) 对 cox1 和 16S 分别使用 MAFFT E-INS-i，再按 16S 与 cox1 三个密码子位置构建四分区联合矩阵；见[论文全文](https://metagusano.github.io/publications/2017_Aguado.pdf)。
- Dittmann et al. (2019) 对 28S 及 18S+28S 比较 MUSCLE、MAFFT Q-INS-i 与 E-INS-i，明确指出不同比对方法可产生不同拓扑，且无法给出对所有数据都无歧义的单一推荐；见[论文正文](https://link.springer.com/article/10.1007/s13127-019-00415-1)。
- Oya et al. (2022) 的 Boniniidae 18S+28S 数据通过 MAFFT `Auto` 选择到 L-INS-i，之后用 ClipKIT；见[论文全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9683627/)。

### 2.3 TreeWeaver 策略

| 场景 | 精确参数 | 分类 | 适用 | 不适用或需警告 | 主要影响 |
|---|---|---|---|---|---|
| 普通模式 | `mafft --auto input.fasta` | 官方合法；TreeWeaver 默认 | 常规 16S、18S、28S，用户没有充分理由指定算法 | 不保证每个数据集最优；不能把自动选择结果写成固定 L-INS-i | 科学与计算均可能变化；实际算法必须记录 |
| 高级 G-INS-i | `mafft --globalpair --maxiterate 1000 input.fasta` | 官方建议参数 | 长度相近、全长同源、整体可比对，约 200 条以内 | 片段长度差异大或有长不可比区域 | 可能改变同源列；计算更慢 |
| 高级 L-INS-i | `mafft --localpair --maxiterate 1000 input.fasta` | 官方建议参数 | 存在可信局部同源区域，约 200 条以内 | 大量长内部缺口时不应机械使用 | 可能改变同源列；计算更慢 |
| 高级 E-INS-i | `mafft --ep 0 --genafpair --maxiterate 1000 input.fasta` | 官方建议参数 | 长内部缺口或大片不可比区域，约 200 条以内 | 大规模数据计算成本高 | 可能改变同源列；计算显著增加 |

`--auto` 选择的实际策略、完整命令、MAFFT 版本、输入和输出哈希都必须进入 provenance。算法选择会影响同源性假设，因此属于科学设置，不只是计算设置。

## 3. COI 与 ClipKIT

### 3.1 官方与方法依据

[ClipKIT 官方文档](https://jlsteenwyk.com/ClipKIT/advanced/index.html)定义 `kpic-gappy` 为保留简约信息位点与恒定位点、同时按缺口阈值修剪的模式；`--codon` 以密码子为单位处理，`-l/--log` 生成位点日志。[ClipKIT 方法论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC7735675/)给出了 `kpic-gappy` 的判定逻辑及默认 0.9 缺口阈值。

IQ-TREE 官方教程说明：密码子数据长度不能被 3 整除时程序会停止；指定非标准遗传密码需要明确的数据类型代码。TreeWeaver 的 COI 翻译与回译仍采用 NCBI Translation Table 9，这是 Polycladida/扁形动物线粒体研究中的实际做法。Aguado et al. (2017) 按 cox1 的 1、2、3 位分区；2026 年的 Polycladida 深时研究也明确使用表 9 的密码子感知分析，见[研究正文](https://link.springer.com/article/10.1007/s13127-026-00699-0)。

### 3.2 TreeWeaver 固定安全策略

精确流程：

1. 输入 COI 的 `reading_frame` 必须已配置或经用户确认，`genetic_code=9` 为 Polycladida 项目预设而非对所有动物的默认。
2. 翻译前检查可解析字符、方向、长度与完整密码子；内部终止或无法保证阅读框时停止自动流程并要求复核。
3. 先翻译为蛋白，再对蛋白执行 MAFFT；随后按原始密码子回译为核苷酸比对。
4. 回译后再次验证每条序列与每列密码子结构。
5. 执行 `clipkit COI.codon_aligned.fasta -m kpic-gappy --codon --log -o COI.trimmed.fasta`；实际程序版本若采用不同长短参数拼写，应记录解析后的等价命令。
6. 保存 ClipKIT 原始日志和“原始核苷酸列 → 修剪后列 → 密码子/密码子位置”的坐标映射。
7. 仅在相位得到证明后，从同一个 COI123 生成 COI12 和 COI3；不得在普通核苷酸 ClipKIT 结果上机械删除第 3、6、9……列。

这套流程会改变比对与保留位点，属于科学设置。`--log` 与坐标映射主要影响可审计性，不改变分析结果。`kpic-gappy` 是 TreeWeaver 的固定复现策略；ClipKIT 当前文档对不确定用户推荐的是默认 `smart-gap`，两者并不相同，冲突在此明确记录。

## 4. IQ-TREE 3

### 4.1 官方依据

[IQ-TREE 官方命令参考](https://iqtree.github.io/doc/Command-Reference)和[官方教程](https://iqtree.github.io/doc/Tutorial)支持以下结论：

- `-p <partition_file> -m MFP+MERGE` 在模型选择后重建树，并用贪心算法寻找可合并的分区方案。
- ModelFinder 默认以最小 BIC 选择模型；AIC/AICc 必须显式改选。
- `-mset mrbayes` 是合法语法，可把候选基础模型限制为 MrBayes 支持的集合。
- UFBoot 至少应使用 1,000 次重复；SH-aLRT 应使用至少 1,000 次重复，二者可以同一次运行计算。
- `-bnni` 用 bootstrap 比对上的 NNI 进一步优化 UFBoot 树；官方在严重模型违背时推荐，约增加一倍计算时间，并降低支持率被高估的风险。

### 4.2 TreeWeaver 预设

统一基础片段为：

```text
iqtree3 -p <partition_file> -m MFP+MERGE -T <threads> --seed <seed> --prefix <run_prefix>
```

| 预设 | 追加参数 | 分类 | 适用 | 不适用或限制 | 主要影响 |
|---|---|---|---|---|---|
| `TEST` | `-B 1000` | TreeWeaver 验证预设；满足 UFBoot 官方最低建议 | 验证命令、文件和小规模试跑 | 不得用于正式结果标签；无 SH-aLRT、无 BNNI | 科学支持值与计算量均不同 |
| `EXPLORATORY` | `--alrt 1000 -B 1000 -bnni` | TreeWeaver 探索预设 | 数据探索和参数检查 | 不标记正式完成 | 比 TEST 更保守且约增加 BNNI 成本 |
| `FORMAL` | `--alrt 1000 -B 5000 -bnni` | TreeWeaver 正式候选预设 | 计划用于报告或发表的分析 | 5,000 不是 IQ-TREE 的普适官方要求；不能替代数据和模型诊断 | 增加支持率精度与计算量，BNNI 可能改变支持值 |
| `CUSTOM` | 用户显式参数 | 用户策略 | 有方法学理由并完整记录 | 缺少支持重复数、种子或模型策略时拒绝正式标签 | 依参数而定 |

将 FORMAL 固定为 5,000 次 UFBoot 是项目保守策略，不是软件官方规定。Polycladida 文献中既有 1,000 次 UFBoot 的做法，例如 Aguado et al. (2017) 和 2026 深时研究；领域惯例不能证明 5,000 对所有数据都必要。

### 4.3 模型与分区产物

TreeWeaver 必须保留 `.iqtree`、`.log`、`.model.gz`、`.best_scheme.nex` 或版本实际生成的等价原始文件。`model_summary.tsv` 必须解析 IQ-TREE 报告中的最终模型与最终合并分区，禁止写成 `AUTO` 或仅回显命令中的 `MFP+MERGE`。

用于 MrBayes 的独立模型准备命令可采用：

```text
iqtree3 -p <partition_file> -m MF -mset mrbayes -T <threads> --seed <seed> --prefix <mb_model_prefix>
```

这只是获得 MrBayes 支持范围内的候选模型/分区方案，不代表 IQ-TREE ML 树与 MrBayes BI 树共享同一分析，也不允许把 IQ-TREE 树作为 MrBayes 起始树。模型到 `lset`/`prset` 的映射必须显式；任何无法精确表达的频率或速率模型都标记 `APPROXIMATED` 并给出警告，不得静默降级。

## 5. MrBayes 3.2.7

### 5.1 官方依据

[MrBayes 官方站点](https://nbisweden.github.io/MrBayes/manual.html)链接的 3.2 手册说明：默认 `nruns=2`、`nchains=4`、`samplefreq=500`、`diagnfreq=5000`、相对 burn-in 25%；这些是软件默认值，不是任何具体生物数据的充分运行长度。

手册进一步指出：

- 多个独立 run 用于在线比较树样本；ASDSF 应随收敛趋近 0，低于 0.01 是很好的收敛指示，0.01–0.05 是否可接受取决于分析目的。
- PSRF 比较 run 内与 run 间方差，收敛时应接近 1；ESS 是有效独立后验抽样数。快速教程指出 ESS 低于 100 时应考虑延长，但这不是保证收敛的充分条件。
- `stoprule=yes stopval=0.01` 可按 ASDSF 自动停止，但要求多于一个 run。TreeWeaver 正式预设不默认启用该停止规则，以便保持预设代数可追踪并由统一状态解析器判断。
- 检查点由 `checkpoint`/`checkfreq` 产生；续跑必须存在匹配的 `.ckp`，并以相同输出文件名执行 `mcmc ... append=yes`。

### 5.2 TreeWeaver 预设

所有预设均使用 `nruns=2 nchains=4 relburnin=yes burninfrac=0.25`；每个分区的 `lset`、`prset`、`unlink`、`ratepr` 来自结构化模型配置，而不是由预设硬编码。

| 预设 | 精确 MCMC 参数 | 分类 | 适用 | 不适用或限制 | 主要影响 |
|---|---|---|---|---|---|
| `TEST` | `ngen=100000 samplefreq=100 diagnfreq=1000 nruns=2 nchains=4 burninfrac=0.25` | TreeWeaver 验证预设 | 检查 NEXUS、模型、文件和速度 | 不得标记探索或正式结果 | 抽样少，结果不可靠风险高 |
| `EXPLORATORY` | `ngen=2000000 samplefreq=500 diagnfreq=10000 nruns=2 nchains=4 burninfrac=0.25` | TreeWeaver 探索预设 | 数据探索 | 即使收敛也默认保持探索标签 | 科学抽样和计算量增加 |
| `FORMAL` | `ngen=10000000 samplefreq=1000 diagnfreq=10000 nruns=2 nchains=4 burninfrac=0.25` | TreeWeaver 正式候选预设 | 正式候选分析 | 代数不能保证收敛 | 科学抽样和计算量显著增加 |
| `EXTENDED` | `ngen=20000000 samplefreq=1000 diagnfreq=10000 nruns=2 nchains=4 burninfrac=0.25` | TreeWeaver 延长预设 | FORMAL 未收敛后的预先规划长跑 | 不能自动当作收敛证明 | 主要增加抽样与计算量，也可能改变后验估计 |
| `CUSTOM` | 用户显式参数 | 用户策略 | 有明确方法学理由 | 缺少两次独立 run 或诊断配置时不能得到正式完成标签 | 依参数而定 |

这些代数来自项目分级策略，也与部分 Polycladida 文献的量级相符，但不是官方推荐的通用“最佳代数”。例如：Aguado et al. (2017) 使用两个独立 run、四条链、100 万代；Dittmann et al. (2019) 使用至少 500–1,000 万代并运行到 ASDSF < 0.01；2026 深时研究使用两个独立 run、四条链、1,000 万代、每 1,000 代采样。不同论文做法本身存在差异。

### 5.3 收敛状态政策

TreeWeaver 默认正式阈值：

```text
ASDSF average <= 0.01
ASDSF maximum: 必须成功解析并报告，不设虚构的官方统一阈值
PSRF: 所有可评估参数接近 1.0；项目判定区间 0.99–1.01
ESS: 所有可评估参数 >= 200
```

其中 ASDSF 0.01 与 PSRF 接近 1 来自 MrBayes 手册；ESS 200 是 TreeWeaver 更保守的项目阈值，也见于部分 Polycladida 实际研究，例如 Oya et al. (2022) 报告所有 ESS > 209。MrBayes 快速教程只说 ESS < 100 时可能需要延长，因此不得把 200 写成 MrBayes 官方硬性规则。

状态规则：

- 外部程序正常结束但诊断缺失：`execution=SUCCEEDED`，`convergence=UNKNOWN`，最高只到 `FORMAL_CANDIDATE`。
- 任一正式阈值失败：`convergence=NOT_CONVERGED`，最高只到 `FORMAL_CANDIDATE`。
- 全部要求成功解析且通过：才可为 `FORMAL_COMPLETE`。
- 续跑只增加用户确认的精确代数（100 万、500 万、1,000 万或自定义），保留原始配置、模型、`nruns`、`nchains`、随机身份、输入哈希与输出前缀一致性；不一致时拒绝续跑。

## 6. COI 替换饱和度

### 6.1 方法依据

Xia et al. (2003) 提出基于信息熵的替换饱和指数 Iss；原始论文见[PubMed 与 DOI](https://pubmed.ncbi.nlm.nih.gov/12470932/)。[Xia & Lemey 的正式方法章节](https://dambe.bio.uottawa.ca/publications/2009PhylHandbookChap20.pdf)说明：Iss 接近 1 表示接近完全饱和，但真正判定应把观测 Iss 与随 OTU 数、序列长度和树形对称性变化的临界 Iss.c 比较；若 Iss 不小于 Iss.c，则有严重饱和风险。[DAMBE7 软件论文](https://pubmed.ncbi.nlm.nih.gov/29669107/)说明该工具可在 macOS、Linux 和 Windows 使用。

Polycladida 研究确实报告过 cox1 第三位点的饱和问题，但处理并不统一。2026 深时研究发现第三位点转变饱和，同时选择密码子模型而不是把“检测到饱和”机械等同于“删除第三位点”。因此饱和检验结果只是一项数据诊断，不是自动删位规则。

### 6.2 TreeWeaver 策略

- 默认：`saturation.enabled=false`。
- 启用位置：COI123/COI12/COI3 已安全生成后、联合矩阵构建前。
- TreeWeaver 生成 DAMBE 输入、中文版/英文版操作说明和待填结果表，随后进入 `WAITING_FOR_SATURATION_RESULT`。
- 用户可以分别录入 COI123、COI12、COI3 的 OTU 数、有效长度、Iss、对称树 Iss.c 与 p 值、极不对称树 Iss.c 与 p 值、DAMBE 版本和原始报告路径。
- 解释规则：仅当 Iss 显著低于相关 Iss.c 时记录“未显示严重饱和”；Iss 不低于任一相关 Iss.c、显著性不充分、两种树形结论冲突或样本规模超出方法可靠范围时记录 `UNCERTAIN_OR_SATURATED`，不得自动替用户选择数据集。
- 用户最终明确选择 COI123、COI12、二者分别建树或停止；不得自动删除第三位点。

检验与记录本身不改变数据。用户随后选择 COI12 或 COI123 会改变科学数据集；这一决定必须进入 resolved workflow、manifest、报告与结果标签。

## 7. Polycladida 研究证据矩阵

| 研究 | 标记 | 比对/修剪 | ML | BI | 对 TreeWeaver 的启示 |
|---|---|---|---|---|---|
| [Aguado et al. 2017](https://metagusano.github.io/publications/2017_Aguado.pdf) | cox1 + 16S | 分基因 MAFFT E-INS-i | IQ-TREE；四分区；1,000 bootstrap | MrBayes；2 runs × 4 chains × 1M；`-mset` 限制模型 | COI 密码子位置与 rRNA 分区；ML/BI 模型准备可独立 |
| [Bahia et al. 2017](https://doi.org/10.1007/s13127-017-0327-5) | 28S | 论文使用单个核糖体标记 | ML | 研究重点为 ML 与形态整合 | 单标记结果有价值，但不能冒充四基因联合证据 |
| [Dittmann et al. 2019](https://link.springer.com/article/10.1007/s13127-019-00415-1) | 28S；18S+28S | MUSCLE、Q-INS-i、E-INS-i 多方案比较 | RAxML；500–1,000 bootstrap | MrBayes；5–10M 或至 ASDSF < 0.01 | 比对、模型、外群和采样都可能改变拓扑；ML/BI 不应强制合并 |
| [Oya et al. 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9683627/) | 18S + 28S | MAFFT Auto→L-INS-i；ClipKIT kpic | RAxML；1,000 bootstrap | MrBayes；2 runs × 4 chains × 2M；25% burn-in；报告 ASDSF/PSRF/ESS | 报告多个收敛指标，而不是只看程序结束 |
| [Tsuyuki et al. 2024 数据与论文资料](https://doi.org/10.6084/m9.figshare.c.7463608.v1) | 18S + 28S + 16S + COI | 四基因联合数据 | 提供 ML 树 | 提供 BI 树 | 四基因联合在 Boninia/Polycladida 分类研究中已有实际基础 |
| [Liu et al. 2026](https://doi.org/10.3897/zse.102.175615) | 18S + 28S + 16S + COI | 四基因联合 | ML | BI | 新种研究使用完整四标记组合，支持本项目数据结构 |
| [Cuadrado et al. 2026](https://link.springer.com/article/10.1007/s13127-026-00699-0) | cox1 | MAFFT；表 9 密码子感知 | IQ-TREE；BIC；1,000 UFBoot + SH-aLRT | MrBayes；2 runs × 4 chains × 10M | 表 9、密码子结构和饱和诊断必须显式处理 |

这些论文彼此并不形成单一“领域标准”：标记数、比对算法、模型选择准则、bootstrap 次数、MCMC 代数和 burn-in 均有差异。TreeWeaver 的预设目的是让差异显式、可复现、可覆盖，而不是消除研究者判断。

## 8. 科学设置与纯计算设置的边界

| 设置 | 类型 | 理由 |
|---|---|---|
| MAFFT 算法、ClipKIT 模式/阈值、COI 阅读框/遗传密码、是否采用 COI12、分区与替换模型 | 科学设置 | 可改变比对列、数据矩阵、似然模型或拓扑/支持率 |
| IQ-TREE bootstrap 类型与次数、BNNI、MrBayes run/chain/代数/采样/burn-in、收敛阈值 | 科学与统计设置 | 可改变支持值、后验估计或可靠性判断 |
| 线程数、可执行文件路径、日志刷新频率 | 主要是计算设置 | 正常确定性实现下不应改变分析定义，但仍需记录以便复现与诊断 |
| 随机种子 | 复现设置兼具统计影响 | 分析定义相同，但随机搜索和抽样轨迹可能改变结果 |
| 输出前缀、run 目录 | provenance 设置 | 不应改变科学结果，但防止覆盖和错误复用 |

资源预设（本地 4 线程、服务器 16 线程、自定义）不得偷偷修改模型、bootstrap、MCMC 或数据集。任何科学设置改变都必须形成新的 resolved workflow 修订和新的 run。

## 9. 阶段 5 实现守则

1. 本文档列出的预设必须在单一结构化 preset registry 中实现；界面只选择预设，执行器只消费解析后的不可变配置。
2. 每次运行记录完整命令、软件版本、实际自动选择结果、随机种子、输入/输出哈希、开始/结束时间和退出码。
3. 程序成功、数据 QC、分析可靠性、MCMC 收敛必须是独立状态。
4. 不得因论文曾使用某个参数而把它写成强制的普适默认；不适用场景必须允许用户选择高级或自定义配置。
5. 本阶段不自动安装或修改 MAFFT、ClipKIT、IQ-TREE、MrBayes、DAMBE，也不因当前机器缺少工具而改变用户环境。
> TreeWeaver was renamed to ARKHE after Phase 5. Historical names and paths below are retained for provenance.
