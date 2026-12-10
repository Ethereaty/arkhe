# 阶段 5 参数预设

参数来源和方法差异见 `phase5_scientific_defaults.md`。预设是 TreeWeaver 的可复现策略，不是软件官方唯一标准。

## MAFFT

- 普通推荐：`--auto`。
- 高级 G-INS-i：`--globalpair --maxiterate 1000`。
- 高级 L-INS-i：`--localpair --maxiterate 1000`。
- 高级 E-INS-i：`--genafpair --maxiterate 1000 --ep 0`。

COI 中 MAFFT 对翻译后的蛋白序列工作，之后回译为完整密码子。若 `--auto` 日志没有报告实际内部策略，TreeWeaver 记录“未明确报告”，不会猜成 L-INS-i 等名称。

## ClipKIT

- COI：`-m kpic-gappy --codon --log`。
- 16S、18S、28S：`-m kpic-gappy --log`。

COI 必须保留翻译、内部终止检查、回译、完整密码子检查和 source-column mapping。

## IQ-TREE

模型方案与运行强度分开。普通模型方案为 `-p <partition> -m MFP+MERGE`，ModelFinder 使用默认 BIC。

| 档位 | 精确支持率参数 | 标签 | 用途 |
|---|---|---|---|
| 流程测试 | `-B 1000` | `TEST` | 检查完整流程，不用于论文结果 |
| 探路分析 | `--alrt 1000 -B 1000 -bnni` | `EXPLORATORY` | 检查拓扑、外群和数据问题 |
| 正式分析 | `--alrt 1000 -B 5000 -bnni` | `FORMAL_CANDIDATE` | 正式 ML 候选，仍需核对 |
| 高级自定义 | 合法范围内显式设置 | `CUSTOM` | 复现论文、审稿要求或敏感性分析 |

`-B` 小于 1000、SH-aLRT 小于 1000 会被拒绝。运行后必须解析实际最终模型和分区合并结果，不能只写 `AUTO`。

## MrBayes

| 档位 | 精确参数 | 标签 |
|---|---|---|
| 流程测试 | `ngen=100000 nruns=2 nchains=4 samplefreq=100 diagnfreq=1000 burninfrac=0.25` | `TEST` |
| 探路分析 | `ngen=2000000 nruns=2 nchains=4 samplefreq=500 diagnfreq=10000 burninfrac=0.25` | `EXPLORATORY` |
| 标准正式初始 | `ngen=10000000 nruns=2 nchains=4 samplefreq=1000 diagnfreq=10000 burninfrac=0.25` | `FORMAL_CANDIDATE` |
| 延长正式初始 | `ngen=20000000 nruns=2 nchains=4 samplefreq=1000 diagnfreq=10000 burninfrac=0.25` | `FORMAL_CANDIDATE` |
| 高级自定义 | 显式合法参数，至少两个独立 run | `CUSTOM` |

指定代数完成不等于收敛。只有 ASDSF、PSRF、ESS 等项目诊断全部成功解析并达到策略阈值，才可升级为 `FORMAL_COMPLETE`。

MrBayes 模型准备使用 IQ-TREE 官方支持的 `-mset mrbayes` 限制方式。模型映射逐分区记录 `nst`、`rates`、`statefreq`、pinvar、shape、等价性和警告；不能表达的模型拒绝，频率修饰无法精确复制时明确标为非完全等价。

## 计算资源

- 本地：4 threads。
- 服务器：16 threads。
- 自定义资源在后续高级入口设置。

线程只改变资源使用，不得改变模型、bootstrap、MCMC 或数据集选择。
> TreeWeaver was renamed to ARKHE after Phase 5. Historical names and paths below are retained for provenance.
