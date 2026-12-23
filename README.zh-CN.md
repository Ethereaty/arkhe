<p align="center"><picture><source media="(prefers-color-scheme: dark)" srcset="docs/assets/ARKHE-dark.svg"><img src="docs/assets/ARKHE-light.svg" alt="一只背上有树枝状花纹的微笑海生扁虫" width="116"></picture></p>

# ARKHE

**面向分类学研究的多基因建树与 COI 条形码分析**

由深圳大学 **Qi Zhong** 开发。

树上标着 *Amemiyaia pacifica* 的那个末端，究竟用了哪四条序列？

2026 年 6 月，我在研究海生扁形动物时写了 [TreeWeaver](https://github.com/Ethereaty/arkhe/tree/66b22ffacaec662f47d80502ccd8e7cd106a7db0)，用来自动完成多基因建树的几个步骤。同年 12 月，我公开了它的后续版本 ARKHE。现在，从一棵树就能查回对应的标本、序列、参数、软件版本和分析时的警告。

[运行示例](#运行示例) · [分析自己的数据](#分析自己的数据) · [中文教程](ARKHE_中文使用教程.md) · [English](README.md) · [下载版本](https://github.com/Ethereaty/arkhe/releases)

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/assets/records-zh-dark.svg">
  <img src="docs/assets/records-zh-light.svg" width="960" alt="五个分类单元的系统树和 COI 比对中的 15 列。高亮的 Amemiyaia pacifica 对应同一个样本的四条序列记录。">
</picture>

*高亮末端的样本编号为 `YO20170823_01`。* [四份原始记录](docs/readme-example/README.md#trace-the-highlighted-tip)都标注了该编号。图右仅展示修剪后 COI 比对中的 15 列，建树使用全部四个基因。本文插图均省略枝长。

## 两次建树，哪里变了？

用 ARKHE 0.7.1 对同一批 20 条公开记录做两次分析，固定比对软件、建树参数和随机种子，只改变 ClipKIT 版本。两份拼接矩阵之间相差一列 28S 位点。

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/assets/contrast-zh-dark.svg">
  <img src="docs/assets/contrast-zh-light.svg" width="960" alt="ClipKIT 2.7.0 保留 3,516 个位点，2.17.0 保留 3,517 个位点。两棵树有一条内部边不同。Echinoplana celerrima 的第 306 位为 K。">
</picture>

*中间一列是修剪之前五个样本在同一位置的碱基。* K 表示 G 或 T。ClipKIT 2.7.0 删除了这一列，2.17.0 则保留了它。分支上的数字为 IQ-TREE 的超快速自举支持度百分数。

橙色标出了两次分析中不同的分支，二者的支持度都偏低。两次分析都不足以确认 *Echinoplana* 的系统位置。 每次使用对应的矩阵单独调用 IQ-TREE，都复现了 ARKHE 流程得到的树和似然值。

[查看两棵原始树、位点记录与复核方法](docs/readme-example/README.md)

## 运行示例

ARKHE 支持 macOS 和 Linux，要求 Python 3.9 或更高版本。下面用 Python 3.12 运行示例。离线校验会逐字节比对原始清单中的软件版本，因此本例指定 Biopython 1.85。下载并解压[源代码](https://github.com/Ethereaty/arkhe/releases/tag/v0.7.1)，进入项目根目录执行以下命令。

```bash
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install . "biopython==1.85"
arkhe --version
```

**离线核对原始记录。** 程序从随附的 ENA 记录重建分析输入，再与保存的文件逐一比较。输出目录必须是尚未使用的新路径。

```bash
python examples/public_4gene/frozen_inputs/verify_offline.py --output ../arkhe-records
```

**运行四基因建树。** 另行安装 MAFFT、ClipKIT 和 IQ-TREE，确认终端可以直接调用它们。本例无需安装 MrBayes。

```bash
python examples/public_4gene/run_validation.py --output-root ../arkhe-demo
```

打开 `../arkhe-demo/latest_run.json` 找到本次输出目录，先看其中的 `validation_summary.json` 和 `iqtree_comparison.json`。[示例说明](examples/public_4gene/README.md)介绍了如何指定外部程序路径。

图中的两次分析都通过了独立调用对照，最终状态均为 `COMPLETED_WITH_WARNINGS`。18S 中有序列长度偏离同组其他样本，28S 中有两条记录含模糊碱基。程序保留了这些警告。

## 分析自己的数据

输入 `arkhe analysis new` 开始交互式配置。批处理参数见 `arkhe analysis new --help`。在同一个项目里，多基因建树和 COI 条形码分析可以各用一套样本。每次分析都会单独保存纳入和排除的序列清单。

| 研究问题 | 需要核对的内容 |
| --- | --- |
| 树上的样本来自哪里？ | 用稳定的样本编号对应不同基因，明确选择外群，并检查基因覆盖情况。 |
| 这棵树是怎样得到的？ | 核对 MAFFT 比对、ClipKIT 修剪和 IQ-TREE 模型。贝叶斯分析还需要查看 MrBayes 的采样轨迹与收敛指标。 |
| COI 序列差异有多大？ | 翻译前核对遗传密码表，再检查 p 距离或 K2P 距离。ASAP 和 bPTP 属于实验性功能，结果仅作为物种界定假说。 |

默认参数用于测试。按研究设计选好参数并创建分析后，用实际的分析编号和项目路径替换占位符，执行 `arkhe analysis resume ANALYSIS_ID --project-root PROJECT`。[果蝇](examples/arthropoda/README.md)和[灵长类](examples/vertebrata/README.md)示例展示了不同线粒体遗传密码表的选择。

[完整参考](docs/reference.md) · [Linux 与 WSL2](docs/linux_wsl.md) · [验证范围](docs/validation_scope.md) · [持续集成](https://github.com/Ethereaty/arkhe/actions/workflows/ci.yml)

## 引用与参与

请引用所用的 [ARKHE 版本](CITATION.cff)和实际参与分析的外部软件。发现问题时，欢迎在 [Issues](https://github.com/Ethereaty/arkhe/issues) 中提供程序版本和允许公开的最小复现示例。

[参与开发](CONTRIBUTING.md) · [更新日志](CHANGELOG.md) · [MIT 许可证](LICENSE)
