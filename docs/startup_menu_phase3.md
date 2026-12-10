# Project launcher and menu hierarchy (Phase 3)

Phase 3 replaces the no-argument flat analysis menu with a project launcher.
It changes navigation only. Existing scientific functions, analysis defaults,
output formats, and command construction are unchanged.

## Starting TreeWeaver

Run without arguments to open the launcher:

```bash
python3 /path/to/arkhe_cli.py
```

The first screen is:

```text
TreeWeaver

1. 新建项目
2. 打开已有项目
3. 继续上次运行
4. 查看项目状态
5. 项目管理
6. 高级工具
0. 退出
```

The launcher resolves manually entered relative paths from the directory where
TreeWeaver was started. Recent projects remain in the machine-local registry.
No FASTA, taxon metadata, or analysis result is uploaded.

## Run creation rules

Opening, viewing, or managing a project does not create a run. A new run is
created only after selecting `新建一个 run` or using an explicit command-line
launch that requests a new run. `继续上次运行` and `切换历史 run` reopen the
selected directory and preserve its immutable `run_config.json` snapshot.

New project creation writes only the stable project files and directories:

```text
project.json
taxa.tsv
input/
runs/
reports/
```

## Project summary

After opening a project, TreeWeaver shows the project name, configured genes,
taxon-role counts from `taxa.tsv`, the selected run, and recorded workflow
states from that run's `status.json`.

The display symbols mean:

- `✓`: the existing run status records success;
- `→`: some part of a grouped display row has recorded activity;
- `!`: the existing run status records a warning or failure;
- `○`: no completed state is recorded.

Phase 3 originally displayed only the legacy run status. Phase 4 now supersedes
that limitation: after a plan has been generated, this same read-only dashboard
uses `workflow_status.json` and `artifact_registry.json` to show recommended,
blocked, stale, and artifact-count information. Merely opening the dashboard
still performs no discovery and writes nothing.

## Project menu

```text
1. 运行或继续推荐建树流程
2. 单独运行某一步
3. 查看状态与结果
4. 修改项目设置
5. 新建一个 run
6. 切换历史 run
7. 高级可选分析
0. 返回
```

The recommended-flow entry is active for a selected run in Phase 4. It performs
artifact discovery, shows one overall plan confirmation, and continues through
provenance-backed compatible steps. Single-step execution still exposes the
existing required workflow actions, including FASTA QC,
taxon overlap, MAFFT, ClipKIT, concatenation, IQ-TREE, MrBayes, tree processing,
and final method output.

`高级可选分析` contains the existing DAMBE result recorder and COI123 / COI12 /
COI3 generator. They remain available but are no longer presented as required
main-workflow steps.

## Project management

The project settings menu can:

- rename the project;
- repoint the four configured gene files to another input directory while
  retaining filenames, order, and marker types;
- set or clear a single-taxon or multi-taxon `rooting_reference` using only
  taxa registered as biological outgroups;
- display analysis defaults and the exact `taxa.tsv` path.

These changes update `project.json` only. Historical `run_config.json` files are
never rewritten. Updating `rooting_reference` does not alter the MrBayes
partition model or MCMC configuration.

## Advanced tools

The launcher-level advanced menu contains project taxon auditing, read-only
project/run inspection, and the existing external-tool path editor. It does not
add software installation, sequence download, a GUI, or a new analysis method.

## Command-line compatibility

Existing explicit commands remain available and keep their direct-run behavior:

```bash
python3 arkhe_cli.py --project-root /path/to/project --input-dir /path/to/input
python3 arkhe_cli.py --project-root /path/to/project --resume
python3 arkhe_cli.py --resume
python3 arkhe_cli.py --project-root /path/to/project --project-info
python3 arkhe_cli.py --project-root /path/to/project --audit-taxa
```

The legacy flat menu is retained only as the compatibility interface after an
explicit command starts or resumes a run. The normal no-argument experience is
the new project launcher.
