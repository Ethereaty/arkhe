"""Lightweight language selection for ARKHE's terminal presentation layer."""

from __future__ import annotations

import os
import re
import sys
from typing import Callable, Mapping

from .configuration import ConfigurationError, load_config, save_config


ENGLISH = "en"
SIMPLIFIED_CHINESE = "zh-CN"
SUPPORTED_LANGUAGES = (ENGLISH, SIMPLIFIED_CHINESE)


def normalize_language(value: str) -> str:
    normalized = str(value).strip().replace("_", "-").casefold()
    aliases = {
        "en": ENGLISH,
        "en-us": ENGLISH,
        "en-gb": ENGLISH,
        "english": ENGLISH,
        "zh": SIMPLIFIED_CHINESE,
        "zh-cn": SIMPLIFIED_CHINESE,
        "zh-hans": SIMPLIFIED_CHINESE,
        "chinese": SIMPLIFIED_CHINESE,
        "简体中文": SIMPLIFIED_CHINESE,
    }
    try:
        return aliases[normalized]
    except KeyError as error:
        raise ConfigurationError(
            f"Unsupported language {value!r}; choose en or zh-CN"
        ) from error


def configured_language(config: Mapping[str, object] | None = None) -> str:
    value = str((config or load_config()).get("language", "")).strip()
    return normalize_language(value) if value else ""


def current_language() -> str:
    explicit = os.environ.get("ARKHE_LANGUAGE", "").strip()
    if explicit:
        return normalize_language(explicit)
    try:
        saved = configured_language()
    except ConfigurationError:
        raise
    return saved or ENGLISH


def set_process_language(language: str) -> str:
    selected = normalize_language(language)
    os.environ["ARKHE_LANGUAGE"] = selected
    return selected


def save_language(language: str) -> str:
    selected = normalize_language(language)
    config = load_config()
    config["language"] = selected
    save_config(config)
    return selected


def ensure_interactive_language(
    input_fn: Callable[[str], str] = input,
    output_fn: Callable[[str], None] = print,
) -> str:
    """Choose and persist a language only on a real first interactive launch."""
    explicit = os.environ.get("ARKHE_LANGUAGE", "").strip()
    if explicit:
        return set_process_language(explicit)
    saved = configured_language()
    if saved:
        return set_process_language(saved)
    # Piped/server invocations must never block on a first-run question.
    if not sys.stdin.isatty():
        return set_process_language(ENGLISH)
    output_fn("\nChoose interface language / 选择界面语言")
    output_fn("1. English")
    output_fn("2. 简体中文")
    while True:
        try:
            answer = input_fn("Select [1]: ").strip()
        except (EOFError, KeyboardInterrupt):
            return set_process_language(ENGLISH)
        if answer in {"", "1", "en", "English", "english"}:
            return set_process_language(save_language(ENGLISH))
        if answer in {"2", "zh", "zh-CN", "简体中文"}:
            return set_process_language(save_language(SIMPLIFIED_CHINESE))
        output_fn("Please enter 1 or 2 / 请输入 1 或 2。")


TEXT = {
    ENGLISH: {
        "code_guide": "Specify --genetic-code (NCBI table): 2 vertebrates; 5 many invertebrates; 4 some cnidarians/sponges; 9 echinoderms/some flatworms; 13 ascidians; 14 some flatworms; 21 trematodes. Check the organism's annotation.",
        "exited": "Exited ARKHE.",
        "accession_audit": "Detailed accession review table:",
        "accession_fasta": "Confirmed accession FASTA:",
        "accession_none": "No target features were confirmed; no FASTA was created.",
        "assign_roles": "Next: assign unclassified sample roles in project settings.",
        "frozen_task_loaded": "Loaded workflow.resolved.json. Execution uses the frozen settings without asking again.",
        "no_unfinished": "This project has no unfinished analyses.",
        "not_resumable": "Analysis {run_id} is {state}; it is not an unfinished task.",
        "invalid_choice": "Invalid option; please choose again.",
        "run_mode": "Choose a run mode:",
        "semi_auto": "Guided mode",
        "full_auto": "Automatic workflow",
        "exit": "Exit",
        "exit_hint": "Tip: enter q, quit, or exit at any prompt to leave safely.",
        "choose": "Select: ",
        "choose_project": "Choose a project:",
        "new_project": "Create a new ARKHE project",
        "open_project": "Open an existing ARKHE project",
        "create_project_short": "Create new project",
        "new_analysis": "New analysis",
        "no_outgroup": "No outgroup specified. ML trees are not rooted by Arkhe; MrBayes preparation requires an outgroup. Use --outgroup TAXON when creating a rooted analysis.",
        "open_existing_short": "Open existing project",
        "recent_projects": "Recent projects",
        "back": "Back",
        "current_directory": "Current directory:",
        "project_detected": "ARKHE project detected.",
        "project_not_detected": "No ARKHE project detected.",
        "open_current": "Open current project",
        "add_sequences": "Add or import sequences",
        "continue_current": "Continue the latest analysis in this project",
        "environment_check": "Check environment",
        "open_other": "Open another project",
        "continue_recent": "Continue the most recent analysis",
        "failed_run": "The current run failed at:",
        "step": "Step",
        "reason": "Reason",
        "preserved": "Completed prerequisite steps will not rerun.",
        "retry": "Retry this failed step",
        "return_home": "Return to project home",
    },
    SIMPLIFIED_CHINESE: {
        "Automatic recommendation": "自动推荐",
        "Routine COI, 16S, 18S and 28S": "常规 COI、16S、18S、28S",
        "Similar lengths with global homology, typically up to about 200 sequences": "长度接近且整体可比对，通常不超过约 200 条",
        "Local homology with differing endpoints, typically up to about 200 sequences": "局部相似且起止不完全一致，通常不超过约 200 条",
        "Large indels or multiple conserved regions, typically up to about 200 sequences": "存在较大插缺或多个保守区，通常不超过约 200 条",
        "Workflow test": "流程测试",
        "Not for publication": "不用于论文结果",
        "Check commands, inputs, model outputs and logs": "检查命令、输入、模型输出和日志",
        "Exploratory analysis": "探路分析",
        "Not automatically a formal result": "不能自动视为正式结果",
        "Check topology, outgroups, model fit and data quality": "检查拓扑、外群、模型适配和数据质量",
        "Formal analysis": "正式分析",
        "Formal candidate; researcher review required": "正式候选，仍需研究者核对",
        "Check support, models, partitions, warnings and input QC": "检查支持率、模型、分区、警告和输入 QC",
        "Completion does not imply convergence; check ASDSF, PSRF and ESS": "程序结束不代表收敛；检查 ASDSF、PSRF、ESS",
        "Check ASDSF, PSRF, ESS and traces": "检查 ASDSF、PSRF、ESS 和轨迹",
        "Standard initial formal run": "标准正式初始运行",
        "Formal candidate": "正式候选",
        "FORMAL_COMPLETE requires passing all convergence diagnostics": "只有收敛解析全部通过才可 FORMAL_COMPLETE",
        "Extended initial formal run": "延长正式初始运行",
        "More generations do not imply convergence": "代数增加仍不等于收敛",
        "Local computer": "本地电脑",
        "Server": "服务器",
        "Advanced custom settings": "高级自定义",
        "Researcher judgment required": "由研究者判断",
        "Check all custom settings and their scientific implications": "核对全部自定义设置及其科学影响",
        "Check convergence and all custom parameters": "检查收敛和全部自定义参数",
        "Automatic": "自动选择",
        "Up to 8 cores": "最多 8 核",
        "Up to 12 cores (recommended)": "最多 12 核（推荐）",
        "Up to 16 cores": "最多 16 核",
        "Legacy: up to 4 cores": "旧项目兼容：最多 4 核",
        "Legacy: up to 16 cores": "旧项目兼容：最多 16 核",
        "Custom: up to {maximum} cores": "自定义：最多 {maximum} 核",
        "code_guide": "请指定 --genetic-code（NCBI 翻译表）：2 脊椎动物；5 多数无脊椎动物；4 部分刺胞动物/海绵；9 棘皮动物/部分扁形动物；13 海鞘；14 部分扁形动物；21 吸虫。请核对具体物种注释。",
        "exited": "已退出 ARKHE。",
        "accession_audit": "详细审核表:",
        "accession_fasta": "正式 accession FASTA:",
        "accession_none": "没有可确认的目标片段；未生成正式 FASTA。",
        "assign_roles": "下一步: 请在“修改项目设置”中完成样本角色设置。",
        "frozen_task_loaded": "已加载确认后的 workflow.resolved.json；执行器将按此任务单运行，不会再次询问已确定参数。",
        "no_unfinished": "当前项目没有未完成的分析。",
        "not_resumable": "分析 {run_id} 的状态是 {state}；它不是可继续的未完成任务。",
        "invalid_choice": "选项无效，请重新选择。",
        "run_mode": "请选择运行方式:",
        "semi_auto": "半自动模式",
        "full_auto": "全自动模式",
        "exit": "退出",
        "exit_hint": "提示：在任意输入处键入 q、quit 或 exit 可直接退出。",
        "choose": "请选择: ",
        "choose_project": "请选择项目:",
        "new_project": "新建 ARKHE 项目",
        "open_project": "打开已有 ARKHE 项目（兼容旧格式）",
        "create_project_short": "创建新项目",
        "new_analysis": "新建分析",
        "no_outgroup": "未指定外群：Arkhe 不对 ML 推断树定根；MrBayes 准备步骤要求外群。如需定根，请在创建时使用 --outgroup TAXON。",
        "open_existing_short": "打开已有项目",
        "recent_projects": "最近使用的项目",
        "back": "返回",
        "current_directory": "当前目录:",
        "project_detected": "已检测到 ARKHE 项目。",
        "project_not_detected": "未检测到 ARKHE 项目。",
        "open_current": "打开当前项目",
        "add_sequences": "添加或导入序列",
        "continue_current": "继续当前项目的最近分析",
        "environment_check": "环境检查",
        "open_other": "打开其他项目",
        "continue_recent": "继续最近一次分析",
        "failed_run": "当前 run 在以下步骤失败:",
        "step": "步骤",
        "reason": "原因",
        "preserved": "已完成的前置步骤不会重跑。",
        "retry": "从这个失败步骤重试",
        "return_home": "返回当前项目主页",
    },
}


def translate(key: str, language: str | None = None) -> str:
    selected = normalize_language(language or current_language())
    return TEXT[selected].get(key, TEXT[ENGLISH].get(key, key))


def display_settings(settings):
    if not isinstance(settings, dict):
        return settings
    fields = {"label", "suitable_for", "publication_use", "still_check"}
    historical = {value: key for key, value in TEXT[SIMPLIFIED_CHINESE].items()}
    def label(value):
        custom = re.fullmatch(r"(?:Custom: up to (\d+) cores|自定义：最多 (\d+) 核)", value)
        if custom:
            return translate("Custom: up to {maximum} cores").format(maximum=custom[1] or custom[2])
        return translate(historical.get(value, value))
    return {
        key: label(value) if key in fields and isinstance(value, str)
        else display_settings(value) for key, value in settings.items()
    }
