"""Public ARKHE identity kept separate from the legacy internal package name."""

from __future__ import annotations

import platform


APPLICATION_NAME = "ARKHE"
APPLICATION_TAGLINE = (
    "Project-oriented reproducible integrative taxonomy analysis."
)
APPLICATION_NAME_ZH = "ARKHE 整合分类学分析框架"
ARKHE_VERSION = "0.7.0.dev1"
PROJECT_FORMAT_VERSION = 2
LEGACY_PROJECT_FORMAT_VERSION = 1


def version_text() -> str:
    return "\n".join(
        (
            f"{APPLICATION_NAME} {ARKHE_VERSION}",
            f"Project format: {PROJECT_FORMAT_VERSION} (legacy {LEGACY_PROJECT_FORMAT_VERSION} supported)",
            f"Python: {platform.python_version()}",
            f"Platform: {platform.platform()}",
        )
    )


def legacy_entry_notice() -> str:
    return (
        "TreeWeaver has been renamed to ARKHE.\n"
        "This entry point is kept for compatibility."
    )
