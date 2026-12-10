"""Official IQ-TREE 3 automatic-thread resource settings and log parsing."""

from __future__ import annotations

import os
import re
from dataclasses import asdict, dataclass
from typing import Mapping


class ResourceSettingError(ValueError):
    pass


@dataclass(frozen=True)
class IqtreeResourceSetting:
    preset_id: str
    label: str
    max_threads: int | None
    system_logical_cores: int | None
    warning: str = ""

    @property
    def arguments(self) -> tuple[str, ...]:
        values = ["-T", "AUTO"]
        if self.max_threads is not None:
            values.extend(("-ntmax", str(self.max_threads)))
        return tuple(values)

    def to_dict(self) -> dict[str, object]:
        value = asdict(self)
        value["arguments"] = list(self.arguments)
        value["selection_mode"] = "IQ-TREE automatic thread benchmark"
        value["actual_threads"] = None
        value["actual_threads_source"] = (
            "pending explicit IQ-TREE report; immutable workflow configuration is not guessed or rewritten"
        )
        return value


RESOURCE_LABELS: Mapping[str, tuple[str, int | None]] = {
    "AUTO": ("Automatic", None),
    "MAX_8": ("Up to 8 cores", 8),
    "MAX_12": ("Up to 12 cores (recommended)", 12),
    "MAX_16": ("Up to 16 cores", 16),
}


def system_logical_cores() -> int | None:
    value = os.cpu_count()
    return int(value) if value is not None and value > 0 else None


def make_iqtree_resource_setting(
    preset_id: str,
    *,
    logical_cores: int | None = None,
) -> IqtreeResourceSetting:
    selected_cores = system_logical_cores() if logical_cores is None else logical_cores
    if preset_id.startswith("CUSTOM_"):
        try:
            maximum = int(preset_id.removeprefix("CUSTOM_"))
        except ValueError as error:
            raise ResourceSettingError("Custom IQ-TREE maximum must be a positive integer") from error
        if maximum < 1:
            raise ResourceSettingError("Custom IQ-TREE maximum must be positive")
        label = f"Custom: up to {maximum} cores"
    elif preset_id in RESOURCE_LABELS:
        label, maximum = RESOURCE_LABELS[preset_id]
    elif preset_id == "LOCAL_4":
        label, maximum = "Legacy: up to 4 cores", 4
    elif preset_id == "SERVER_16":
        label, maximum = "Legacy: up to 16 cores", 16
    else:
        raise ResourceSettingError(f"Unknown IQ-TREE resource preset: {preset_id}")
    warning = ""
    if maximum is not None and selected_cores is not None and maximum > selected_cores:
        warning = (
            f"Requested maximum {maximum} exceeds the system-reported {selected_cores} logical cores; "
            "ARKHE recorded a warning but did not reject the setting"
        )
    return IqtreeResourceSetting(preset_id, label, maximum, selected_cores, warning)


def parse_iqtree_actual_threads(text: str) -> int | None:
    """Return only an explicit final/selected IQ-TREE thread count."""
    patterns = (
        r"\bBEST\s+NUMBER\s+OF\s+THREADS\s*:\s*(\d+)",
        r"\bOptimal\s+number\s+of\s+threads\s*:\s*(\d+)",
        r"\bUsing\s+(\d+)\s+threads?\s+for\s+the\s+analysis\b",
    )
    for pattern in patterns:
        matches = re.findall(pattern, text, flags=re.IGNORECASE)
        if matches:
            value = int(matches[-1])
            return value if value > 0 else None
    return None
