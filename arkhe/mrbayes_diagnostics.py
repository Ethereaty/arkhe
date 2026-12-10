"""Parse and assess convergence diagnostics from native MrBayes outputs."""

from __future__ import annotations

import csv
import re
from pathlib import Path
from statistics import mean
from typing import Iterable


FLOAT_RE = r"([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][-+]?\d+)?)"


def _last_float(pattern: str, texts: Iterable[str]) -> float | None:
    matches: list[float] = []
    for text in texts:
        matches.extend(
            float(match)
            for match in re.findall(pattern, text, flags=re.IGNORECASE)
        )
    return matches[-1] if matches else None


def parse_mrbayes_diagnostics(paths: Iterable[str | Path]) -> dict[str, object]:
    """Return actual ASDSF, PSRF, and ESS values plus a screening state."""
    resolved = [
        Path(path).expanduser().resolve()
        for path in paths
        if Path(path).expanduser().is_file()
    ]
    texts = [
        path.read_text(encoding="utf-8", errors="replace")
        for path in resolved
    ]
    asdsf = _last_float(
        rf"average\s+standard\s+deviation\s+of\s+split\s+frequencies"
        rf"\s*[:=]\s*{FLOAT_RE}",
        texts,
    )
    average_psrf = _last_float(
        rf"average\s+PSRF\b[^=\n]*=\s*{FLOAT_RE}",
        texts,
    )
    maximum_psrf = _last_float(
        rf"maximum\s+PSRF\b[^=\n]*=\s*{FLOAT_RE}",
        texts,
    )

    minimum_ess_values: list[float] = []
    average_ess_values: list[float] = []
    psrf_values: list[float] = []
    for path in resolved:
        if path.suffix.casefold() not in {".pstat", ".vstat"}:
            continue
        with path.open(encoding="utf-8-sig", errors="replace", newline="") as handle:
            rows = [
                line
                for line in handle
                if line.strip() and not line.lstrip().startswith("[ID:")
            ]
        if not rows:
            continue
        for row in csv.DictReader(rows, delimiter="\t"):
            for key, target in (
                ("minESS", minimum_ess_values),
                ("avgESS", average_ess_values),
                ("PSRF", psrf_values),
            ):
                value = str(row.get(key) or "").strip()
                try:
                    target.append(float(value))
                except ValueError:
                    continue

    minimum_ess = min(minimum_ess_values) if minimum_ess_values else None
    average_ess = mean(average_ess_values) if average_ess_values else None
    if psrf_values:
        maximum_psrf = max(
            [*psrf_values]
            + ([maximum_psrf] if maximum_psrf is not None else [])
        )

    reasons: list[str] = []
    missing: list[str] = []
    if asdsf is None:
        missing.append("ASDSF")
    elif asdsf >= 0.01:
        reasons.append(f"ASDSF {asdsf:g} is not below 0.01.")
    screening_psrf = maximum_psrf if maximum_psrf is not None else average_psrf
    if screening_psrf is None:
        missing.append("PSRF")
    elif not 0.98 <= screening_psrf <= 1.02:
        reasons.append(
            f"Maximum/available PSRF {screening_psrf:g} is outside 0.98-1.02."
        )
    if minimum_ess is None:
        missing.append("ESS")
    elif minimum_ess < 200:
        reasons.append(f"Minimum ESS {minimum_ess:g} is below 200.")
    if reasons:
        state = "not_converged"
        if missing:
            reasons.append("Missing convergence metric(s): " + ", ".join(missing) + ".")
    elif missing:
        state = "indeterminate"
        reasons.append("Missing convergence metric(s): " + ", ".join(missing) + ".")
    else:
        state = "converged"

    return {
        "state": state,
        "metrics": {
            "ASDSF": asdsf,
            "average_PSRF": average_psrf,
            "maximum_PSRF": maximum_psrf,
            "minimum_ESS": minimum_ess,
            "average_ESS": average_ess,
        },
        "reasons": reasons,
        "source_files": [str(path) for path in resolved],
    }
