"""Audited scientific and resource presets for phase 5 workflows."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any, Mapping


class PresetError(ValueError):
    pass


@dataclass(frozen=True)
class MafftPreset:
    preset_id: str
    label: str
    arguments: tuple[str, ...]
    suitable_for: str
    source_category: str
    ordinary: bool


@dataclass(frozen=True)
class ClipkitPreset:
    gene_kind: str
    arguments: tuple[str, ...]
    records_site_log: bool


@dataclass(frozen=True)
class IqtreeRunPreset:
    preset_id: str
    label: str
    model: str
    sh_alrt: int | None
    ufboot: int
    bnni: bool
    result_label: str
    publication_use: str
    still_check: str

    def arguments(self) -> tuple[str, ...]:
        values = ["-m", self.model]
        if self.sh_alrt is not None:
            values.extend(("--alrt", str(self.sh_alrt)))
        values.extend(("-B", str(self.ufboot)))
        if self.bnni:
            values.append("-bnni")
        return tuple(values)


@dataclass(frozen=True)
class MrBayesPreset:
    preset_id: str
    label: str
    ngen: int
    nruns: int
    nchains: int
    samplefreq: int
    diagnfreq: int
    burninfrac: float
    result_label: str
    publication_use: str
    still_check: str

    def parameters(self) -> dict[str, int | float]:
        return {
            "ngen": self.ngen,
            "nruns": self.nruns,
            "nchains": self.nchains,
            "samplefreq": self.samplefreq,
            "diagnfreq": self.diagnfreq,
            "burninfrac": self.burninfrac,
        }


@dataclass(frozen=True)
class ResourcePreset:
    preset_id: str
    label: str
    threads: int


MAFFT_PRESETS: Mapping[str, MafftPreset] = {
    "AUTO": MafftPreset(
        "AUTO", "Automatic recommendation", ("--auto",), "Routine COI, 16S, 18S and 28S", "MAFFT official", True
    ),
    "G_INS_I": MafftPreset(
        "G_INS_I", "G-INS-i", ("--globalpair", "--maxiterate", "1000"),
        "Similar lengths with global homology, typically up to about 200 sequences", "MAFFT official", False,
    ),
    "L_INS_I": MafftPreset(
        "L_INS_I", "L-INS-i", ("--localpair", "--maxiterate", "1000"),
        "Local homology with differing endpoints, typically up to about 200 sequences", "MAFFT official", False,
    ),
    "E_INS_I": MafftPreset(
        "E_INS_I", "E-INS-i", ("--genafpair", "--maxiterate", "1000", "--ep", "0"),
        "Large indels or multiple conserved regions, typically up to about 200 sequences", "MAFFT official", False,
    ),
}

CLIPKIT_PRESETS: Mapping[str, ClipkitPreset] = {
    "protein_coding": ClipkitPreset(
        "protein_coding", ("-m", "kpic-gappy", "--codon", "--log"), True
    ),
    "rDNA": ClipkitPreset("rDNA", ("-m", "kpic-gappy", "--log"), True),
}

IQTREE_PRESETS: Mapping[str, IqtreeRunPreset] = {
    "TEST": IqtreeRunPreset(
        "TEST", "Workflow test", "MFP+MERGE", None, 1000, False, "TEST",
        "Not for publication", "Check commands, inputs, model outputs and logs",
    ),
    "EXPLORATORY": IqtreeRunPreset(
        "EXPLORATORY", "Exploratory analysis", "MFP+MERGE", 1000, 1000, True, "EXPLORATORY",
        "Not automatically a formal result", "Check topology, outgroups, model fit and data quality",
    ),
    "FORMAL": IqtreeRunPreset(
        "FORMAL", "Formal analysis", "MFP+MERGE", 1000, 5000, True, "FORMAL_CANDIDATE",
        "Formal candidate; researcher review required", "Check support, models, partitions, warnings and input QC",
    ),
}

MRBAYES_PRESETS: Mapping[str, MrBayesPreset] = {
    "TEST": MrBayesPreset(
        "TEST", "Workflow test", 100_000, 2, 4, 100, 1_000, 0.25, "TEST",
        "Not for publication", "Completion does not imply convergence; check ASDSF, PSRF and ESS",
    ),
    "EXPLORATORY": MrBayesPreset(
        "EXPLORATORY", "Exploratory analysis", 2_000_000, 2, 4, 500, 10_000, 0.25,
        "EXPLORATORY", "Not automatically a formal result", "Check ASDSF, PSRF, ESS and traces",
    ),
    "FORMAL": MrBayesPreset(
        "FORMAL", "Standard initial formal run", 10_000_000, 2, 4, 1_000, 10_000, 0.25,
        "FORMAL_CANDIDATE", "Formal candidate", "FORMAL_COMPLETE requires passing all convergence diagnostics",
    ),
    "EXTENDED": MrBayesPreset(
        "EXTENDED", "Extended initial formal run", 20_000_000, 2, 4, 1_000, 10_000, 0.25,
        "FORMAL_CANDIDATE", "Formal candidate", "More generations do not imply convergence",
    ),
}

RESOURCE_PRESETS: Mapping[str, ResourcePreset] = {
    "LOCAL_4": ResourcePreset("LOCAL_4", "Local computer", 4),
    "SERVER_16": ResourcePreset("SERVER_16", "Server", 16),
}


def validate_iqtree_custom(
    *,
    model: str = "MFP+MERGE",
    sh_alrt: int | None = None,
    ufboot: int = 1000,
    bnni: bool = False,
) -> IqtreeRunPreset:
    if ufboot < 1000:
        raise PresetError("IQ-TREE ultrafast bootstrap requires at least 1000 replicates")
    if sh_alrt is not None and sh_alrt < 1000:
        raise PresetError("SH-aLRT requires at least 1000 replicates")
    if not model.strip():
        raise PresetError("IQ-TREE model cannot be empty")
    return IqtreeRunPreset(
        "CUSTOM", "Advanced custom settings", model.strip(), sh_alrt, ufboot, bnni, "CUSTOM",
        "Researcher judgment required", "Check all custom settings and their scientific implications",
    )


def validate_mrbayes_custom(
    *,
    ngen: int,
    nruns: int = 2,
    nchains: int = 4,
    samplefreq: int = 1000,
    diagnfreq: int = 10000,
    burninfrac: float = 0.25,
) -> MrBayesPreset:
    if ngen <= 0 or samplefreq <= 0 or diagnfreq <= 0:
        raise PresetError("MrBayes generation and frequency values must be positive")
    if nruns < 2:
        raise PresetError("ARKHE convergence policy requires at least two independent runs")
    if nchains < 1:
        raise PresetError("MrBayes nchains must be at least 1")
    if not 0 <= burninfrac < 1:
        raise PresetError("MrBayes burninfrac must be in [0, 1)")
    return MrBayesPreset(
        "CUSTOM", "Advanced custom settings", ngen, nruns, nchains, samplefreq, diagnfreq,
        burninfrac, "CUSTOM", "Researcher judgment required", "Check convergence and all custom parameters",
    )


def preset_to_dict(value: object) -> dict[str, Any]:
    return asdict(value)
