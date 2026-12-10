"""Dependency graph for ARKHE's default four-gene workflow.

The graph is deliberately independent from the legacy interactive runner.  It
describes scientific prerequisites; presentation and execution belong to the
CLI adapter and runner respectively.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Mapping


INPUT_VALIDATION = "input_validation"
FASTA_QC = "fasta_qc"
TAXON_OVERLAP = "taxon_overlap"
MAFFT = "mafft"
CLIPKIT = "clipkit"
CONCATENATION = "concatenation"
IQTREE = "iqtree"
MRBAYES = "mrbayes"
ML_ROOTING = "ml_rooting"
BI_ROOTING = "bi_rooting"
ROOTING_COMPARISON = "rooting_comparison"
FINAL_REPORT = "final_report"


DEFAULT_STEP_ORDER = (
    INPUT_VALIDATION,
    FASTA_QC,
    TAXON_OVERLAP,
    MAFFT,
    CLIPKIT,
    CONCATENATION,
    IQTREE,
    MRBAYES,
    ML_ROOTING,
    BI_ROOTING,
    ROOTING_COMPARISON,
    FINAL_REPORT,
)


STEP_LABELS = {
    INPUT_VALIDATION: "Input validation",
    FASTA_QC: "FASTA QC",
    TAXON_OVERLAP: "Taxon overlap",
    MAFFT: "MAFFT",
    CLIPKIT: "ClipKIT",
    CONCATENATION: "Concatenation",
    IQTREE: "IQ-TREE",
    MRBAYES: "MrBayes",
    ML_ROOTING: "ML rooting",
    BI_ROOTING: "BI rooting",
    ROOTING_COMPARISON: "Rooting and ML/BI comparison",
    FINAL_REPORT: "Final report",
}


DEFAULT_DEPENDENCIES: Mapping[str, tuple[str, ...]] = {
    INPUT_VALIDATION: (),
    FASTA_QC: (INPUT_VALIDATION,),
    TAXON_OVERLAP: (FASTA_QC,),
    MAFFT: (TAXON_OVERLAP,),
    CLIPKIT: (MAFFT,),
    CONCATENATION: (CLIPKIT,),
    IQTREE: (CONCATENATION,),
    MRBAYES: (CONCATENATION,),
    ML_ROOTING: (IQTREE,),
    BI_ROOTING: (MRBAYES,),
    ROOTING_COMPARISON: (IQTREE, MRBAYES),
    # A report can be partial, so availability is handled by WorkflowPlanner.
    FINAL_REPORT: (),
}


@dataclass(frozen=True)
class DependencyGraph:
    """Small immutable directed acyclic graph with deterministic traversal."""

    dependencies: Mapping[str, tuple[str, ...]]
    order: tuple[str, ...]

    @classmethod
    def default(cls) -> "DependencyGraph":
        return cls(dict(DEFAULT_DEPENDENCIES), DEFAULT_STEP_ORDER)

    def __post_init__(self) -> None:
        nodes = set(self.order)
        if len(nodes) != len(self.order):
            raise ValueError("Dependency graph order contains duplicate steps")
        if set(self.dependencies) != nodes:
            raise ValueError("Dependency graph nodes and order do not match")
        for step, parents in self.dependencies.items():
            unknown = set(parents) - nodes
            if unknown:
                raise ValueError(f"Unknown dependencies for {step}: {sorted(unknown)}")
        self._assert_acyclic()

    def _assert_acyclic(self) -> None:
        visiting: set[str] = set()
        visited: set[str] = set()

        def visit(step: str) -> None:
            if step in visiting:
                raise ValueError(f"Dependency graph contains a cycle at {step}")
            if step in visited:
                return
            visiting.add(step)
            for parent in self.dependencies[step]:
                visit(parent)
            visiting.remove(step)
            visited.add(step)

        for step in self.order:
            visit(step)

    def parents(self, step: str) -> tuple[str, ...]:
        return tuple(self.dependencies[step])

    def children(self, step: str) -> tuple[str, ...]:
        return tuple(
            candidate
            for candidate in self.order
            if step in self.dependencies[candidate]
        )

    def ancestors(self, step: str) -> tuple[str, ...]:
        found: set[str] = set()

        def visit(current: str) -> None:
            for parent in self.parents(current):
                if parent not in found:
                    found.add(parent)
                    visit(parent)

        visit(step)
        return tuple(candidate for candidate in self.order if candidate in found)

    def descendants(self, steps: str | Iterable[str]) -> tuple[str, ...]:
        seeds = {steps} if isinstance(steps, str) else set(steps)
        found: set[str] = set()
        pending = list(seeds)
        while pending:
            current = pending.pop(0)
            for child in self.children(current):
                if child not in found and child not in seeds:
                    found.add(child)
                    pending.append(child)
        return tuple(candidate for candidate in self.order if candidate in found)

    def topological(self, steps: Iterable[str] | None = None) -> tuple[str, ...]:
        if steps is None:
            return self.order
        selected = set(steps)
        unknown = selected - set(self.order)
        if unknown:
            raise KeyError(f"Unknown workflow steps: {sorted(unknown)}")
        return tuple(step for step in self.order if step in selected)
