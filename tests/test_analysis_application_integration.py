from __future__ import annotations

import json
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from unittest import mock

from arkhe import application
from arkhe.artifact_registry import ArtifactRegistry, project_identifier
from arkhe.analysis_service import (
    create_coi_analysis,
    create_multilocus_analysis,
)
from arkhe.project import ProjectGeneConfig, ProjectStore
from arkhe.taxa import read_taxa_tsv
from arkhe.workflow_builder import ML_ROOTING, resolve_workflow


class _Adapter:
    def __init__(self) -> None:
        self.messages: list[str] = []

    def write(self, value: str) -> None:
        self.messages.append(str(value))


class AnalysisApplicationIntegrationTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name) / "project"
        self.store = ProjectStore(self.root)
        self.store.create(
            "COI analysis project",
            genes=(
                ProjectGeneConfig(
                    "COI",
                    "input/COI.fasta",
                    "protein-coding",
                ),
            ),
        )
        source = self.root / "input" / "COI.fasta"
        source.parent.mkdir(parents=True, exist_ok=True)
        source.write_text(
            ">Taxon_a\nGCTAAGTTTGCAGTAATTAACCGACATCTT\n"
            ">Taxon_b\nGCTAAGTTTGCAGTAATTAACCGACATCTA\n",
            encoding="utf-8",
        )
        self.previous_context = application.get_project_context()

    def tearDown(self) -> None:
        application.activate_project_context(self.previous_context)
        self.temporary.cleanup()

    def activate(self, created) -> None:
        context = application.context_from_saved_run(
            self.store.load(),
            created.project_run,
        )
        application.activate_project_context(context)
        application.initialize_active_run_session()

    def test_qc_only_analysis_executes_from_snapshot_and_reports_not_selected(self) -> None:
        created = create_coi_analysis(
            self.store, parameters={"coi": {"genetic_code": 9}},
            analysis_id="coi-qc-only",
            modules={
                "coi_aware_alignment": False,
                "p_distance": False,
                "k2p": False,
                "asap": False,
                "coi_ml_tree": False,
                "bptp": False,
            },
        )
        self.activate(created)
        status = application.execute_resolved_workflow(
            self.store,
            created.project_run,
            created.resolved_workflow,
            _Adapter(),
            non_interactive=True,
        )
        application.finalize_manifest()
        self.assertEqual("COMPLETED", status["overall_state"])
        report = json.loads(
            (
                created.project_run.run_dir
                / "coi_exploration"
                / "barcode_report.json"
            ).read_text()
        )
        self.assertEqual("COMPLETED", report["node_states"]["marker_qc"])
        self.assertEqual(
            "NOT_SELECTED",
            report["node_states"]["k2p_distance"],
        )
        self.assertEqual(
            created.dataset_snapshot.dataset_id,
            report["dataset_id"],
        )

    def test_asap_tool_missing_does_not_discard_completed_distance_results(self) -> None:
        created = create_coi_analysis(
            self.store,
            analysis_id="coi-partial",
            modules={
                "p_distance": True,
                "k2p": True,
                "asap": True,
                "coi_ml_tree": False,
                "bptp": False,
            },
            parameters={"coi": {"genetic_code": 9}, "asap": {"executable": "definitely-missing-asap"}},
        )
        fake_mafft = Path(self.temporary.name) / "fake-mafft"
        fake_mafft.write_text(
            "#!/bin/sh\n"
            "if [ \"$1\" = \"--version\" ]; then echo 'MAFFT fake 1'; exit 0; fi\n"
            "last=''\n"
            "for value in \"$@\"; do last=\"$value\"; done\n"
            "cat \"$last\"\n",
            encoding="utf-8",
        )
        fake_mafft.chmod(0o755)
        self.activate(created)
        with mock.patch.object(
            application,
            "get_configured_tool_command",
            return_value=str(fake_mafft),
        ):
            status = application.execute_resolved_workflow(
                self.store,
                created.project_run,
                created.resolved_workflow,
                _Adapter(),
                non_interactive=True,
            )
        application.finalize_manifest()
        self.assertEqual(
            "COMPLETED",
            status["steps"]["p_distance"]["state"],
        )
        self.assertEqual(
            "COMPLETED",
            status["steps"]["k2p_distance"]["state"],
        )
        self.assertEqual(
            "BLOCKED_TOOL_MISSING",
            status["steps"]["asap"]["state"],
        )
        self.assertEqual(
            "COMPLETED",
            status["steps"]["barcode_report"]["state"],
        )
        report = json.loads(
            (
                created.project_run.run_dir
                / "coi_exploration"
                / "barcode_report.json"
            ).read_text()
        )
        self.assertTrue(report["partial"])
        self.assertEqual(
            "BLOCKED_TOOL_MISSING",
            report["node_states"]["asap"],
        )
        self.assertEqual(
            "COMPLETED",
            report["node_states"]["k2p_distance"],
        )

    def test_bptp_consumes_only_the_current_analysis_coi_tree(self) -> None:
        fake_iqtree = Path(self.temporary.name) / "fake-iqtree.py"
        fake_iqtree.write_text(
            "#!/usr/bin/env python3\n"
            "import pathlib, sys\n"
            "if '--version' in sys.argv:\n"
            "    print('IQ-TREE fake 1')\n"
            "    raise SystemExit(0)\n"
            "source = pathlib.Path(sys.argv[sys.argv.index('-s') + 1])\n"
            "prefix = pathlib.Path(sys.argv[sys.argv.index('--prefix') + 1])\n"
            "tips = [line[1:].strip() for line in source.read_text().splitlines() if line.startswith('>')]\n"
            "pathlib.Path(str(prefix) + '.treefile').write_text('(' + ','.join(t + ':0.1' for t in tips) + '):0.0;\\n')\n"
            "pathlib.Path(str(prefix) + '.iqtree').write_text('fake model report\\n')\n"
            "pathlib.Path(str(prefix) + '.log').write_text('fake completed\\n')\n",
            encoding="utf-8",
        )
        fake_iqtree.chmod(0o755)
        fake_bptp = Path(self.temporary.name) / "fake-bPTP.py"
        fake_bptp.write_text(
            "import pathlib, re, sys\n"
            "if '--version' in sys.argv:\n"
            "    print('bPTP fake 0.51')\n"
            "    raise SystemExit(0)\n"
            "tree = pathlib.Path(sys.argv[sys.argv.index('-t') + 1])\n"
            "prefix = pathlib.Path(sys.argv[sys.argv.index('-o') + 1])\n"
            "tips = list(dict.fromkeys(re.findall(r'(?:legacyseq|arkheseq)_[0-9a-f]+', tree.read_text())))\n"
            "pathlib.Path(str(prefix) + '.PTPhSupportPartition.txt').write_text(\n"
            "    'Species 1 (support = 0.900)\\n' + ','.join(tips) + '\\n'\n"
            ")\n"
            "pathlib.Path(str(prefix) + '.PTPPartitions.txt').write_text('# fake trace\\n')\n",
            encoding="utf-8",
        )
        created = create_coi_analysis(
            self.store,
            analysis_id="coi-bptp",
            modules={
                "p_distance": False,
                "k2p": False,
                "asap": False,
                "coi_ml_tree": False,
                "bptp": True,
            },
            parameters={
                "coi": {"genetic_code": 9},
                "coi_tree": {"executable": str(fake_iqtree), "model": "MFP"},
                "bptp": {
                    "executable": str(fake_bptp),
                    "mcmc_generations": 100,
                    "thinning": 10,
                    "burnin": 0.1,
                },
            },
        )
        fake_mafft = Path(self.temporary.name) / "fake-mafft-bptp"
        fake_mafft.write_text(
            "#!/bin/sh\n"
            "if [ \"$1\" = \"--version\" ]; then echo 'MAFFT fake 1'; exit 0; fi\n"
            "last=''\n"
            "for value in \"$@\"; do last=\"$value\"; done\n"
            "cat \"$last\"\n",
            encoding="utf-8",
        )
        fake_mafft.chmod(0o755)
        self.activate(created)
        with mock.patch.object(
            application,
            "get_configured_tool_command",
            return_value=str(fake_mafft),
        ):
            status = application.execute_resolved_workflow(
                self.store,
                created.project_run,
                created.resolved_workflow,
                _Adapter(),
                non_interactive=True,
            )
        application.finalize_manifest()
        self.assertEqual(
            "COMPLETED",
            status["steps"]["coi_ml_tree"]["state"],
        )
        self.assertEqual("COMPLETED", status["steps"]["bptp"]["state"])
        partition = json.loads(
            (
                created.project_run.run_dir
                / "coi_exploration"
                / "bptp"
                / "species_partition.json"
            ).read_text()
        )
        self.assertFalse(partition["taxonomic_conclusion"])
        self.assertEqual("NOT_ASSESSED", partition["convergence_status"])
        self.assertEqual(
            created.dataset_snapshot.dataset_id,
            partition["dataset_id"],
        )
        registry = ArtifactRegistry.load(
            self.store.project_root,
            created.project_run.run_id,
            created.project_run.run_dir / "artifact_registry.json",
            project_identifier(self.store.load()),
        )
        normalized = [
            artifact
            for artifact in registry.artifacts
            if artifact.artifact_type == "species_partition"
        ]
        self.assertTrue(normalized)
        self.assertTrue(
            all(
                artifact.validation["convergence_status"]
                == "NOT_ASSESSED"
                for artifact in normalized
            )
        )
        report = json.loads(
            (
                created.project_run.run_dir
                / "coi_exploration"
                / "barcode_report.json"
            ).read_text()
        )
        self.assertEqual(
            "NOT_ASSESSED",
            report["bptp_convergence_status"],
        )
        report_artifacts = [
            artifact
            for artifact in registry.artifacts
            if artifact.artifact_type
            in {"barcode_report", "barcode_report_json"}
        ]
        self.assertTrue(report_artifacts)
        self.assertTrue(
            all(
                artifact.validation.get("bptp_convergence_status")
                == "NOT_ASSESSED"
                for artifact in report_artifacts
            ),
            [
                (artifact.artifact_type, artifact.validation)
                for artifact in report_artifacts
            ],
        )

    def test_v2_multilocus_execution_uses_frozen_roles_after_project_edit(
        self,
    ) -> None:
        self.store.update(
            focal_taxa=("Taxon_a",),
            biological_outgroups=("Taxon_b",),
            rooting_reference="Taxon_b",
        )
        def rooting_only_fixture(*args, **kwargs):
            return replace(
                resolve_workflow(*args, **kwargs),
                steps=(ML_ROOTING,),
                auto_added_steps=(),
                reusable_artifact_ids=(),
                parallel_groups=(),
                selected_nodes=(ML_ROOTING,),
                dependency_edges=(),
                finalizer_waits_for={},
            )

        # Freeze the isolated test graph at creation, as production workflows
        # do, instead of mutating an already persisted AnalysisInstance.
        with mock.patch("arkhe.analysis_service.resolve_workflow", side_effect=rooting_only_fixture):
            created = create_multilocus_analysis(
                self.store, parameters={"coi": {"genetic_code": 9}},
                analysis_id="frozen-role-analysis",
                analysis_goal="maximum_likelihood",
            )
        workflow = created.resolved_workflow
        self.store.update(
            focal_taxa=("Taxon_b",),
            biological_outgroups=("Taxon_a",),
            rooting_reference="Taxon_a",
        )
        tree_path = (
            created.project_run.run_dir
            / "07_iqtree"
            / "ML_multigene_standardBS.treefile"
        )
        tree_path.parent.mkdir(parents=True, exist_ok=True)
        tree_path.write_text(
            "(Taxon_a:0.1,Taxon_b:0.2):0.0;\n",
            encoding="utf-8",
        )
        captured_references: list[tuple[str, ...]] = []

        def capture_root(tree, reference):
            captured_references.append(tuple(reference))
            return tree

        self.activate(created)
        with mock.patch.object(
            application,
            "root_phylo_tree_at_outgroup_clade",
            side_effect=capture_root,
        ):
            status = application.execute_resolved_workflow(
                self.store,
                created.project_run,
                workflow,
                _Adapter(),
                non_interactive=True,
            )

        self.assertEqual("COMPLETED", status["overall_state"])
        self.assertEqual([("Taxon_b",)], captured_references)
        frozen = read_taxa_tsv(
            created.project_run.run_dir
            / "inputs"
            / "taxa.snapshot.tsv"
        )
        self.assertEqual(("Taxon_b",), frozen.biological_outgroups)
        self.assertEqual(("Taxon_a",), frozen.focal_taxa)
        current = self.store.load()
        self.assertEqual(("Taxon_a",), current.biological_outgroups)
        self.assertEqual(("Taxon_b",), current.focal_taxa)


if __name__ == "__main__":
    unittest.main()
