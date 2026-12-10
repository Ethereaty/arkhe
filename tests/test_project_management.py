from __future__ import annotations

import hashlib
import json
import os
import tempfile
import unittest
from pathlib import Path

from arkhe.project import (
    ProjectConfig,
    ProjectGeneConfig,
    ProjectRegistry,
    ProjectSchemaError,
    ProjectStore,
    RunExistsError,
    default_analysis_defaults,
    make_run_id,
    project_value_to_path,
)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


class ProjectManagementTests(unittest.TestCase):
    def test_create_project_writes_portable_schema_and_directories(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "project"
            store = ProjectStore(root)
            config = store.create("Polycladida_4gene")
            self.assertTrue((root / "project.json").is_file())
            self.assertFalse((root / "project.yaml").exists())
            self.assertTrue((root / ".arkhe_project").is_file())
            for relative in (
                "input/accessions",
                "input/raw",
                "input/cleaned",
                "runs",
                "results",
                "logs",
            ):
                self.assertTrue((root / relative).is_dir(), relative)
            for deferred in (
                "input/original",
                "input/standardized",
                "input/metadata",
                "prepared_data",
                "workflows",
                "reports",
                "tools",
            ):
                self.assertFalse((root / deferred).exists(), deferred)
            self.assertTrue((root / "taxa.tsv").is_file())
            self.assertTrue(
                (root / "taxa.tsv")
                .read_text(encoding="utf-8")
                .startswith("schema_version\ttaxon_id\tdisplay_name\trole\tfocal\tnotes\n")
            )
            self.assertEqual(".", config.project_root)
            document = json.loads((root / "project.json").read_text(encoding="utf-8"))
            self.assertEqual(1, document["schema_version"])
            self.assertEqual(1, document["project_schema_version"])
            self.assertEqual(config.project_id, document["project_id"])
            self.assertEqual("", document["target_clade"])
            self.assertEqual(["COI", "16S", "18S", "28S"], [gene.gene_name for gene in config.genes])
            serialized = (root / "project.json").read_text(encoding="utf-8")
            self.assertNotIn(str(root.resolve()), serialized)
            self.assertNotIn(r"D:\\", serialized)

    def test_project_defaults_capture_current_settings_without_changing_runner(self) -> None:
        defaults = default_analysis_defaults()
        self.assertEqual("allow-missing", defaults["concatenation"]["mode"])
        self.assertEqual("MFP+MERGE", defaults["iqtree"]["model"])
        self.assertEqual(1000, defaults["iqtree"]["bootstrap_replicates"])
        self.assertTrue(defaults["iqtree"]["bnni"])
        self.assertFalse(defaults["iqtree"]["redo"])
        self.assertEqual(3000000, defaults["mrbayes"]["ngen"])

    def test_create_run_writes_snapshot_and_updates_last_run(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            store.create("Project")
            run = store.create_run("run-a", overrides={"preset": "test"})
            self.assertTrue((run.run_dir / "run_config.json").is_file())
            self.assertTrue((run.run_dir / "tmp").is_dir())
            self.assertTrue((run.run_dir / "logs").is_dir())
            self.assertEqual("run-a", store.load().last_run_id)
            self.assertEqual({"preset": "test"}, run.config.overrides)
            self.assertEqual(run.config.project_fingerprint, hashlib.sha256(
                json.dumps(
                    run.config.project_snapshot,
                    ensure_ascii=False,
                    sort_keys=True,
                    separators=(",", ":"),
                ).encode("utf-8")
            ).hexdigest())
            with self.assertRaises(RunExistsError):
                store.create_run("run-a")

    def test_generated_run_directory_uses_readable_project_name(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            store.create("COI 分类分析")
            run = store.create_run()
            self.assertRegex(
                run.run_id,
                r"^COI_分类分析_\d{8}T\d{6}_[0-9a-f]{8}$",
            )
            self.assertEqual(run.run_id, run.run_dir.name)
            self.assertEqual(run.run_id, store.open_run(run.run_id).run_id)

    def test_unlabelled_generated_run_id_remains_backward_compatible(self) -> None:
        self.assertRegex(make_run_id(), r"^\d{8}T\d{6}_[0-9a-f]{8}$")

    def test_run_snapshot_does_not_change_with_project_updates(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            store.create("Original")
            run = store.create_run("snapshot")
            before = sha256(run.run_dir / "run_config.json")
            store.update(project_name="Renamed")
            opened = store.open_run("snapshot")
            self.assertEqual("Original", opened.config.project_name)
            self.assertEqual(before, sha256(run.run_dir / "run_config.json"))

    def test_modified_run_snapshot_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            store.create("Original")
            run = store.create_run("snapshot")
            path = run.run_dir / "run_config.json"
            document = json.loads(path.read_text(encoding="utf-8"))
            document["project_snapshot"]["project_name"] = "Changed by hand"
            path.write_text(json.dumps(document), encoding="utf-8")
            with self.assertRaises(ProjectSchemaError):
                store.open_run("snapshot")

    def test_open_and_list_runs_do_not_modify_history(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            store = ProjectStore(Path(temporary_directory) / "project")
            store.create("Project")
            first = store.create_run("run-1")
            second = store.create_run("run-2")
            first_hash = sha256(first.run_dir / "run_config.json")
            summaries = store.list_runs()
            self.assertEqual(["run-2", "run-1"], [summary.run_id for summary in summaries])
            self.assertEqual("run-2", store.latest_run().run_id)
            self.assertEqual(first_hash, sha256(first.run_dir / "run_config.json"))
            self.assertFalse(store.open_run("run-1").legacy)

    def test_project_open_is_independent_of_process_cwd(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory).resolve()
            project = root / "project"
            unrelated = root / "unrelated"
            unrelated.mkdir()
            ProjectStore(project).create("Project")
            previous = Path.cwd()
            try:
                os.chdir(unrelated)
                loaded = ProjectStore(project).load()
            finally:
                os.chdir(previous)
            self.assertEqual("Project", loaded.project_name)

    def test_project_relative_paths_survive_moving_the_project(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            original = root / "original"
            store = ProjectStore(original)
            store.create("Movable")
            store.create_run("portable-run")
            moved = original.rename(root / "moved")

            moved_store = ProjectStore(moved)
            project = moved_store.load()
            run = moved_store.open_run("portable-run")
            self.assertEqual(".", project.project_root)
            self.assertEqual("input", run.config.input_dir)
            self.assertEqual(
                (moved / "input").resolve(),
                project_value_to_path(run.config.input_dir, moved),
            )

    def test_ensure_repairs_only_missing_project_directories(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "project"
            store = ProjectStore(root)
            store.create("Project")
            (root / "results").rmdir()
            project_before = sha256(root / "project.json")
            store.ensure()
            self.assertTrue((root / "results").is_dir())
            self.assertEqual(project_before, sha256(root / "project.json"))

    def test_adopt_legacy_project_is_non_destructive(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "legacy"
            run_dir = root / "runs" / "legacy-run"
            run_dir.mkdir(parents=True)
            legacy_state = {
                "genes": [
                    {
                        "gene_name": "28S",
                        "marker_type": "rDNA",
                        "original_fasta": "00_raw/28S.fasta",
                    }
                ],
                "outgroup": "Outgroup_taxon",
            }
            state_path = run_dir / "project_state.json"
            state_path.write_text(json.dumps(legacy_state), encoding="utf-8")
            before = sha256(state_path)
            store = ProjectStore(root)
            config = store.ensure()
            self.assertEqual("legacy-run", config.last_run_id)
            self.assertEqual(("Outgroup_taxon",), config.biological_outgroups)
            self.assertEqual("28S", config.genes[0].gene_name)
            self.assertEqual(before, sha256(state_path))
            self.assertTrue(store.open_run("legacy-run").legacy)

    def test_registry_remembers_recent_projects_without_scientific_config(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            first = root / "one"
            second = root / "two"
            ProjectStore(first).create("One")
            ProjectStore(second).create("Two")
            registry = ProjectRegistry(root / "config" / "recent.json")
            registry.remember(first)
            registry.remember(second)
            self.assertEqual(second.resolve(), registry.last_project())
            self.assertEqual([second.resolve(), first.resolve()], registry.recent_projects())
            document = json.loads(registry.path.read_text(encoding="utf-8"))
            self.assertNotIn("analysis_defaults", document)

    def test_unsupported_project_schema_is_rejected(self) -> None:
        value = ProjectConfig.create("Project").to_dict()
        value["schema_version"] = 999
        with self.assertRaises(ProjectSchemaError):
            ProjectConfig.from_dict(value)

    def test_custom_gene_configuration_round_trips(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory) / "project"
            genes = (
                ProjectGeneConfig("COI", "input/custom_coi.fasta", "protein-coding"),
                ProjectGeneConfig("28S", "input/custom_28s.fasta", "rDNA"),
            )
            store = ProjectStore(root)
            store.create("Custom", genes)
            loaded = store.load()
            self.assertEqual(genes, loaded.genes)

    def test_rooting_reference_distinguishes_taxon_and_outgroup_clade(self) -> None:
        single = ProjectConfig.create("Single").updated(
            biological_outgroups=("Out_A", "Out_B"),
            rooting_reference="Out_A",
        )
        self.assertEqual("taxon", single.rooting_reference_kind)
        self.assertEqual(("Out_A",), single.rooting_reference_taxa)

        clade = single.updated(rooting_reference=("Out_A", "Out_B"))
        self.assertEqual("outgroup_clade", clade.rooting_reference_kind)
        self.assertEqual(["Out_A", "Out_B"], clade.to_dict()["rooting_reference"])
        self.assertEqual(clade, ProjectConfig.from_dict(clade.to_dict()))


if __name__ == "__main__":
    unittest.main()
