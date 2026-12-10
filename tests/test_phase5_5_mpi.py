from __future__ import annotations

import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from arkhe.mpi_tools import (
    MpiComponent,
    MpiToolError,
    _mrbayes_configure_command,
    combined_resource_ceiling,
    configure_existing_mrbayes,
    default_mpi_processes,
    default_tool_root,
    discover_mpi_environment,
    discover_mrbayes_status,
    inspect_mrbayes,
    install_mrbayes_mpi,
    resolve_mrbayes_execution,
    run_mpi_smoke_test,
    tools_cli,
    validate_mpi_pair,
    validation_is_current,
    write_install_manifest,
)


def executable(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    path.chmod(0o755)
    return path


def mpi_component(kind: str, family: str, version: str, root: str = "/opt/mpi") -> MpiComponent:
    return MpiComponent(
        kind=kind,
        path=f"{root}/bin/{kind}",
        family=family,
        version=version,
        installation_root=root,
        architecture="Mach-O 64-bit arm64",
        compiler="clang" if kind == "mpicc" else "",
    )


class MpiDiscoveryTests(unittest.TestCase):
    def test_matching_openmpi_pair_is_accepted(self) -> None:
        valid, reason = validate_mpi_pair(
            mpi_component("mpicc", "OpenMPI", "5.0.6"),
            mpi_component("launcher", "OpenMPI", "5.0.6"),
        )
        self.assertTrue(valid, reason)

    def test_openmpi_and_mpich_mix_is_rejected(self) -> None:
        valid, reason = validate_mpi_pair(
            mpi_component("mpicc", "OpenMPI", "5.0.6"),
            mpi_component("launcher", "MPICH", "4.3.0"),
        )
        self.assertFalse(valid)
        self.assertIn("family mismatch", reason)

    def test_different_versions_are_rejected(self) -> None:
        valid, reason = validate_mpi_pair(
            mpi_component("mpicc", "OpenMPI", "4.1.6"),
            mpi_component("launcher", "OpenMPI", "5.0.6"),
        )
        self.assertFalse(valid)
        self.assertIn("version mismatch", reason)

    def test_different_installation_roots_are_rejected(self) -> None:
        valid, reason = validate_mpi_pair(
            mpi_component("mpicc", "MPICH", "4.3.0", "/one"),
            mpi_component("launcher", "MPICH", "4.3.0", "/two"),
        )
        self.assertFalse(valid)
        self.assertIn("installation root", reason)

    def test_user_tool_directory_is_configurable(self) -> None:
        with tempfile.TemporaryDirectory() as temporary, patch.dict(
            os.environ, {"ARKHE_TOOL_HOME": temporary}
        ):
            self.assertEqual(Path(temporary).resolve(), default_tool_root())

    def test_missing_compiler_and_launcher_fail_closed(self) -> None:
        environment = discover_mpi_environment(
            mpicc="/definitely/missing/mpicc", launcher="/definitely/missing/mpirun"
        )
        self.assertFalse(environment.compatible)
        self.assertEqual("mpicc was not found", environment.reason)

    def test_unknown_mpi_family_is_rejected(self) -> None:
        valid, reason = validate_mpi_pair(
            mpi_component("mpicc", "unknown", "unknown"),
            mpi_component("launcher", "unknown", "unknown"),
        )
        self.assertFalse(valid)
        self.assertIn("could not be verified", reason)

    def test_openmpi_wrapper_uses_showme_version_before_gcc_version(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            bin_dir = Path(temporary) / "bin"
            wrapper = executable(
                bin_dir / "opal_wrapper",
                "#!/bin/sh\n"
                "case \"$0\" in *mpicc) ;; *) echo 'gcc (GCC) 14.2.0'; exit 0;; esac\n"
                "if [ \"$1\" = '--showme:version' ]; then echo 'mpicc: Open MPI 4.1.6'; exit 0; fi\n"
                "if [ \"$1\" = '--showme:command' ]; then echo gcc; exit 0; fi\n"
                "echo 'gcc (GCC) 14.2.0'\n",
            )
            runtime = executable(
                bin_dir / "orterun",
                "#!/bin/sh\ncase \"$0\" in *mpirun) echo 'mpirun (Open MPI) 4.1.6';; *) echo unknown;; esac\n",
            )
            mpicc = bin_dir / "mpicc"
            launcher = bin_dir / "mpirun"
            mpicc.symlink_to(wrapper.name)
            launcher.symlink_to(runtime.name)
            environment = discover_mpi_environment(mpicc=mpicc, launcher=launcher)

        self.assertTrue(environment.compatible, environment.reason)
        self.assertEqual("OpenMPI", environment.compiler.family)
        self.assertEqual("4.1.6", environment.compiler.version)
        self.assertTrue(environment.compiler.path.endswith("/mpicc"))

    def test_architecture_mismatch_is_rejected(self) -> None:
        compiler = mpi_component("mpicc", "OpenMPI", "5.0.6")
        launcher = MpiComponent(
            kind="launcher",
            path="/opt/mpi/bin/mpirun",
            family="OpenMPI",
            version="5.0.6",
            installation_root="/opt/mpi",
            architecture="Mach-O 64-bit x86_64",
        )
        valid, reason = validate_mpi_pair(compiler, launcher)
        self.assertFalse(valid)
        self.assertIn("architectures differ", reason)


class MrBayesInspectionTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)

    def tearDown(self) -> None:
        self.temporary.cleanup()

    def test_startup_information_detects_mpi_build(self) -> None:
        mb = executable(
            self.root / "mpi-mb",
            "#!/bin/sh\necho 'MrBayes 3.2.7a'\necho 'Features: MPI'\n",
        )
        build = inspect_mrbayes(mb)
        self.assertIsNotNone(build)
        self.assertEqual("MPI", build.build_type)

    def test_filename_does_not_make_serial_build_mpi(self) -> None:
        mb = executable(
            self.root / "mrbayes-mpi",
            "#!/bin/sh\necho 'MrBayes 3.2.7a'\necho 'Features:'\n",
        )
        build = inspect_mrbayes(mb)
        self.assertIsNotNone(build)
        self.assertEqual("SERIAL_MRBAYES", build.build_type)

    def test_colon_version_line_matches_real_mrbayes_output(self) -> None:
        mb = executable(
            self.root / "mb",
            "#!/bin/sh\n"
            "echo 'MrBayes, Bayesian Analysis of Phylogeny'\n"
            "echo 'Version:   3.2.7'\n"
            "echo 'Features:  SSE AVX FMA readline'\n",
        )
        build = inspect_mrbayes(mb)
        self.assertIsNotNone(build)
        self.assertEqual("3.2.7", build.version)

    def test_process_count_matches_total_chains_without_mutating_parameters(self) -> None:
        nruns, nchains = 2, 4
        self.assertEqual(8, default_mpi_processes(nruns, nchains))
        self.assertEqual(6, default_mpi_processes(nruns, nchains, 6))
        self.assertEqual((2, 4), (nruns, nchains))

    def test_parallel_resource_ceiling_is_direct_sum_without_global_budget(self) -> None:
        self.assertEqual(20, combined_resource_ceiling(12, 8))
        self.assertEqual(24, combined_resource_ceiling(16, 8))
        self.assertIsNone(combined_resource_ceiling(None, 8))

    def test_override_above_total_chains_is_capped_without_changing_chains(self) -> None:
        self.assertEqual(8, default_mpi_processes(2, 4, 64))

    def test_invalid_scientific_chain_counts_are_rejected(self) -> None:
        with self.assertRaises(ValueError):
            default_mpi_processes(0, 4)

    def test_serial_test_execution_is_explicitly_recorded_as_one_process(self) -> None:
        mb = executable(
            self.root / "serial-test-mb",
            "#!/bin/sh\necho 'MrBayes 3.2.7a'\necho 'Features:'\n",
        )
        record = resolve_mrbayes_execution(
            mb, result_label="TEST", nruns=2, nchains=4, tool_root=self.root / "tools"
        )
        self.assertEqual("SERIAL_MRBAYES", record["status"])
        self.assertEqual(1, record["effective_processes"])

    def test_formal_serial_execution_requires_explicit_confirmation(self) -> None:
        mb = executable(
            self.root / "serial-formal-mb",
            "#!/bin/sh\necho 'MrBayes 3.2.7a'\necho 'Features:'\n",
        )
        with self.assertRaisesRegex(MpiToolError, "explicit confirmation"):
            resolve_mrbayes_execution(
                mb,
                result_label="FORMAL_CANDIDATE",
                nruns=2,
                nchains=4,
                tool_root=self.root / "tools",
            )

    def test_confirmed_formal_serial_execution_is_recorded(self) -> None:
        mb = executable(
            self.root / "serial-confirmed-mb",
            "#!/bin/sh\necho 'MrBayes 3.2.7a'\necho 'Features:'\n",
        )
        record = resolve_mrbayes_execution(
            mb,
            result_label="FORMAL_CANDIDATE",
            nruns=2,
            nchains=4,
            allow_serial=True,
            tool_root=self.root / "tools",
        )
        self.assertTrue(record["serial_fallback_confirmed"])
        self.assertEqual((2, 4), (record["nruns"], record["nchains"]))

    def test_unverified_mpi_build_is_refused(self) -> None:
        mb = executable(
            self.root / "unverified-mpi-mb",
            "#!/bin/sh\necho 'MrBayes 3.2.7a'\necho 'Features: MPI'\n",
        )
        with self.assertRaisesRegex(MpiToolError, "has not passed"):
            resolve_mrbayes_execution(
                mb, result_label="TEST", nruns=2, nchains=4, tool_root=self.root / "tools"
            )

    def test_install_requires_confirmation_before_any_download(self) -> None:
        with self.assertRaisesRegex(MpiToolError, "confirmation"):
            install_mrbayes_mpi(
                mpicc="/missing/mpicc",
                launcher="/missing/mpirun",
                tool_root=self.root / "tools",
                confirmed=False,
            )

    def test_install_manifest_uses_stable_name_and_preserves_provenance(self) -> None:
        manifest = {
            "source_url": "https://example.invalid/official.tar.gz",
            "archive_sha256": "a" * 64,
            "configure_command": ["./configure", "--with-mpi"],
            "executable_sha256": "b" * 64,
            "verified": False,
        }
        path = write_install_manifest(self.root / "tools", manifest)
        self.assertEqual("mrbayes_mpi_install_manifest.json", path.name)
        self.assertEqual(manifest, json.loads(path.read_text(encoding="utf-8")))

    def test_mpi_install_explicitly_disables_beagle(self) -> None:
        command = _mrbayes_configure_command(Path("/home/user/ARKHE_tools/mrbayes/3.2.7a-mpi"))
        self.assertIn("--with-mpi", command)
        self.assertIn("--without-beagle", command)

    def test_install_cli_accepts_explicit_source_url(self) -> None:
        source_url = "http://127.0.0.1:8765/v3.2.7a.tar.gz"
        with patch("arkhe.mpi_tools.install_mrbayes_mpi", return_value={"verified": True}) as install:
            exit_code = tools_cli(
                [
                    "install-mrbayes-mpi",
                    "--mpicc",
                    "mpicc",
                    "--launcher",
                    "mpirun",
                    "--source-url",
                    source_url,
                    "--confirm",
                ]
            )
        self.assertEqual(0, exit_code)
        self.assertEqual(source_url, install.call_args.kwargs["source_url"])


class MpiSmokeTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        bin_dir = self.root / "mpi" / "bin"
        version = "Open MPI 5.0.6"
        self.mpicc = executable(
            bin_dir / "mpicc",
            f"#!/bin/sh\nif [ \"$1\" = '--showme:command' ]; then echo clang; else echo '{version}'; fi\n",
        )
        self.launcher = executable(
            bin_dir / "mpirun",
            f"#!/bin/sh\nif [ \"$1\" = '--version' ]; then echo '{version}'; exit 0; fi\nshift 2\nexec \"$@\"\n",
        )
        self.mb = executable(
            self.root / "mb",
            "#!/bin/sh\n"
            "if [ \"$1\" = '-v' ] || [ \"$1\" = '--version' ]; then\n"
            "  echo 'MrBayes 3.2.7a'; echo 'Features: MPI'; exit 0\n"
            "fi\n"
            "for f in arkhe_mpi_smoke.run1.p arkhe_mpi_smoke.run2.p arkhe_mpi_smoke.run1.t arkhe_mpi_smoke.run2.t arkhe_mpi_smoke.con.tre; do echo data > \"$f\"; done\n"
            "echo 'Analysis completed'\n",
        )

    def tearDown(self) -> None:
        self.temporary.cleanup()

    def test_real_subprocess_fixture_passes_all_smoke_checks(self) -> None:
        mpi = discover_mpi_environment(mpicc=self.mpicc, launcher=self.launcher)
        self.assertTrue(mpi.compatible, mpi.reason)
        output = self.root / "validation"
        report = run_mpi_smoke_test(self.mb, mpi, output)
        self.assertTrue(report["verified"])
        self.assertEqual(8, report["processes"])
        self.assertEqual({"nruns": 2, "nchains": 4, "total_chains": 8}, report["scientific_parameters"])
        self.assertTrue((output / "mrbayes_mpi_validation.json").is_file())
        self.assertTrue((output / "mrbayes_mpi_validation.log").is_file())

    def test_failed_smoke_is_never_marked_verified(self) -> None:
        bad = executable(
            self.root / "bad-mb",
            "#!/bin/sh\nif [ \"$1\" = '-v' ]; then echo 'MrBayes 3.2.7a'; echo 'Features: MPI'; exit 0; fi\necho MPI_ABORT >&2\nexit 1\n",
        )
        mpi = discover_mpi_environment(mpicc=self.mpicc, launcher=self.launcher)
        report = run_mpi_smoke_test(bad, mpi, self.root / "failed")
        self.assertFalse(report["verified"])
        self.assertEqual("MPI_MRBAYES_VALIDATION_FAILED", report["status"])

    def test_configure_writes_shared_manifest_only_after_validation(self) -> None:
        tools = self.root / "shared-tools"
        config = configure_existing_mrbayes(
            self.mb,
            mpicc=self.mpicc,
            launcher=self.launcher,
            tool_root=tools,
        )
        self.assertEqual(str(self.mb.resolve()), config["mrbayes"])
        config_path = tools / "manifests" / "mrbayes_tool_config.json"
        self.assertTrue(config_path.is_file())
        status = discover_mrbayes_status(tools)
        self.assertEqual("MPI_MRBAYES_VERIFIED", status["mrbayes_status"])

    def test_changed_executable_hash_invalidates_saved_validation(self) -> None:
        mpi = discover_mpi_environment(mpicc=self.mpicc, launcher=self.launcher)
        report = run_mpi_smoke_test(self.mb, mpi, self.root / "hash-check")
        self.mb.write_text(self.mb.read_text(encoding="utf-8") + "\n# changed\n", encoding="utf-8")
        valid, reason = validation_is_current(report)
        self.assertFalse(valid)
        self.assertIn("hash changed", reason)

    def test_report_records_paths_versions_hash_command_and_output(self) -> None:
        mpi = discover_mpi_environment(mpicc=self.mpicc, launcher=self.launcher)
        report = run_mpi_smoke_test(self.mb, mpi, self.root / "record")
        serialized = json.dumps(report)
        for value in (str(self.mb), str(self.mpicc), str(self.launcher), "sha256", "command", "stdout", "stderr"):
            self.assertIn(value, serialized)

    def test_two_projects_resolve_the_same_verified_shared_tool(self) -> None:
        tools = self.root / "shared"
        configure_existing_mrbayes(
            self.mb, mpicc=self.mpicc, launcher=self.launcher, tool_root=tools
        )
        first = resolve_mrbayes_execution(
            None, result_label="TEST", nruns=2, nchains=4, tool_root=tools
        )
        second = resolve_mrbayes_execution(
            None, result_label="FORMAL_CANDIDATE", nruns=2, nchains=4, tool_root=tools
        )
        self.assertEqual(first["mrbayes_path"], second["mrbayes_path"])
        self.assertEqual("MPI_MRBAYES_VERIFIED", second["status"])

    def test_shared_tool_configuration_creates_no_scheduler_or_project_budget(self) -> None:
        tools = self.root / "no-scheduler"
        configure_existing_mrbayes(
            self.mb, mpicc=self.mpicc, launcher=self.launcher, tool_root=tools
        )
        names = {path.name for path in tools.rglob("*")}
        self.assertFalse({"scheduler.json", "resource_budget.json", "project_queue.json"} & names)

    def test_verified_execution_prefix_uses_launcher_np_eight_and_mrbayes(self) -> None:
        tools = self.root / "prefix"
        configure_existing_mrbayes(
            self.mb, mpicc=self.mpicc, launcher=self.launcher, tool_root=tools
        )
        record = resolve_mrbayes_execution(
            None, result_label="TEST", nruns=2, nchains=4, tool_root=tools
        )
        self.assertEqual(
            [str(self.launcher.resolve()), "-np", "8", str(self.mb.resolve())],
            record["command_prefix"],
        )


if __name__ == "__main__":
    unittest.main()
