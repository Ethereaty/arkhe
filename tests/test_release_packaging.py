from __future__ import annotations

import importlib.util
import re
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "generate_checksums.py"
SPEC = importlib.util.spec_from_file_location(
    "arkhe_generate_checksums",
    SCRIPT,
)
assert SPEC is not None and SPEC.loader is not None
CHECKSUMS = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(CHECKSUMS)


class ReleasePackagingTests(unittest.TestCase):
    def test_distribution_inventory_is_relative_to_dist_directory(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            dist = root / "dist"
            dist.mkdir()
            wheel = dist / "arkhe-0.6.0-py3-none-any.whl"
            source = dist / "arkhe-0.6.0.tar.gz"
            wheel.write_bytes(b"wheel")
            source.write_bytes(b"source")
            output = dist / "SHA256SUMS"

            CHECKSUMS.write_inventory(
                dist,
                output,
                (source, wheel),
            )

            inventory = output.read_text(encoding="utf-8")
            self.assertIn("  ./arkhe-0.6.0.tar.gz\n", inventory)
            self.assertIn("  ./arkhe-0.6.0-py3-none-any.whl\n", inventory)
            self.assertNotIn("./dist/", inventory)

    def test_sdist_manifest_includes_repository_control_files(self) -> None:
        manifest = (ROOT / "MANIFEST.in").read_text(encoding="utf-8")
        self.assertIn("include .gitignore", manifest)
        self.assertIn("include .github/workflows/ci.yml", manifest)

    def test_legacy_setup_fallback_matches_pyproject_version(self) -> None:
        pyproject = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
        setup_source = (ROOT / "setup.py").read_text(encoding="utf-8")
        pyproject_version = re.search(
            r'^version = "([^"]+)"$',
            pyproject,
            flags=re.MULTILINE,
        )
        setup_version = re.search(
            r'^    version="([^"]+)",$',
            setup_source,
            flags=re.MULTILINE,
        )
        self.assertIsNotNone(pyproject_version)
        self.assertIsNotNone(setup_version)
        self.assertEqual(pyproject_version.group(1), setup_version.group(1))


if __name__ == "__main__":
    unittest.main()
