from pathlib import Path
import re
import unittest

from arkhe.brand import ARKHE_VERSION


class ReleaseMetadataTests(unittest.TestCase):
    def test_version_matches_package_build_and_citation(self):
        root = Path(__file__).resolve().parents[1]
        for filename, pattern in (
            ("pyproject.toml", r'^version\s*=\s*"([^"]+)"'),
            ("setup.py", r'^\s*version\s*=\s*"([^"]+)"'),
            ("CITATION.cff", r'^version:\s*"([^"]+)"'),
        ):
            with self.subTest(filename=filename):
                match = re.search(pattern, (root / filename).read_text(), re.MULTILINE)
                self.assertIsNotNone(match)
                self.assertEqual(ARKHE_VERSION, match.group(1))

    def test_development_citation_does_not_claim_a_public_release_date(self):
        if ".dev" in ARKHE_VERSION:
            citation = (Path(__file__).resolve().parents[1] / "CITATION.cff").read_text()
            self.assertNotRegex(citation, r"(?m)^date-released:")
