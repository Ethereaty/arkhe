import unittest

from arkhe.cli_adapter import ConsoleAdapter


class PresetContextTests(unittest.TestCase):
    def test_mrbayes_presets_do_not_imply_a_taxonomic_scope(self):
        for language in ["en", "zh-CN"]:
            lines = []
            ConsoleAdapter(lambda prompt: "1", lines.append, language).mrbayes_preset()
            rendered = "\n".join(lines)
            self.assertNotIn("Polycladida", rendered)
            self.assertIn("MrBayes", rendered)
            self.assertIn("ARKHE", rendered)
