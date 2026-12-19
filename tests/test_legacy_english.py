import contextlib
import io
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from arkhe import application
from arkhe.cli_adapter import ConsoleAdapter


class EnglishMenus(unittest.TestCase):
    def test_explicit_english_init_in_chinese_environment(self):
        with tempfile.TemporaryDirectory() as tmp:
            project = Path(tmp) / "project"
            proc = subprocess.run([sys.executable, "-m", "arkhe", "--lang", "en", "init",
                                   "--project-root", str(project)], input="Example\n", text=True,
                                  capture_output=True, env=dict(os.environ, ARKHE_LANGUAGE="zh-CN",
                                                               ARKHE_CONFIG_HOME=tmp))
            self.assertEqual(0, proc.returncode, proc.stderr)
            self.assertIn("project created", proc.stdout.lower())
            self.assertNotRegex(proc.stdout + proc.stderr, "[一-鿿]")

    def test_adapter_prompts_and_choices_follow_explicit_language(self):
        for language in ("en", "zh-CN"):
            for method, value in (("project_settings_menu", "1"), ("project_management_menu", "1"),
                                  ("resource_preset", "3"), ("advanced_tools_menu", "1"),
                                  ("mrbayes_serial_fallback", "2"), ("confirm_workflow_plan", "1"),
                                  ("mrbayes_additional_generations", "1")):
                with self.subTest(method=method, language=language):
                    lines = []
                    adapter = ConsoleAdapter(lambda prompt: lines.append(prompt) or value,
                                             lines.append, language)
                    if method == "confirm_workflow_plan":
                        adapter.confirm_workflow_plan(SimpleNamespace(
                            reusable_steps=(), planned_steps=(), recommended_next_step=None,
                            warnings=(), blocked_steps=(), blocking_reasons=(), output_dir="results"))
                    else:
                        getattr(adapter, method)()
                    check = self.assertNotRegex if language == "en" else self.assertRegex
                    check(" ".join(lines), "[一-鿿]")

    def test_legacy_iqtree_dialog(self):
        output = io.StringIO()
        with patch.dict(os.environ, ARKHE_LANGUAGE="en"), contextlib.redirect_stdout(output), \
                patch("builtins.input", side_effect=["1", ""]):
            application.ask_iqtree_preset_settings()
        self.assertNotRegex(output.getvalue(), "[一-鿿]")
        self.assertIn("-B 1000", output.getvalue())

    def test_frozen_resource_label_is_localized_only_for_display(self):
        resource = {"label": "自定义：最多 3 核"}
        workflow = SimpleNamespace(source=SimpleNamespace(analysis_target=SimpleNamespace(value="ml")),
                                   steps=("iqtree",), auto_added_steps=(), reusable_artifact_ids=(),
                                   resolved_parameters={"resource": resource}, warnings=())
        lines = []
        with patch.dict(os.environ, ARKHE_LANGUAGE="zh-CN"):
            ConsoleAdapter(output_fn=lines.append, language="en").show_resolved_workflow(workflow)
        self.assertIn("Custom: up to 3 cores", " ".join(lines))
        self.assertNotRegex(" ".join(lines), "[一-鿿]")
        self.assertEqual("自定义：最多 3 核", resource["label"])
