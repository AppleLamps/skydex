import io
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

import yaml

from scripts import check_finding as checker


class CheckerTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.findings = self.root / "findings"
        self.findings.mkdir()
        self.enterContext(patch.multiple(checker, REPO_ROOT=self.root, FINDINGS_DIR=self.findings))

    def write(self, slug, **fields):
        path = self.findings / (slug + ".md")
        meta = dict(id=slug, kind="test", discoverer="@demo", claim="Test", short_description="Test")
        meta.update(fields)
        path.write_text("---\n" + yaml.safe_dump(meta) + "---\n")
        return path

    def check(self, *paths):
        output = io.StringIO()
        with patch.object(sys, "argv", ["check", "--offline", *map(str, paths)]), redirect_stdout(output):
            result = checker.main()
        return result, output.getvalue()

    def test_parse_once_per_run_and_keep_matches(self):
        self.write("one", identifiers=["TIC 123456"], coords=dict(ra_deg=359.9, dec_deg=0))
        self.write("two", identifiers={"tic": 123456}, moving=True, coords=dict(ra_deg=0.1, dec_deg=0))
        with patch.object(checker, "parse_frontmatter", wraps=checker.parse_frontmatter) as parse:
            result, out = self.check()
            self.assertEqual(parse.call_count, 2)
        self.assertEqual(result, 0)
        self.assertEqual(out.count("sky proximity"), 2)
        self.assertEqual(out.count("shared identifier"), 2)
        self.write("two", id="ONE")
        result, out = self.check()
        self.assertEqual(result, 1)
        self.assertIn("duplicate", out)
