import io
import json
import sys
import tempfile
import unittest
from contextlib import redirect_stdout, redirect_stderr
from pathlib import Path
from unittest.mock import patch

from scripts import generate_aliases as aliases


class AliasTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        (root / "demo.md").write_text("---\ncoords: {ra_deg: 1, dec_deg: 2}\n---\n")
        self.out = root / "_aliases.json"
        self.enterContext(patch.multiple(aliases, FINDINGS_DIR=root, OUT_PATH=self.out))

    def resolve(self, responses):
        with (
            patch.object(sys, "argv", ["aliases"]),
            patch.object(aliases, "http_get_json", side_effect=responses) as get,
            redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()),
        ):
            self.assertEqual(aliases.main(), 0)
        return get.call_count, json.loads(self.out.read_text())

    def test_recovery_after_outage(self):
        calls, cache = self.resolve(TimeoutError())
        self.assertEqual(calls, 4)
        self.assertNotIn("demo", cache["coordKeys"])
        calls, cache = self.resolve([{"data": [[123]]}, {"data": []}, {"data": []}])
        self.assertEqual(calls, 3)
        self.assertEqual(cache["aliases"]["demo"], ["Gaia DR4 123"])
        self.assertEqual(self.resolve([])[0], 0)

    def test_partial_result_retries_but_genuine_empty_result_is_cached(self):
        _, cache = self.resolve([{"data": [[123]]}, TimeoutError(), TimeoutError(), {"data": []}])
        self.assertNotIn("demo", cache["coordKeys"])
        self.assertEqual(cache["aliases"]["demo"], ["Gaia DR4 123"])
        self.assertEqual(self.resolve([{"data": []}] * 3)[0], 3)
        self.assertEqual(self.resolve([])[0], 0)
