import io
import os
import unittest
from contextlib import redirect_stderr, redirect_stdout
from unittest.mock import patch

from scripts import send_weekly_digest as digest


class DigestTests(unittest.TestCase):
    def run_digest(self, *args, key="test"):
        config = {
            "SKYDEX_SUBSCRIBERS_REPO": "example/list",
            "SKYDEX_SUBSCRIBERS_TOKEN": "test",
            "RESEND_API_KEY": key,
        }
        out = io.StringIO()
        with (
            patch.dict(os.environ, config, clear=True),
            patch("sys.argv", ["digest", *args]),
            patch.object(digest, "load_recent_findings", return_value=[]),
            patch.object(digest, "load_subscribers") as load,
            patch.object(digest, "send_resend_email") as send,
            redirect_stdout(out), redirect_stderr(out),
        ):
            result = digest.main()
        load.assert_not_called()
        send.assert_not_called()
        return result, out.getvalue()

    def test_preview_always_uses_sample_subscriber(self):
        result, output = self.run_digest("--dry-run")
        self.assertEqual(result, 0)
        self.assertIn("[DRY RUN]", output)

    def test_missing_delivery_key_stops_before_loading_subscribers(self):
        result, output = self.run_digest(key="")
        self.assertEqual(result, 1)
        self.assertIn("RESEND_API_KEY", output)

    def test_preview_cannot_send_a_demo(self):
        with self.assertRaises(SystemExit) as exit_status:
            self.run_digest("--dry-run", "--demo-to", "demo@example.invalid")
        self.assertEqual(exit_status.exception.code, 2)
