"""Process-local Slack suppression must leave shared configuration untouched."""
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from common.lib import local_notify_config as notify

class LocalSuppressionTests(unittest.TestCase):
    def test_disabled_process_does_not_read_or_modify_shared_credentials(self):
        with patch.dict(os.environ, {"E72_CALIB_NOTIFY": "0"}), patch.object(notify, "load_yaml_config", side_effect=AssertionError("must not read credentials")):
            self.assertEqual((None, "disabled"), notify.load_slack_config())

    def test_normal_behavior_returns_after_process_override(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/"notify.yml"
            path.write_text("enabled: true\ntoken: test-token\nchannel_id: test-channel\n")
            original = path.read_bytes()
            with patch.dict(os.environ, {"E72_CALIB_NOTIFY": "0"}):
                self.assertEqual((None, "disabled"), notify.load_slack_config(path))
                self.assertEqual("ok", notify.load_yaml_config(path)[1])
            with patch.dict(os.environ, {"E72_CALIB_NOTIFY": "1"}):
                self.assertEqual("ok", notify.load_slack_config(path)[1])
            self.assertEqual(original, path.read_bytes())
