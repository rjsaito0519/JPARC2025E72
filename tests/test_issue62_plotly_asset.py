"""Plotly asset loading and HTTP delivery must not depend on NumPy's install path."""
import gzip
import subprocess
import textwrap
import sys
import tempfile
import threading
import unittest
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path
from unittest.mock import patch

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "calibration/tdc_window_web"))
import tdc_window_web as web


class PlotlyAssetTests(unittest.TestCase):
    def test_asset_resolution_uses_plotly_package_when_numpy_is_elsewhere(self):
        with tempfile.TemporaryDirectory(prefix="issue62-numpy-base-") as root:
            fake_numpy_path = str(Path(root) / "base-env" / "numpy" / "__init__.py")
            with patch.object(web.np, "__file__", fake_numpy_path):
                loaded = web._read_plotly_js()
        self.assertEqual(web.PLOTLY_RAW, loaded)
        self.assertGreater(len(loaded), 100_000)
        self.assertIn(b"Plotly", loaded[:200_000])

    def test_missing_plotly_asset_has_a_clear_import_diagnostic(self):
        with tempfile.TemporaryDirectory(prefix="issue62-empty-plotly-") as root:
            with patch.object(web.resources, "files", return_value=Path(root)):
                with self.assertRaisesRegex(RuntimeError, "Plotly's bundled JavaScript asset"):
                    web._read_plotly_js()

    def test_module_import_succeeds_with_numpy_and_plotly_in_separate_locations(self):
        module_dir = str(REPO / "calibration/tdc_window_web")
        script = textwrap.dedent(f"""\
            import sys
            import numpy as np
            np.__file__ = "/synthetic/base-env/site-packages/numpy/__init__.py"
            sys.path.insert(0, {module_dir!r})
            import tdc_window_web
            assert tdc_window_web.PLOTLY_RAW
            print("mixed-location-import-ok")
        """)
        result = subprocess.run([sys.executable, "-c", script], cwd=REPO,
                                text=True, capture_output=True, timeout=30)
        self.assertEqual(0, result.returncode, result.stderr)
        self.assertIn("mixed-location-import-ok", result.stdout)

    def test_plotly_http_route_serves_plain_and_gzip_payloads(self):
        server = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(None, ""))
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        self.addCleanup(server.server_close)
        self.addCleanup(server.shutdown)
        url = f"http://127.0.0.1:{server.server_port}/plotly.min.js"

        with urllib.request.urlopen(url, timeout=5) as response:
            plain = response.read()
            self.assertEqual("application/javascript", response.headers.get_content_type())
            self.assertIsNone(response.headers.get("Content-Encoding"))
        self.assertEqual(web.PLOTLY_RAW, plain)

        request = urllib.request.Request(url, headers={"Accept-Encoding": "gzip"})
        with urllib.request.urlopen(request, timeout=5) as response:
            compressed = response.read()
            self.assertEqual("gzip", response.headers.get("Content-Encoding"))
        self.assertEqual(web.PLOTLY_RAW, gzip.decompress(compressed))


if __name__ == "__main__":
    unittest.main()
