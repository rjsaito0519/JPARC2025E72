"""Static Plotly caching must not cache dynamic calibration state."""
import hashlib
import http.client
import re
import tempfile
import threading
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from calibration.mip_web import mip_web as web


class StaticAssetCacheTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.asset = Path(temporary.name) / "plotly.min.js"
        self.asset.write_bytes(b"window.Plotly={version:'first'};")
        patcher = patch.object(web, "PLOTLY", self.asset)
        patcher.start()
        self.addCleanup(patcher.stop)
        app = SimpleNamespace(run=12, particle="K", detector="BH2", quantity="mip",
                              token="test-token", state=lambda: {"run": 12, "status": "test"})
        self.portal = SimpleNamespace(available=lambda: [], resolve=lambda query: app)
        self.server = self.start_server()

    def start_server(self):
        server = web.ThreadingHTTPServer(("127.0.0.1", 0), web.handler(portal=self.portal))
        worker = threading.Thread(target=server.serve_forever, daemon=True)
        worker.start()
        self.addCleanup(worker.join, 5)
        self.addCleanup(server.server_close)
        self.addCleanup(server.shutdown)
        return server

    def get(self, path, headers=None, server=None):
        server = server or self.server
        connection = http.client.HTTPConnection("127.0.0.1", server.server_port, timeout=5)
        try:
            connection.request("GET", path, headers=headers or {})
            response = connection.getresponse()
            return response.status, dict(response.getheaders()), response.read()
        finally:
            connection.close()

    def asset_url(self, server=None):
        status, headers, body = self.get("/?run=12&particle=K", server=server)
        self.assertEqual(200, status)
        self.assertEqual("no-store", headers["Cache-Control"])
        self.assertNotIn(b"__PLOTLY_VERSION__", body)
        return re.search(rb'<script src="([^"]+)"', body)[1].decode()

    def test_versioned_asset_has_content_hash_and_private_cache(self):
        data = self.asset.read_bytes()
        digest = hashlib.sha256(data).hexdigest()
        url = self.asset_url()
        self.assertEqual("/plotly.min.js?v=" + digest, url)
        status, headers, body = self.get(url)
        self.assertEqual((200, data), (status, body))
        self.assertEqual('"' + digest + '"', headers["ETag"])
        self.assertEqual("private, max-age=31536000, immutable", headers["Cache-Control"])
        self.assertEqual("application/javascript", headers["Content-Type"])

    def test_matching_validators_return_no_body(self):
        url = self.asset_url()
        _, headers, _ = self.get(url)
        for validator in (headers["ETag"], "W/" + headers["ETag"],
                          '"unrelated", ' + headers["ETag"], "*"):
            with self.subTest(validator=validator):
                status, observed, body = self.get(url, {"If-None-Match": validator})
                self.assertEqual((304, b""), (status, body))
                self.assertEqual(headers["ETag"], observed["ETag"])
                self.assertEqual(headers["Cache-Control"], observed["Cache-Control"])
                self.assertNotIn("Content-Length", observed)

    def test_unversioned_or_wrong_version_is_revalidated(self):
        data = self.asset.read_bytes()
        for url in ("/plotly.min.js", "/plotly.min.js?v=old", "/plotly.min.js?v=a&v=b"):
            with self.subTest(url=url):
                status, headers, body = self.get(url, {"If-None-Match": '"old"'})
                self.assertEqual((200, data), (status, body))
                self.assertEqual("no-cache", headers["Cache-Control"])
                status, _, body = self.get(url, {"If-None-Match": headers["ETag"]})
                self.assertEqual((304, b""), (status, body))

    def test_dynamic_html_and_state_never_use_asset_cache(self):
        for path in ("/", "/portal-health", "/runs", "/state?run=12"):
            with self.subTest(path=path):
                status, headers, body = self.get(path, {"If-None-Match": "*"})
                self.assertEqual(200, status)
                self.assertEqual("no-store", headers["Cache-Control"])
                self.assertNotIn("ETag", headers)
                self.assertTrue(body)

    def test_restart_publishes_changed_asset_under_new_url(self):
        old_data = self.asset.read_bytes()
        old_url = self.asset_url()
        self.asset.write_bytes(b"window.Plotly={version:'second'};")
        replacement = self.start_server()
        new_url = self.asset_url(replacement)
        self.assertNotEqual(old_url, new_url)
        status, _, body = self.get(new_url, server=replacement)
        self.assertEqual((200, self.asset.read_bytes()), (status, body))
        status, _, body = self.get(old_url)
        self.assertEqual((200, old_data), (status, body))


if __name__ == "__main__":
    unittest.main()
