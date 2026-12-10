"""Run-independent calibration portal, routing and token isolation."""
import importlib.util
import json
from pathlib import Path
import tempfile
import threading
import unittest
import urllib.error
import urllib.request
from unittest.mock import patch

REPO = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("portal_web", REPO / "calibration/mip_web/mip_web.py")
web = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(web)


class PortalTests(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.folder = Path(self.directory.name)
        for name in ("OUTPUT_DIR", "DATA_DIR", "WORK_DIR", "PARAM_DIR", "SCRATCH_DIR"):
            patcher = patch.object(web.config, name, self.folder/name)
            patcher.start()
            self.addCleanup(patcher.stop)
        self.groups = self.folder / "groups"
        self.groups.mkdir()
        group_patch = patch.object(web, "GROUP_CONFIG_DIR", self.groups)
        group_patch.start()
        self.addCleanup(group_patch.stop)
        self.portal = web.Portal()
        for run in (12, 13):
            path = Path(web.config.DATA_DIR)/f"run{run:05d}_Hodo.root"
            path.parent.mkdir(parents=True, exist_ok=True)
            path.touch()
            self.fit(run, "Pi", "hdprm")
            self.fit(run, "Pi", "t0")

    def fit(self, run, particle, mode):
        kind = "T0_Offset" if mode == "t0" else "BH2_HDPRM"
        path = Path(web.config.OUTPUT_DIR)/"root"/f"run{run:05d}"/f"run{run:05d}_{kind}_{particle}.root"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.touch()

    def test_available_only_saved_results_with_matching_decode(self):
        self.fit(14, "Pi", "hdprm")
        self.assertEqual(4, len(self.portal.available()))
        self.assertEqual({12, 13}, {row["run"] for row in self.portal.available()})
        self.assertFalse(self.portal.applications)
        self.assertTrue(all(not row["ready"] for row in self.portal.available()))

    def test_workspaces_are_independent_and_reused(self):
        first = self.portal.resolve({"run": ["12"]})
        self.assertIs(first, self.portal.resolve({"run": ["12"]}))
        others = [self.portal.resolve({"run": ["13"]}), self.portal.resolve({"run": ["12"], "mode": ["t0"]}),
                  self.portal.resolve({"run": ["12"], "particle": ["K"]})]
        self.assertEqual(4, len({app.token for app in [first, *others]}))
        self.assertEqual(4, len({app.staging_path for app in [first, *others]}))
        for app in others:
            self.assertIs(first.preview_lock, app.preview_lock)

    def test_cached_workspace_rebinds_group_input_without_reusing_staged_edits(self):
        query = {"run": ["12"], "particle": ["Pi"]}
        app = self.portal.resolve(query)
        old = app.state()
        token = app.token
        web.write_json(app.staging_path, dict(fingerprint=old["fingerprint"],
                       staged={"bh2-3-u": {"settings": "old-input"}}, receipts={}, revision=1))
        group_root = self.folder/"merged/run00012_Hodo.root"
        group_root.parent.mkdir()
        group_root.write_bytes(b"new-group-input")
        group = {"name": "beam_group", "runs": [12, 13], "representative_run": 12,
                 "calib_particle": "pion"}
        with patch.object(web.hodo_group, "resolve_representative_input",
                          return_value=(group_root, group)):
            current = self.portal.resolve(query)
        self.assertIs(app, current)
        self.assertEqual(token, current.token)
        state = current.state()
        self.assertEqual(str(group_root), state["input_root"])
        self.assertEqual([12, 13], state["hodo_group_runs"])
        self.assertEqual("beam_group", state["hodo_group"])
        self.assertEqual(str(current.fit_output()), state["fit_root"])
        self.assertEqual(str(web.fit_overrides.overrides_path(12)), state["override_path"])
        self.assertNotEqual(old["fingerprint"], state["fingerprint"])
        self.assertFalse(state["staged"])
        self.assertIn("破棄", state["notice"])
        with self.assertRaisesRegex(ValueError, "変わり"):
            current.require_current({"fingerprint": old["fingerprint"]}, current.document())

    def test_cached_group_metadata_refresh_preserves_unchanged_input(self):
        query = {"run": ["12"], "particle": ["Pi"]}
        root = Path(web.config.DATA_DIR)/"run00012_Hodo.root"
        group = {"name": "beam_group", "runs": [12, 13], "representative_run": 12}
        with patch.object(web.hodo_group, "resolve_representative_input", return_value=(root, group)):
            app = self.portal.resolve(query)
        before = app.state()
        changed = dict(group, runs=[12, 14])
        with patch.object(web.hodo_group, "resolve_representative_input", return_value=(root, changed)):
            current = self.portal.resolve(query)
        after = current.state()
        self.assertIs(current, app)
        self.assertEqual(before["fingerprint"], after["fingerprint"])
        self.assertEqual(before["gate"], after["gate"])
        self.assertEqual([12, 14], after["hodo_group_runs"])

    def group(self, name="beam_group", representative=12, runs=(12, 14)):
        path = self.groups / (name + ".yml")
        path.write_text(json.dumps({"HODO_GROUP": {
            "runs": list(runs), "representative_run": representative,
            "calib_particle": "pion"}}))
        root = web.hodo_group.input_path(name, representative)
        root.parent.mkdir(parents=True, exist_ok=True)
        root.touch()
        return path, root

    def test_run_listing_identifies_group_and_individual_results(self):
        self.group()
        rows = self.portal.available()
        for row in rows:
            self.assertEqual("beam_group" if row["run"] == 12 else None, row["hodo_group"])
            self.assertEqual([12, 14] if row["run"] == 12 else [], row["hodo_group_runs"])

    def test_listing_reads_each_group_once_and_reloads_next_request(self):
        path, _ = self.group()
        with patch.object(web.hodo_group, "load_group", wraps=web.hodo_group.load_group) as load:
            before = self.portal.available()
            self.assertEqual(1, load.call_count)
            data = json.loads(path.read_text())
            data["HODO_GROUP"]["runs"] = [12, 15]
            path.write_text(json.dumps(data))
            after = self.portal.available()
            self.assertEqual(2, load.call_count)
        self.assertEqual([12, 14], next(row for row in before if row["run"] == 12)["hodo_group_runs"])
        self.assertEqual([12, 15], next(row for row in after if row["run"] == 12)["hodo_group_runs"])

    def test_group_input_missing_never_falls_back_to_individual_input(self):
        _, root = self.group()
        root.unlink()
        self.assertEqual({13}, {row["run"] for row in self.portal.available()})

    def test_duplicate_representative_and_invalid_config_remain_errors(self):
        first, _ = self.group()
        self.group("other_group")
        with self.assertRaisesRegex(ValueError, "multiple Hodo groups"):
            self.portal.available()
        (self.groups / "other_group.yml").unlink()
        first.write_text("HODO_GROUP: [")
        with self.assertRaisesRegex(ValueError, "caliblist read failed"):
            self.portal.available()

    def test_dc_only_listing_does_not_require_hodo_configuration(self):
        (self.groups / "invalid.yml").write_text("HODO_GROUP: [")
        with patch.object(web.config, "OUTPUT_DIR", self.folder / "dc_only"):
            self.assertEqual([], self.portal.available())
            root = Path(web.config.OUTPUT_DIR) / "root/run00012/run00012_BLC1_TDC_K.root"
            root.parent.mkdir(parents=True)
            root.touch()
            rows = self.portal.available()
        self.assertEqual(1, len(rows))
        self.assertEqual("dc_tdc", rows[0]["mode"])

    def test_unused_duplicate_group_does_not_hide_other_results(self):
        self.group("unused_first", 50, (50, 51))
        self.group("unused_second", 50, (50, 52))
        self.assertEqual({12, 13}, {row["run"] for row in self.portal.available()})

    def test_particle_ambiguity_requires_selection_without_a_session(self):
        self.fit(12, "K", "hdprm")
        with self.assertRaisesRegex(ValueError, "PiとK"):
            self.portal.resolve({"run": ["12"]})
        path = Path(web.config.OUTPUT_DIR)/"calib/run00012/lanes/hodo/calib_dispatch_state.json"
        web.write_json(path, {"status": "held", "calib_particle": "kaon"})
        self.assertEqual("K", self.portal.resolve({"run": ["12"]}).particle)

    def test_default_run_launcher_can_return_to_picker(self):
        self.portal.default_run=12
        server=web.ThreadingHTTPServer(("127.0.0.1",0),web.handler(portal=self.portal))
        worker=threading.Thread(target=server.serve_forever,daemon=True)
        worker.start()
        try:
            base=f"http://127.0.0.1:{server.server_port}"
            with urllib.request.urlopen(base+"/") as response:
                self.assertEqual((web.HERE/"calib_portal.html").read_text(),response.read().decode())
            with urllib.request.urlopen(base+"/?run=12&particle=Pi") as response:
                page=response.read().decode()
            self.assertIn('id="detector"',page)
            self.assertNotIn("__TOKEN__",page)
        finally:
            server.shutdown()
            server.server_close()
            worker.join(timeout=5)

    def test_invalid_context_never_creates_a_workspace(self):
        for query in ({}, {"run": ["../12"]}, {"run": ["12", "13"]}, {"run": ["99999"]},
                      {"run": ["12"], "mode": ["unknown"]}, {"run": ["12"], "particle": ["Proton"]}):
            with self.assertRaises(ValueError):
                self.portal.resolve(query)
        self.assertFalse(self.portal.applications)

    def test_http_root_links_and_cross_workspace_token_rejection(self):
        first = self.portal.resolve({"run": ["12"]})
        second = self.portal.resolve({"run": ["13"]})
        for app in (first, second):
            app.state = lambda app=app: {"run": app.run, "particle": app.particle, "mode": app.mode}
            app.edit = lambda request: {"edited": True}
        server = web.ThreadingHTTPServer(("127.0.0.1", 0), web.handler(portal=self.portal))
        worker = threading.Thread(target=server.serve_forever, daemon=True)
        worker.start()
        self.addCleanup(worker.join)
        self.addCleanup(server.server_close)
        self.addCleanup(server.shutdown)
        base = f"http://127.0.0.1:{server.server_port}"
        with urllib.request.urlopen(base+"/") as response:
            self.assertIn("較正レビュー", response.read().decode())
        with urllib.request.urlopen(base+"/runs") as response:
            self.assertEqual(4, len(json.load(response)["runs"]))
        for run in (12, 13):
            with urllib.request.urlopen(base+f"/state?run={run}") as response:
                self.assertEqual(run, json.load(response)["run"])
        request = urllib.request.Request(base+"/edit?run=13", data=b"{}", headers={"X-MIP-Token": first.token})
        with self.assertRaises(urllib.error.HTTPError) as error:
            urllib.request.urlopen(request)
        self.assertEqual(403, error.exception.code)
        with urllib.request.urlopen(base+"/?run=13&mode=hdprm") as response:
            page = response.read().decode()
            self.assertIn(second.token, page)
            self.assertNotIn(first.token, page)
            self.assertNotIn("__PARTICLE__", page)
        with urllib.request.urlopen(base+"/?run=99999") as response:
            self.assertIn("Hodo decode", response.read().decode())


if __name__ == "__main__":
    unittest.main()
