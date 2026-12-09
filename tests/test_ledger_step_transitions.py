"""Ledger must see the new running stage after each transition, including manual Continue."""
import json
import shutil
import unittest
import test_calib_dispatch as dispatch_fixture


class LedgerStepTransitionTests(unittest.TestCase):
    def setUp(self):
        self.fixture = dispatch_fixture.DispatchTests(methodName="runTest")
        self.fixture.setUp()
        self.addCleanup(self.fixture.doCleanups)
        # Include newer native recovery/fencing modules absent from the older
        # fixture manifest, while preserving all its site/Slack stubs.
        library = self.fixture.root / "common/lib"
        for source in (dispatch_fixture.REPO / "common/lib").glob("*.py"):
            target = library / source.name
            if not target.exists():
                shutil.copyfile(source, target)
        self.observed = self.fixture.root / "ledger_observed.jsonl"
        # Real sync_run_ledger launches this local fake publisher, which reads
        # the committed state; neither Slack nor Google can be contacted.
        script = (
            "import json\nfrom pathlib import Path\n"
            f"base = Path({str(self.fixture.root / 'out/calib/run00001')!r})\n"
            "paths = sorted((base/'lanes').glob('*/calib_dispatch_state.json'))\n"
            "if not paths: paths = [base/'calib_dispatch_state.json']\n"
            f"out = Path({str(self.observed)!r})\n"
            "with out.open('a') as f:\n"
            " for path in paths:\n"
            "  s=json.loads(path.read_text())\n"
            "  f.write(json.dumps({'status':s.get('status'),'step':s.get('step')})+'\\n')\n"
        )
        (self.fixture.scripts / "sync_run_ledger.py").write_text(script)

    def assert_running_stages(self):
        rows = [json.loads(line) for line in self.observed.read_text().splitlines()]
        stages = [r["step"] for r in rows if r["status"] == "running"]
        self.assertIn("hodo_hdprm", stages)
        self.assertIn("hodo_t0", stages, rows)

    def test_next_stage_is_published_in_automatic_chain(self):
        f = self.fixture
        f._install_chain_scripts("pass\n", f.SEQ_STEPS)
        f.cfg.write_text("run: 1\nauto: true\nsteps:\n" + f.SEQ_STEPS)
        result = f.dispatch("start")
        self.assertEqual(result.returncode, 0, result.stderr + result.stdout)
        self.assert_running_stages()

    def test_manual_continue_publishes_running_after_gate(self):
        f = self.fixture
        proc = f.start_chain_async("pass\n", f.SEQ_STEPS)
        self.addCleanup(f.reap_dispatch_worker, proc)
        result = f.drive_until_done(proc)
        out, err = proc.communicate(timeout=5)
        self.assertEqual(result, 0, err + out)
        self.assert_running_stages()


if __name__ == "__main__":
    unittest.main()
