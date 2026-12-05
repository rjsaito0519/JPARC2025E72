"""Regression tests for coalesced and retryable run-ledger Sheets syncs."""
from contextlib import nullcontext
import importlib.util
import io
import json
import subprocess
import sys
import time
import tempfile
import unittest
import urllib.error
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from common.lib import google_sheets_ledger

SCRIPT = REPO / 'calibration' / 'scripts' / 'sync_run_ledger.py'
SPEC = importlib.util.spec_from_file_location('sync_run_ledger_queue_test', SCRIPT)
sync_run_ledger = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(sync_run_ledger)


class SyncQueueTests(unittest.TestCase):
    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp_dir.cleanup)
        self.queue_path = Path(self.temp_dir.name) / 'pending.json'
        self.clock = [0.0]

    def sleep(self, seconds):
        self.clock[0] += seconds

    def enqueue(self, runs):
        _target_key, generation = sync_run_ledger.enqueue_sync_runs(
            self.queue_path, 'fake-destination-id-1234567890', 'Test', runs,
        )
        return generation

    def drain(self, syncer, *, request_generation):
        return sync_run_ledger.drain_sync_queue(
            self.queue_path, 'fake-destination-id-1234567890', 'Test', syncer,
            request_generation=request_generation,
            sleep_fn=self.sleep, clock_fn=lambda: self.clock[0],
            debounce_seconds=1, cooldown_seconds=2,
        )

    def test_concurrent_lane_requests_are_unioned_into_one_sync(self):
        generation = self.enqueue([2177])
        generation = self.enqueue([2178])
        generation = self.enqueue([2179])
        generation = self.enqueue([2180])
        batches = []

        self.assertTrue(self.drain(lambda runs: batches.append(runs) or 0,
                                   request_generation=generation))
        self.assertEqual([[2177, 2178, 2179, 2180]], batches)
        state = json.loads(self.queue_path.read_text())
        self.assertEqual({}, state['targets'][next(iter(state['targets']))]['pending'])

    def test_terminal_update_arriving_during_publish_is_flushed_after_start(self):
        generation = self.enqueue([2177])
        observed_states = []
        terminal_generation = []
        current_state = {'2177': 'running'}
        batches = []

        def publish(runs):
            batches.append(runs)
            observed_states.append(current_state['2177'])
            if len(batches) == 1:
                current_state['2177'] = 'complete'
                terminal_generation.append(self.enqueue([2177]))
            return 0

        self.assertTrue(self.drain(publish, request_generation=generation))
        self.assertTrue(self.drain(publish, request_generation=terminal_generation[0]))
        self.assertEqual([[2177], [2177]], batches)
        self.assertEqual(['running', 'complete'], observed_states)
        state = json.loads(self.queue_path.read_text())
        self.assertEqual({}, state['targets'][next(iter(state['targets']))]['pending'])

    def test_failed_publish_keeps_pending_runs_for_a_later_invocation(self):
        generation = self.enqueue([2177, 2178])
        with self.assertRaises(RuntimeError):
            self.drain(lambda _runs: 1, request_generation=generation)
        state = json.loads(self.queue_path.read_text())
        target = state['targets'][next(iter(state['targets']))]
        self.assertEqual(['2177', '2178'], sorted(target['pending']))
        skipped_calls = []
        with self.assertRaisesRegex(RuntimeError, 'previous Sheets sync failed'):
            self.drain(lambda runs: skipped_calls.append(runs) or 1,
                       request_generation=generation)
        self.assertEqual([], skipped_calls)

        retry_generation = self.enqueue([2177, 2178])
        batches = []
        self.assertTrue(self.drain(lambda runs: batches.append(runs) or 0,
                                   request_generation=retry_generation))
        self.assertEqual([[2177, 2178]], batches)

    def test_real_buffered_pipe_break_after_publish_exits_successfully_and_drains_queue(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            config_path = root / 'ledger.yml'
            cache_path = root / 'cache'
            ready_path = root / 'publish-ready'
            continue_path = root / 'continue'
            config_path.write_text(
                f'cache_dir: {cache_path}\n'
                'destination: fake-destination-id-1234567890\n'
                'credential_file: /unused/fake.json\n'
                'tab: Test\n'
                'sources:\n'
                '  - name: sample\n'
                '    spreadsheet_id: fake-source-id-1234567890\n'
                '    gid: 0\n'
                '    layout: 2025-11\n'
            )
            child = r'''import sys
import time
from pathlib import Path
from unittest.mock import patch
from calibration.scripts import sync_run_ledger

config, cache, ready, proceed = map(Path, sys.argv[1:])
# Recreate the buffered stdout that can fail only during interpreter shutdown.
sys.stdout = __import__('io').TextIOWrapper(
    __import__('io').BufferedWriter(__import__('io').FileIO(1, 'w', closefd=False)),
    encoding='utf-8')
class FakeSheet:
    requests = 1
    def metadata(self):
        return {'sheets': [{'properties': {'title': 'Test'}}]}
    def read(self, _title): return []
    def grow(self, _properties, _plan): pass
    def publish(self, _title, _plan):
        ready.write_text('ready')
        deadline = time.monotonic() + 10
        while not proceed.exists() and time.monotonic() < deadline:
            time.sleep(0.01)
        if not proceed.exists():
            raise RuntimeError('parent did not close pipe')
        return {'verified': True, 'requests': 1}
def build_ledger(_refreshed, _previous, *, runs, junk_runs):
    return {'runs': {}, 'source_errors': [], 'updated_at': '2026-12-05T00:00:00Z'}
with patch.object(sync_run_ledger.run_ledger, 'refresh_sources', return_value=[]), \
     patch.object(sync_run_ledger.run_ledger, 'build_ledger', side_effect=build_ledger), \
     patch.object(sync_run_ledger, 'SheetsClient', return_value=FakeSheet()), \
     patch.object(sync_run_ledger, 'plan_updates', return_value={
         'records': [], 'updates': [], 'inserted': 0, 'changed': 0,
         'required_rows': 1, 'required_columns': 1}), \
     patch('common.lib.run_ledger_style.apply_style', return_value=False), \
     patch.object(sync_run_ledger, 'locked_path', side_effect=lambda _path: __import__('contextlib').nullcontext()), \
     patch.object(sync_run_ledger, 'SYNC_DEBOUNCE_SECONDS', 0), \
     patch.object(sync_run_ledger, 'SYNC_COOLDOWN_SECONDS', 0):
    raise SystemExit(sync_run_ledger.main([
        '--config', str(config), '--write', '--runs', '2208,2263']))
'''
            proc = subprocess.Popen(
                [sys.executable, '-c', child, str(config_path), str(cache_path),
                 str(ready_path), str(continue_path)],
                cwd=REPO, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            )
            try:
                deadline = time.monotonic() + 10
                while not ready_path.exists() and time.monotonic() < deadline:
                    if proc.poll() is not None:
                        break
                    time.sleep(0.01)
                self.assertTrue(ready_path.exists(), 'fake publish was not reached')
                proc.stdout.close()
                continue_path.write_text('continue')
                returncode = proc.wait(timeout=10)
                stderr = proc.stderr.read().decode('utf-8', errors='replace')
                self.assertEqual(0, returncode, stderr)
            finally:
                if proc.poll() is None:
                    proc.kill()
                    proc.wait(timeout=5)
                proc.stderr.close()

            receipt = json.loads((cache_path / 'last_publish.json').read_text())
            success = json.loads((cache_path / 'last_publish_success.json').read_text())
            self.assertTrue(receipt['ok'])
            self.assertTrue(success['ok'])
            queue = json.loads((cache_path / 'sheets-sync-pending.json').read_text())
            target = queue['targets'][next(iter(queue['targets']))]
            self.assertEqual({}, target['pending'])

    def test_write_runs_cli_uses_queue_and_fake_sheet_client(self):
        with tempfile.TemporaryDirectory() as directory:
            config_path = Path(directory) / 'ledger.yml'
            cache_path = Path(directory) / 'cache'
            config_path.write_text(
                f'cache_dir: {cache_path}\n'
                'destination: fake-destination-id-1234567890\n'
                'credential_file: /unused/fake.json\n'
                'tab: Test\n'
                'sources:\n'
                '  - name: sample\n'
                '    spreadsheet_id: fake-source-id-1234567890\n'
                '    gid: 0\n'
                '    layout: 2025-11\n'
            )
            fake_sheet = SimpleNamespace(
                metadata=lambda: {'sheets': [{'properties': {'title': 'Test'}}]},
                read=lambda _title: [], grow=lambda _properties, _plan: None,
                publish=lambda _title, _plan: {'verified': True, 'requests': 1},
                requests=1,
            )
            build_runs = []

            def build_ledger(_refreshed, _previous, *, runs, junk_runs):
                build_runs.append(list(runs or []))
                return {'runs': {}, 'source_errors': [], 'updated_at': '2026-11-27T00:00:00Z'}

            with patch.object(sync_run_ledger.run_ledger, 'refresh_sources', return_value=[]), \
                 patch.object(sync_run_ledger.run_ledger, 'build_ledger', side_effect=build_ledger), \
                 patch.object(sync_run_ledger, 'SheetsClient', return_value=fake_sheet), \
                 patch.object(sync_run_ledger, 'plan_updates', return_value={
                     'records': [], 'updates': [], 'inserted': 0, 'changed': 0,
                     'required_rows': 1, 'required_columns': 1,
                 }), \
                 patch('common.lib.run_ledger_style.apply_style', return_value=False), \
                 patch.object(sync_run_ledger, 'locked_path', side_effect=lambda _path: nullcontext()), \
                 patch.object(sync_run_ledger, 'SYNC_DEBOUNCE_SECONDS', 0), \
                 patch.object(sync_run_ledger, 'SYNC_COOLDOWN_SECONDS', 0):
                result = sync_run_ledger.main([
                    '--config', str(config_path), '--write', '--runs', '2177,2178',
                ])

            self.assertEqual(0, result)
            self.assertEqual([[2177, 2178]], build_runs)
            self.assertTrue((cache_path / 'last_publish_success.json').exists())
            queue = json.loads((cache_path / 'sheets-sync-pending.json').read_text())
            target = queue['targets'][next(iter(queue['targets']))]
            self.assertEqual({}, target['pending'])


class SheetsRetryTests(unittest.TestCase):
    def response(self):
        class Response(io.BytesIO):
            def __enter__(self):
                return self

            def __exit__(self, *_args):
                self.close()

        return Response(b'{"ok": true}')

    def client(self):
        client = google_sheets_ledger.SheetsClient('fake-destination-id-1234567890', '/unused')
        client.credentials = SimpleNamespace(valid=True, token='fake-token')
        return client

    def test_write_retries_http_429_with_bounded_jittered_backoff(self):
        client = self.client()
        calls = [0]

        def urlopen(_request, timeout):
            calls[0] += 1
            if calls[0] < 3:
                raise urllib.error.HTTPError('https://example.invalid', 429, 'limited', {}, None)
            return self.response()

        with patch.object(google_sheets_ledger.urllib.request, 'urlopen', side_effect=urlopen), \
             patch.object(google_sheets_ledger.time, 'sleep') as sleep, \
             patch.object(google_sheets_ledger.random, 'uniform', return_value=0.25):
            self.assertEqual({'ok': True}, client.request('POST', ':batchUpdate', {'requests': []}))

        self.assertEqual(3, calls[0])
        self.assertEqual(2, sleep.call_count)
        self.assertEqual([1.25, 2.25], [call.args[0] for call in sleep.call_args_list])

    def test_persistent_http_429_stops_after_finite_attempts(self):
        client = self.client()
        calls = [0]

        def urlopen(_request, timeout):
            calls[0] += 1
            raise urllib.error.HTTPError('https://example.invalid', 429, 'limited', {}, None)

        with patch.object(google_sheets_ledger.urllib.request, 'urlopen', side_effect=urlopen), \
             patch.object(google_sheets_ledger.time, 'sleep'), \
             patch.object(google_sheets_ledger.random, 'uniform', return_value=0):
            with self.assertRaisesRegex(RuntimeError, 'HTTP 429'):
                client.request('POST', ':batchUpdate', {'requests': []})

        self.assertEqual(4, calls[0])


if __name__ == '__main__':
    unittest.main()
