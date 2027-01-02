"""Non-sensitive fixture tests for atomic DC triplet publication and recovery."""
import hashlib
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from python.e72.storage import publication_transaction as tx, promotion, publisher
from python.e72.storage.promotion import PromotionError


class PublicationTransactionTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(dir=os.environ["TMPDIR"])
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name).resolve(strict=True)
        self.base.chmod(0o750)
        self.scratch, self.decode, self.data, self.history = [self.base / n for n in ("scratch", "decode", "data", "history")]
        self.run_dir = self.scratch / "run12345" / "g1"
        self.run_dir.mkdir(parents=True, mode=0o750)
        for d in (self.decode, self.data, self.history):
            d.mkdir(mode=0o750)
        self.config = patch.multiple(tx.config, SCRATCH_DIR=self.scratch, DECODE_DIR=self.decode, DATA_DIR=self.data)
        self.config.start()
        self.addCleanup(self.config.stop)
        self.doc = {"component": "bcin", "candidate": {"run": 12345, "particle": "pi-", "generation": "g1"}, "dc_group": []}
        for comp, body in (("bcin", b"in fixture"), ("bcout", b"out fixture"), ("d5", b"d5 fixture")):
            path = self.run_dir / f"{comp}.root"
            path.write_bytes(body)
            path.chmod(0o640)
            conf = self.run_dir / f"{comp}.conf"
            yaml = self.run_dir / f"{comp}.yaml"
            conf.write_text(f"fixture {comp} conf\n", encoding="utf-8")
            yaml.write_text(f"fixture {comp} yaml\n", encoding="utf-8")
            conf.chmod(0o640)
            yaml.chmod(0o640)
            self.doc["dc_group"].append({"component": comp, "run": 12345, "particle": "pi-", "generation": "g1", "qa": {"passed": True}, "root_path": str(path), "root_sha256": hashlib.sha256(body).hexdigest(), "artifacts": {"conf": {"path": str(conf), "sha256": hashlib.sha256(conf.read_bytes()).hexdigest()}, "yaml": {"path": str(yaml), "sha256": hashlib.sha256(yaml.read_bytes()).hexdigest()}}})

    def test_slack_beam_rejects_content_mismatch_and_revoke_before_switch(self):
        import json
        from python.e72.provenance.history import append_event
        from common.lib import calib_approval as qa, qa_session

        pins = self.doc["slack_subjects"] = {}
        for member in self.doc["dc_group"]:
            lane = member["component"]
            folder = self.base / "calib/run12345/lanes" / lane
            folder.mkdir(mode=0o750, parents=True)
            reviewed = folder / "reviewed.root"
            reviewed.write_bytes(Path(member["root_path"]).read_bytes())
            reviewed.chmod(0o640)
            identity = qa_session.input_identity(reviewed)
            subject = {"suffix": "Pi", "decodes": [{"key": lane, "path": str(reviewed), "token": identity["token"]}],
                       "qa_manifests": [{"required": True, "final": True, "checks_ok": True,
                                         "input_token": identity["token"], "input_identity": identity}]}
            pins[lane] = qa.subject_sha(subject)
            state = {"status": "approved", "approval": {"subject": subject, "subject_sha": pins[lane],
                                                       "via": "slack", "user_id": "fixture"}}
            path = folder / "calib_dispatch_state.json"
            path.write_text(json.dumps(state), encoding="utf-8")
            path.chmod(0o640)

        def revoke(point):
            if point == "prepared":
                path.write_text(json.dumps({"status": "awaiting_final_approval"}), encoding="utf-8")

        with patch.object(tx.config, "OUTPUT_DIR", self.base), \
             patch.object(qa, "build_subject", side_effect=lambda run, st: st["approval"]["subject"]):
            promotion.verify_slack_beam(self.doc)
            original = member["root_sha256"]
            member["root_sha256"] = "0" * 64
            with self.assertRaisesRegex(PromotionError, "reviewed ROOT differs"):
                promotion.verify_slack_beam(self.doc)
            member["root_sha256"] = original
            with self.assertRaisesRegex(PromotionError, "not approved"):
                tx.publish_group(self.doc, self.history, failpoint=revoke)
            self.assertFalse((self.data / "run12345_DC_Pi.current").is_symlink())
            with self.assertRaisesRegex(PromotionError, "not approved"):
                promotion.verify_slack_beam(self.doc, adopted=True)
            path.write_text(json.dumps(state), encoding="utf-8")
            self.doc["candidate"].update(input_sha256="a" * 64, conf_sha256="b" * 64,
                                         param_sha256="c" * 64, binary_sha256="d" * 64)
            result = tx.publish_group(self.doc, self.history)
            event = {"run": 12345, "component": "bcin", "candidate_digest": result["transaction"]}
            append_event(self.history, dict(event, kind="human_approval", decision="approve"))
            append_event(self.history, dict(event, kind="promotion", status="success",
                                            transaction=result["transaction"], current_path=result["current_path"]))
            self.run_dir.rename(self.scratch / "offline")
            with patch.object(qa, "build_subject", side_effect=AssertionError("scratch reopened")):
                resolved = promotion.resolve_beam(self.doc, self.history)
                self.assertEqual(resolved["transaction"], result["transaction"])
                journal = self.base / "calib/run12345/approval_journal.jsonl"
                decision = dict(event="approve", event_id="qa1", lane=lane, via="slack", user_id="fixture",
                                subject_sha=pins[lane], suffix="Pi", at="2026-12-01T00:00:00Z")
                journal.write_text(json.dumps(decision) + "\n", encoding="utf-8")
                for status in ("running", "stopped", qa.STATUS_AWAITING):
                    path.write_text(json.dumps(dict(status=status, last_approval_event=decision)), encoding="utf-8")
                    self.assertEqual(promotion.resolve_beam(self.doc, self.history)["transaction"], result["transaction"])
                with journal.open("a", encoding="utf-8") as stream:
                    stream.write(json.dumps(dict(decision, event="revoke", event_id="qa2")) + "\n")
                with self.assertRaisesRegex(PromotionError, "not approved in journal"):
                    promotion.resolve_beam(self.doc, self.history)
                revoke("prepared")
                with self.assertRaisesRegex(PromotionError, "not approved"):
                    promotion.resolve_beam(self.doc, self.history)

    def test_qa_particle_names_choose_the_same_link_as_param_suffixes(self):
        for suffix, names in (("K", ("K", "K-", "k", "k-", "kaon")),
                              ("Pi", ("Pi", "Pi-", "pi", "pi-", "pion"))):
            for name in names:
                with self.subTest(name=name):
                    link = tx.beam_current_path(12345, name)
                    self.assertEqual(link.name, f"run12345_DC_{suffix}.current")

    def test_particle_switch_and_retry_preserve_other_particle_and_legacy(self):
        legacy = self.data / "run12345_DC.current"
        legacy.symlink_to("unmanaged")
        pi = tx.publish_group(self.doc, self.history)
        kaon = dict(self.doc, candidate=dict(self.doc["candidate"], particle="K-"),
                    dc_group=[dict(item, particle="K-") for item in self.doc["dc_group"]])
        with self.assertRaises(PromotionError):
            tx.publish_group(dict(kaon, current_path=pi["current_path"]), self.history)
        k = tx.publish_group(kaon, self.history)
        self.assertNotEqual(pi["generation"], k["generation"])
        self.assertTrue(tx.publish_group(self.doc, self.history)["recovered"])
        for suffix, result in (("Pi", pi), ("K", k)):
            link = self.data / f"run12345_DC_{suffix}.current"
            self.assertEqual(os.readlink(link), result["generation"])
            for name in ("bcin", "bcout", "d5"):
                self.assertTrue((link / f"{name}.root").is_file())
        self.assertEqual(os.readlink(legacy), "unmanaged")

    def test_unknown_particle_cannot_select_a_current_link(self):
        for particle in (None, "", "unknown", "../K", "pi+"):
            with self.subTest(particle=particle), self.assertRaises(PromotionError):
                tx.beam_current_path(12345, particle)

    def test_group_rejects_unrelated_candidate_bindings(self):
        first, second, _ = self.doc["dc_group"]
        for field in ("root_path", "root_sha256", "artifacts"):
            with self.subTest(field=field):
                candidate = {**first, field: second[field]}
                with self.assertRaisesRegex(PromotionError, "differs from selected"):
                    tx.publish_group({**self.doc, "candidate": candidate}, self.history)
        self.assertFalse((self.data / "run12345_DC_Pi.current").is_symlink())

    def test_group_rejects_one_root_for_two_detectors(self):
        first, second, _ = self.doc["dc_group"]
        alias = self.run_dir / "duplicate.root"
        os.link(first["root_path"], alias)
        second.update(root_path=str(alias), root_sha256=first["root_sha256"])
        with self.assertRaisesRegex(PromotionError, "distinct ROOT files"):
            tx.publish_group(self.doc, self.history)
        self.assertFalse((self.data / "run12345_DC_Pi.current").is_symlink())

    def test_retry_preserves_previous_after_switch_and_rejects_wrong_journal(self):
        import json

        previous = self.decode / "run12345" / ".e72-publications" / "prior"
        previous.mkdir(parents=True, mode=0o750)
        current = self.data / "run12345_DC_Pi.current"
        current.symlink_to(previous)
        result = tx.publish_group(self.doc, self.history)
        journal = self.history / "transactions" / (result["transaction"] + ".json")
        committed = json.loads(journal.read_text(encoding="utf-8"))
        self.assertEqual(committed["previous"], str(previous))
        # Simulate death after replacing current but before committing the journal.
        tx._atomic_json(journal, {**committed, "phase": "prepared"})
        for _ in range(2):
            self.assertTrue(tx.publish_group(self.doc, self.history)["recovered"])
            self.assertEqual(json.loads(journal.read_text(encoding="utf-8")), committed)
        invalid = {**committed, "transaction": "unrelated"}
        tx._atomic_json(journal, invalid)
        with self.assertRaises(PromotionError):
            tx.publish_group(self.doc, self.history)
        self.assertEqual(json.loads(journal.read_text(encoding="utf-8")), invalid)
        self.assertEqual(os.readlink(current), result["generation"])

    def test_one_current_switch_and_idempotent_retry(self):
        result = tx.publish_group(self.doc, self.history)
        current = self.data / "run12345_DC_Pi.current"
        self.assertEqual(Path(result["generation"]), Path(os.readlink(current)))
        self.assertEqual({"bcin.root", "bcout.root", "d5.root", "manifest.json", "bcin.conf", "bcout.conf", "d5.conf", "bcin.yaml", "bcout.yaml", "d5.yaml"}, {p.name for p in Path(result["generation"]).iterdir()})
        self.assertEqual(0o640, (Path(result["generation"]) / "bcin.root").stat().st_mode & 0o777)
        retry = tx.publish_group(self.doc, self.history)
        self.assertTrue(retry["recovered"])
        self.assertEqual(result["transaction"], retry["transaction"])

    def test_pre_switch_failure_keeps_old_current(self):
        old = self.decode / "run12345" / ".e72-publications" / "old-generation"
        old.mkdir(mode=0o750, parents=True)
        current = self.data / "run12345_DC_Pi.current"
        current.symlink_to(old)
        def fail(point):
            if point == "staged_bcout":
                raise OSError("fixture failure")
        with self.assertRaises(OSError):
            tx.publish_group(self.doc, self.history, failpoint=fail)
        self.assertEqual(old, Path(os.readlink(current)))

    def test_retry_reuses_prepared_generation_after_interruption(self):
        def interrupt(point):
            if point == "prepared":
                raise RuntimeError("fixture interruption")
        with self.assertRaises(RuntimeError):
            tx.publish_group(self.doc, self.history, failpoint=interrupt)
        generation = next((self.decode / "run12345" / ".e72-publications").iterdir())
        inode = (generation / "bcin.root").stat().st_ino
        result = tx.publish_group(self.doc, self.history)
        self.assertTrue(result["published"])
        self.assertEqual(inode, (generation / "bcin.root").stat().st_ino)
        self.assertEqual(generation, Path(os.readlink(self.data / "run12345_DC_Pi.current")))

    def test_failure_after_current_switch_rolls_back(self):
        old = self.decode / "run12345" / ".e72-publications" / "old-generation"
        old.mkdir(mode=0o750, parents=True)
        current = self.data / "run12345_DC_Pi.current"
        current.symlink_to(old)
        def fail(point):
            if point == "switched":
                raise OSError("fixture failure after switch")
        with self.assertRaises(OSError):
            tx.publish_group(self.doc, self.history, failpoint=fail)
        self.assertEqual(old, Path(os.readlink(current)))

    def test_publisher_routes_beam_cli_contract_to_one_current(self):
        member = self.doc["dc_group"][0]
        record = {"run": 12345, "particle": "pi-", "generation": "g1", "input_sha256": "a" * 64,
                  "conf_sha256": member["artifacts"]["conf"]["sha256"], "param_sha256": "c" * 64, "binary_sha256": "d" * 64,
                  "root_path": member["root_path"], "root_sha256": member["root_sha256"], "artifacts": member["artifacts"], "qa": {"passed": True},
                  "machine_check": True, "coverage": {"expected": 1, "segments": [{"skip": 0, "max_loop": 1,
                  "processed": 1, "saved": 1, "split_ok": True}], "merge": {"ok": True},
                  "root": {"checked": True, "healthy": True}}}
        document = {"schema": 1, "dry_run": True, "component": "bcin", "candidate": record,
                    "adopted": dict(record), "dc_group": self.doc["dc_group"],
                    "formal_root_path": str(self.decode / "run12345" / "result.root"),
                    "dependencies": {"nodes": {"target": {"depends_on": []}}, "changes": [],
                                     "decisions": {}, "component_nodes": {"bcin": ["target"]}}}
        for item in document["dc_group"]:
            item.update(coverage=record["coverage"], input_sha256=record["input_sha256"])
        import json
        from python.e72.provenance.history import read_events

        evidence = self.base / "evidence.json"
        args = [str(evidence), "--history-dir", str(self.history)]
        approve = args + ["--record-approval", "approve", "--reviewer", "fixture",
                          "--decision-record", "fixture-review"]
        wrong = {**document, "candidate": {**record, "root_sha256": "0" * 64}}
        evidence.write_text(json.dumps(wrong), encoding="utf-8")
        evidence.chmod(0o640)
        self.assertEqual(promotion.main(approve), 2)
        self.assertEqual(read_events(self.history), [])
        evidence.write_text(json.dumps(document), encoding="utf-8")
        self.assertEqual(promotion.main(approve), 0)
        decision, = read_events(self.history)
        self.assertEqual(decision["candidate_digest"], promotion.evidence_digest(document))
        self.assertEqual(decision["decision"], "approve")
        with patch.object(publisher, "_root_healthy", return_value=True):
            self.assertEqual(promotion.main(args + ["--publish"]), 0)
        current = self.data / "run12345_DC_Pi.current"
        self.assertTrue(current.is_symlink())
        for item in document["dc_group"]:
            root = current / (item["component"] + ".root")
            self.assertEqual(hashlib.sha256(root.read_bytes()).hexdigest(), item["root_sha256"])
        # Formal readers must not need the original scratch tree after publication.
        self.run_dir.rename(self.scratch / "offline")
        before = read_events(self.history)
        self.assertEqual(promotion.main(args + ["--resolve-beam"]), 0)
        pinned = promotion.resolve_beam(document, self.history)
        self.assertEqual(set(pinned["roots"]), {"bcin", "bcout", "d5"})
        for path in pinned["roots"].values():
            self.assertEqual(Path(path).parent, current.resolve())
        from calibration.scripts import dst_create_runlist as dst
        mode = dst.MODES["tpchit_bcout"]
        for particle, runs, files in (("K", [12345], [evidence]), ("Pi", [12346], [evidence]),
                                      ("Pi", [12345], []), ("Pi", [12345, 12346], [evidence, evidence])):
            with self.subTest(particle=particle, runs=runs), self.assertRaises(ValueError):
                dst.bind_beam_inputs(mode, runs, files, self.history, particle)
        bound = dst.bind_beam_inputs(mode, [12345], [evidence], self.history, "Pi")
        self.assertNotIn("beam_roots", mode)
        tpc = self.data / "run12345_TPC.root"
        tpc.write_bytes(b"fixture")
        tpc.chmod(0o640)
        legacy = self.data / "run12345_BcOut.root"
        legacy.symlink_to(tpc)
        inputs = dst.pin_dst_inputs(12345, bound, self.scratch)
        self.assertEqual((inputs / legacy.name).readlink(), Path(pinned["roots"]["bcout"]))
        self.assertEqual((inputs / tpc.name).readlink(), tpc.resolve())
        self.assertEqual(legacy.readlink(), tpc)
        with self.assertRaises(ValueError):
            dst.dst_input_path(12345, mode, "BcOut")
        from python.e72 import decode_policy as policy
        conf = self.base / "dst.conf"
        conf.write_text(f"DCGEO: {dst.beam_geometry(12345, bound)}\n", encoding="utf-8")
        conf.chmod(0o640)
        entry = {"dstin": mode["dstin"], "dstin_root": str(inputs)}
        def verify(row):
            policy._check_beam_dst(row, {}, mode["bin"], conf, self.scratch / "out.root", 12345, self.base)
        verify(entry)
        for changed in (dict(entry, dstin_root=str(self.data)), dict(entry, dstin=["TPC"]),
                        dict(entry, dstin=list(reversed(mode["dstin"])))):
            with self.assertRaises(policy.PolicyError):
                verify(changed)
        companion = inputs / tpc.name
        other = self.data / "run12346_TPC.root"
        other.write_bytes(b"different run")
        other.chmod(0o640)
        companion.unlink()
        companion.symlink_to(other.resolve())
        with self.assertRaisesRegex(policy.PolicyError, "wrong DST companion input"):
            verify(entry)
        companion.unlink()
        companion.symlink_to(tpc.resolve())
        verify(entry)
        selected = inputs / legacy.name
        selected.unlink()
        selected.symlink_to(legacy)
        with self.assertRaises(policy.PolicyError):
            verify(entry)
        selected.unlink()
        selected.symlink_to(Path(pinned["roots"]["bcout"]).resolve())
        verify(entry)
        self.assertEqual(read_events(self.history), before)
        with patch.object(tx, "_safe_current", side_effect=[current.resolve(), None]):
            self.assertEqual(promotion.main(args + ["--resolve-beam"]), 2)
        artifact = current.resolve() / "d5.yaml"
        original = artifact.read_bytes()
        artifact.write_bytes(b"modified")
        self.assertEqual(promotion.main(args + ["--resolve-beam"]), 2)
        artifact.write_bytes(original)
        reject = ["reject" if word == "approve" else word for word in approve]
        self.assertEqual(promotion.main(reject), 0)
        self.assertEqual(promotion.main(args + ["--resolve-beam"]), 2)

    def test_group_identity_and_member_digest_are_enforced(self):
        self.doc["dc_group"][2]["particle"] = "K-"
        with self.assertRaises(PromotionError):
            tx.publish_group(self.doc, self.history)
        self.doc["dc_group"][2]["particle"] = "pi-"
        self.doc["dc_group"][1]["root_sha256"] = "0" * 64
        with self.assertRaises(PromotionError):
            tx.publish_group(self.doc, self.history)


if __name__ == "__main__":
    unittest.main()
