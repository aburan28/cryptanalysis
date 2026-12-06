#!/usr/bin/env python3
"""Tests for tools/pcc/ledger_rebase.py. Run: python3 tools/pcc/test_ledger_rebase.py

Each test builds a throwaway git repo in a temporary directory with a synthetic
ledger made through pcc.append_entry (fixed timestamps); the real ledger is never read.
"""

from __future__ import annotations

import copy
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pcc  # noqa: E402

TOOL = HERE / "ledger_rebase.py"
_clock = [0]


def fixed_now() -> str:
    _clock[0] += 1
    n = _clock[0]
    return f"2026-11-25T{(n // 3600) % 24:02d}:{(n // 60) % 60:02d}:{n % 60:02d}Z"


pcc.utcnow = fixed_now


def claim_body(name: str, variant: str = "a") -> dict:
    return {"claim_id": f"PCC-TEST-{name}", "claim_sha256": pcc.sha256_obj([name, variant]),
            "path": f"pcc/claims/PCC-TEST-{name}.json"}


def note_body(name: str) -> dict:
    return {"action": "note", "claim_id": f"PCC-TEST-{name}", "reason": "synthetic"}


def build(path: Path, specs: list[tuple[str, dict]]) -> None:
    for typ, body in specs:
        pcc.append_entry(path, typ, body)


def claims(prefix: str, n: int) -> list[tuple[str, dict]]:
    return [("claim", claim_body(f"{prefix}{i}")) for i in range(n)]


def sh(cwd: Path, *a: str) -> None:
    subprocess.run(["git", "-C", str(cwd), *a], check=True, capture_output=True)


def load(path: Path) -> list[dict]:
    return pcc.read_ledger(path)


class Base(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name) / "repo"
        (self.root / "pcc").mkdir(parents=True)
        self.ledger = self.root / pcc.LEDGER_PATH
        self.scratch = Path(self.tmp.name) / "scratch"
        self.scratch.mkdir()
        sh(self.root, "init", "-q")
        sh(self.root, "config", "user.email", "t@example.invalid")
        sh(self.root, "config", "user.name", "t")
        self.base_n = 0

    def make_base(self) -> Path:
        p = self.scratch / "base.jsonl"
        build(p, [("genesis", {"repo": "t", "commit": "0", "contract": "c"}), ("claim", claim_body("b1")),
                  ("note", note_body("b2")), ("claim", claim_body("b3")), ("claim", claim_body("b4"))])
        return p

    def copy_of(self, src: Path, name: str) -> Path:
        dst = self.scratch / name
        dst.write_bytes(src.read_bytes())
        return dst

    def set_main(self, path: Path) -> None:
        """Commit `path` as the ledger and point origin/main at that commit."""
        self.ledger.write_bytes(path.read_bytes())
        sh(self.root, "add", "-A")
        sh(self.root, "commit", "-q", "-m", "main")
        sh(self.root, "update-ref", "refs/remotes/origin/main", "HEAD")

    def set_work(self, path: Path) -> None:
        self.ledger.write_bytes(path.read_bytes())

    def run_tool(self, *extra: str, onto: str | None = "origin/main"):
        cmd = [sys.executable, str(TOOL), "--repo", str(self.root)]
        if onto:
            cmd += ["--onto", onto]
        r = subprocess.run(cmd + list(extra), capture_output=True, text=True)
        return r

    def assert_valid(self, entries):
        errs: list[str] = []
        pcc.check_chain(entries, errs)
        self.assertEqual(errs, [])

    def forks(self, target_extra: int = 0):
        """main = base + 3; working = main + two fork tails restarting at len(base)."""
        base = self.make_base()
        main = self.copy_of(base, "main.jsonl")
        build(main, claims("m", 3))
        f1, f2 = self.copy_of(base, "f1.jsonl"), self.copy_of(base, "f2.jsonl")
        build(f1, claims("p", 2))
        build(f2, claims("q", 1) + [("note", note_body("q-note"))])
        nb = len(load(base))
        work = self.copy_of(main, "work.jsonl")
        with work.open("a", encoding="utf-8") as f:
            for e in load(f1)[nb:] + load(f2)[nb:]:
                f.write(json.dumps(e, sort_keys=True, separators=(",", ":"), ensure_ascii=False) + "\n")
        target = self.copy_of(main, "target.jsonl")
        if target_extra:
            build(target, claims("t", target_extra))
        return base, main, target, work, load(f1)[nb:] + load(f2)[nb:]


class RebaseTests(Base):
    def test_clean_fast_forward(self):
        base = self.make_base()
        main = self.copy_of(base, "main.jsonl")
        build(main, claims("m", 2))
        branch = self.copy_of(base, "branch.jsonl")
        own = claims("x", 3)
        build(branch, own)
        branch_entries = load(branch)
        self.set_main(main)
        self.set_work(branch)
        self.assertEqual(self.run_tool("--check").returncode, 3)
        r = self.run_tool()
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("own entries to re-chain: 3", r.stdout)
        for _, b in own:
            self.assertIn(b["claim_id"], r.stdout)
        new, tgt = load(self.ledger), load(main)
        self.assertEqual(len(new), len(tgt) + 3)
        self.assert_valid(new)
        errs: list[str] = []
        pcc.check_prefix(tgt, new, errs)
        self.assertEqual(errs, [])
        self.assertEqual(self.ledger.read_bytes()[:main.stat().st_size], main.read_bytes())
        for got, orig in zip(new[len(tgt):], branch_entries[len(load(base)):]):
            self.assertEqual({k: got[k] for k in ("type", "at", "body")}, {k: orig[k] for k in ("type", "at", "body")})
        self.assertEqual(self.run_tool("--check").returncode, 0)

    def test_nov25_concatenated_forks(self):
        _, main, target, work, tails = self.forks()
        self.set_main(target)
        self.set_work(work)
        errs: list[str] = []
        pcc.check_chain(load(work), errs)
        self.assertTrue(errs)  # the shape really breaks `pcc ledger verify`
        self.assertEqual(self.run_tool("--check").returncode, 3)
        r = self.run_tool("--dry-run")
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("concatenated forks", r.stdout)
        self.assertEqual(load(work), load(self.ledger))  # dry run wrote nothing
        r = self.run_tool()
        self.assertEqual(r.returncode, 0, r.stderr)
        new, tgt = load(self.ledger), load(target)
        self.assert_valid(new)
        self.assertEqual(len(new), len(tgt) + len(tails))
        for got, orig in zip(new[len(tgt):], tails):
            self.assertEqual({k: got[k] for k in ("type", "at", "body")}, {k: orig[k] for k in ("type", "at", "body")})
            self.assertNotIn("sig", got)
        self.assertEqual(self.run_tool("--check").returncode, 0)

    def test_forks_with_target_that_moved_on(self):
        _, _, target, work, tails = self.forks(target_extra=2)
        self.set_main(target)
        self.set_work(work)
        r = self.run_tool()
        self.assertEqual(r.returncode, 0, r.stderr)
        new = load(self.ledger)
        self.assert_valid(new)
        self.assertEqual(len(new), len(load(target)) + len(tails))

    def test_sig_is_preserved(self):
        base = self.make_base()
        main = self.copy_of(base, "main.jsonl")
        build(main, claims("m", 1))
        branch = self.copy_of(base, "branch.jsonl")
        pcc.append_entry(branch, "verdict", {"claim_id": "PCC-TEST-b1"}, sig={"key": "k", "sig": "s"})
        self.set_main(main)
        self.set_work(branch)
        self.assertEqual(self.run_tool().returncode, 0)
        self.assertEqual(load(self.ledger)[-1]["sig"], {"key": "k", "sig": "s"})

    def test_idempotent(self):
        _, _, target, work, _ = self.forks()
        self.set_main(target)
        self.set_work(work)
        self.assertEqual(self.run_tool().returncode, 0)
        once = self.ledger.read_bytes()
        r = self.run_tool()
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertEqual(self.ledger.read_bytes(), once)
        self.assertIn("nothing to do", r.stdout)

    def test_check_zero_when_extension(self):
        base = self.make_base()
        branch = self.copy_of(base, "branch.jsonl")
        build(branch, claims("x", 2))
        self.set_main(base)
        self.set_work(branch)
        r = self.run_tool("--check")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertEqual(self.run_tool("--check", onto="origin/nope").returncode, 1)


class RefusalTests(Base):
    def refused(self, *extra: str, reason: str):
        before = self.ledger.read_bytes()
        r = self.run_tool(*extra)
        self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
        self.assertIn("REFUSED", r.stderr)
        self.assertIn(reason, r.stderr)
        self.assertEqual(self.ledger.read_bytes(), before)
        self.assertEqual(self.run_tool("--check").returncode, 1)

    def write_entries(self, name: str, entries: list[dict]) -> Path:
        p = self.scratch / name
        p.write_text("".join(json.dumps(e, sort_keys=True, separators=(",", ":"), ensure_ascii=False) + "\n"
                             for e in entries), encoding="utf-8")
        return p

    def test_edited_body_refused(self):
        base = self.make_base()
        main = self.copy_of(base, "main.jsonl")
        build(main, claims("m", 1))
        branch = self.copy_of(base, "branch.jsonl")
        build(branch, claims("x", 3))
        entries = load(branch)
        entries[-2]["body"]["claim_sha256"] = "0" * 64  # edited, hash left stale
        self.set_main(main)
        self.set_work(self.write_entries("edited.jsonl", entries))
        self.refused(reason="hash does not match its content")

    def test_edited_entry_in_a_fork_tail_refused(self):
        base = self.make_base()
        main = self.copy_of(base, "main.jsonl")
        build(main, claims("m", 2))
        f = self.copy_of(base, "f.jsonl")
        build(f, claims("p", 2))
        entries = load(main) + load(f)[len(load(base)):]
        entries[-1]["body"]["path"] = "elsewhere"
        self.set_main(main)
        self.set_work(self.write_entries("edited-tail.jsonl", entries))
        self.refused(reason="hash does not match its content")

    def test_unknown_schema_refused(self):
        base = self.make_base()
        entries = load(base)
        entries[2]["schema"] = "pcc.ledger-entry/v0"
        self.set_main(base)
        self.set_work(self.write_entries("schema.jsonl", entries))
        self.refused(reason="schema is not")

    def test_duplicate_hash_refused(self):
        _, _, target, work, tails = self.forks()
        entries = load(work)
        entries.append(copy.deepcopy(tails[0]))  # a fork chain's first entry twice
        self.set_main(target)
        self.set_work(self.write_entries("dup.jsonl", entries))
        self.refused(reason="duplicate hash")

    def test_common_prefix_rewrite_refused(self):
        base = self.make_base()
        main = self.copy_of(base, "main.jsonl")
        build(main, claims("m", 2))
        entries = load(main)
        entries[2]["body"]["reason"] = "rewritten"  # a note in the common part
        prev = entries[1]["hash"]
        for e in entries[2:]:  # re-chain so the chain stays valid
            e["prev"] = prev
            e["hash"] = pcc.entry_hash(e)
            prev = e["hash"]
        entries.append({"schema": pcc.LEDGER_SCHEMA, "seq": len(entries), "prev": prev, "type": "claim",
                        "at": "2026-11-26T00:00:00Z", "body": claim_body("own"), "hash": ""})
        entries[-1]["hash"] = pcc.entry_hash(entries[-1])
        self.assert_valid(entries)
        self.set_main(main)
        self.set_work(self.write_entries("rewrite.jsonl", entries))
        self.refused(reason="possible rewrite of target history")

    def test_duplicate_claim_id_different_body_refused(self):
        base = self.make_base()
        main = self.copy_of(base, "main.jsonl")
        build(main, [("claim", claim_body("shared", "a"))])
        branch = self.copy_of(base, "branch.jsonl")
        build(branch, [("claim", claim_body("shared", "b"))])
        self.set_main(main)
        self.set_work(branch)
        self.refused(reason="PCC-TEST-shared exists in the target with a different body")

    def test_duplicate_claim_id_same_body_skipped(self):
        base = self.make_base()
        main = self.copy_of(base, "main.jsonl")
        build(main, [("claim", claim_body("shared"))])
        branch = self.copy_of(base, "branch.jsonl")
        build(branch, [("claim", claim_body("shared")), ("claim", claim_body("own"))])
        self.set_main(main)
        self.set_work(branch)
        r = self.run_tool()
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("skipped: PCC-TEST-shared already in target", r.stdout)
        new = load(self.ledger)
        self.assertEqual(len(new), len(load(main)) + 1)
        self.assertEqual(new[-1]["body"], claim_body("own"))

    def test_same_second_concurrent_notes_are_a_fork_not_a_rewrite(self):
        base = self.make_base()
        main, branch = self.copy_of(base, "main.jsonl"), self.copy_of(base, "branch.jsonl")
        build(main, [("note", note_body("main-side"))])
        build(branch, [("note", note_body("branch-side"))])
        me, be = load(main)[-1], load(branch)[-1]
        self.assertEqual(me["seq"], be["seq"])
        be["at"] = me["at"]  # same second, same type, same seq, different body
        be["hash"] = pcc.entry_hash(be)
        entries = load(branch)[:-1] + [be]
        p = self.scratch / "same-second.jsonl"
        p.write_text("".join(json.dumps(e, sort_keys=True, separators=(",", ":"), ensure_ascii=False) + "\n"
                             for e in entries), encoding="utf-8")
        self.set_main(main)
        self.set_work(p)
        r = self.run_tool()
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        new = load(self.ledger)
        self.assert_valid(new)
        self.assertEqual(len(new), len(load(main)) + 1)
        self.assertEqual(new[-1]["body"], note_body("branch-side"))
        self.assertEqual(new[-2]["body"], note_body("main-side"))

    def test_rechained_note_and_verdict_skipped_by_content(self):
        base = self.make_base()
        branch = self.copy_of(base, "branch.jsonl")  # holds the old copies at the old position
        build(branch, [("note", note_body("n")), ("verdict", {"claim_id": "PCC-TEST-v", "standing": "x"}),
                       ("claim", claim_body("own"))])
        main = self.copy_of(base, "main.jsonl")
        build(main, claims("m", 2))  # main moved on; the copies now sit at a different seq
        for e in load(branch)[len(load(base)):len(load(base)) + 2]:
            pcc.append_entry(main, e["type"], e["body"])
        self.set_main(main)
        self.set_work(branch)
        r = self.run_tool()
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertEqual(r.stdout.count("already in target"), 2, r.stdout)
        new = load(self.ledger)
        self.assert_valid(new)
        self.assertEqual(len(new), len(load(main)) + 1)
        self.assertEqual(new[-1]["body"], claim_body("own"))
        self.assertEqual(sum(1 for e in new if e["type"] == "verdict"), 1)
        self.assertEqual(sum(1 for e in new if e["body"] == note_body("n")), 1)

    def test_broken_target_refused(self):
        base = self.make_base()
        entries = load(base)
        entries[3]["body"]["path"] = "x"
        self.set_main(self.write_entries("badmain.jsonl", entries))
        self.set_work(base)
        self.refused(reason="target ledger is broken")


if __name__ == "__main__":
    unittest.main(verbosity=2)
