#!/usr/bin/env python3
"""Tests for tools/prepush_research_gate.py (stdlib unittest, no network).

Each test builds a throwaway git repository with a `main` branch and a
feature branch, points the gate's ROOT at it, and injects the GitHub lookups
(`pr_fn`, `ready_fn`) instead of calling the API.
"""

import contextlib
import hashlib
import io
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import prepush_research_gate as gate  # noqa: E402

EVAL_PY = "def eval_point(E, G, Q):\n    return 0\n"
PY_TESTS = "def test_roundtrip():\n    assert True\n"
RS_TESTS = "#[cfg(test)]\nmod t {\n    #[test]\n    fn sbox_bijective() {}\n}\n"
EARLY = "2026-12-01T00:00:00+00:00"
READY = "2026-12-03T00:00:00+00:00"
LATE = "2026-12-05T00:00:00+00:00"


class Repo:
    def __init__(self, tmp):
        self.dir = Path(tmp)
        self.git("init", "-q", "-b", "main")
        self.write("README", "x\n")
        self.commit("base", EARLY)
        self.git("checkout", "-q", "-b", "feature")

    def git(self, *a, env=None):
        e = dict(os.environ, GIT_AUTHOR_NAME="t", GIT_AUTHOR_EMAIL="t@e",
                 GIT_COMMITTER_NAME="t", GIT_COMMITTER_EMAIL="t@e")
        e.update(env or {})
        r = subprocess.run(["git", *a], cwd=self.dir, env=e, capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
        return r.stdout

    def write(self, rel, text):
        p = self.dir / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text)

    def commit(self, msg, when):
        self.git("add", "-A")
        self.git("commit", "-q", "-m", msg,
                 env={"GIT_AUTHOR_DATE": when, "GIT_COMMITTER_DATE": when})

    def rev(self, ref="HEAD"):
        return self.git("rev-parse", ref).strip()

    def claim(self, cid, scope, proofs, statement="A statement."):
        self.write(f"pcc/claims/{cid}.json", json.dumps({
            "id": cid, "kind": "statement", "scope": scope,
            "statement": statement, "proofs": proofs}))


def pin(path, text):
    return {"kind": "attestation",
            "subject": {"path": path, "sha256": hashlib.sha256(text.encode()).hexdigest()}}


class GateTest(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.repo = Repo(self._tmp.name)
        self._root = gate.ROOT
        gate.ROOT = self.repo.dir
        self.addCleanup(setattr, gate, "ROOT", self._root)
        self._standing = gate.standing
        gate.standing = lambda cid: "unverified"
        self.addCleanup(setattr, gate, "standing", self._standing)

    def gate(self, pr=None, ready=None, head=None):
        out = io.StringIO()
        code = 0
        with contextlib.redirect_stdout(out):
            try:
                code = gate.main(["--base", "main", "--skip-parity"],
                                 pr_fn=pr or (lambda: None), ready_fn=ready,
                                 ready_head_fn=head or (lambda repo, n, ready: None))
            except SystemExit as e:
                code = e.code
        return code, out.getvalue()

    def assertBlocked(self, res, fragment):
        code, out = res
        self.assertEqual(code, 2, out)
        self.assertIn("STATUS: BLOCKED", out)
        self.assertIn(fragment, out)

    def assertOk(self, res):
        code, out = res
        self.assertEqual(code, 0, out)
        self.assertIn("STATUS: OK", out)

    # ---- evidence binding ------------------------------------------------
    def test_eval_point_claim_passes(self):
        r = self.repo
        r.write("tests/ev.py", EVAL_PY)
        r.claim("PCC-1", "curve toy", [pin("tests/ev.py", EVAL_PY)],
                statement="A curve claim.")
        r.commit("c", EARLY)
        self.assertOk(self.gate())

    def test_eval_point_claim_without_evaluator_fails(self):
        r = self.repo
        r.write("tests/ev.py", PY_TESTS)
        r.claim("PCC-1", "curve toy", [pin("tests/ev.py", PY_TESTS)])
        r.commit("c", EARLY)
        self.assertBlocked(self.gate(), "PCC-1 has no committed eval_point(E, G, Q) test script")

    def test_non_ecdlp_python_passes(self):
        r = self.repo
        r.write("tests/t.py", PY_TESTS)
        r.claim("PCC-2", "domain: non-ecdlp; evaluator: roundtrip",
                [pin("tests/t.py", PY_TESTS)], statement="Cipher round-trips.")
        r.commit("c", EARLY)
        self.assertOk(self.gate())

    def test_non_ecdlp_rust_passes(self):
        r = self.repo
        r.write("src/s.rs", RS_TESTS)
        r.claim("PCC-2", "domain: non-ecdlp; evaluator: sbox_bijective",
                [pin("src/s.rs", RS_TESTS)])
        r.commit("c", EARLY)
        self.assertOk(self.gate())

    def test_non_ecdlp_missing_evaluator_fails(self):
        r = self.repo
        r.write("tests/t.py", PY_TESTS)
        r.claim("PCC-2", "domain: non-ecdlp", [pin("tests/t.py", PY_TESTS)])
        r.commit("c", EARLY)
        self.assertBlocked(self.gate(), "evidence: PCC-2 is non-ecdlp but cites no evaluator test")

    def test_named_test_absent_fails(self):
        r = self.repo
        r.write("tests/t.py", PY_TESTS)
        r.claim("PCC-2", "domain: non-ecdlp; evaluator: nope", [pin("tests/t.py", PY_TESTS)])
        r.commit("c", EARLY)
        self.assertBlocked(self.gate(), "names test nope not found in tests/t.py")

    def test_rust_fn_without_test_attribute_fails(self):
        r = self.repo
        src = "fn helper() {}\n#[test]\nfn other() {}\n"
        r.write("src/s.rs", src)
        r.claim("PCC-2", "domain: non-ecdlp; evaluator: helper", [pin("src/s.rs", src)])
        r.commit("c", EARLY)
        self.assertBlocked(self.gate(), "names test helper not found in src/s.rs")

    def test_sha_pin_mismatch_fails(self):
        r = self.repo
        r.write("tests/t.py", PY_TESTS)
        r.claim("PCC-2", "domain: non-ecdlp; evaluator: roundtrip",
                [pin("tests/t.py", PY_TESTS + "# changed\n")])
        r.commit("c", EARLY)
        self.assertBlocked(self.gate(), "PCC-2 pin mismatch for tests/t.py")

    def test_missing_file_fails(self):
        r = self.repo
        r.claim("PCC-2", "domain: non-ecdlp; evaluator: roundtrip", [pin("tests/gone.py", PY_TESTS)])
        r.commit("c", EARLY)
        self.assertBlocked(self.gate(), "tests/gone.py, which is not a committed file")

    def test_marker_with_curve_word_fails(self):
        r = self.repo
        r.write("tests/t.py", PY_TESTS)
        r.claim("PCC-2", "domain: non-ecdlp; evaluator: roundtrip",
                [pin("tests/t.py", PY_TESTS)], statement="Holds on the Curve25519 map.")
        r.commit("c", EARLY)
        # "Curve25519" is not a whole-word match; a plain "curve" is.
        self.assertOk(self.gate())
        r.claim("PCC-2", "domain: non-ecdlp; evaluator: roundtrip",
                [pin("tests/t.py", PY_TESTS)], statement="Holds on an elliptic Curve.")
        r.commit("c2", EARLY)
        self.assertBlocked(self.gate(), "evidence: PCC-2 declares non-ecdlp but mentions curve")

    # ---- debt cap --------------------------------------------------------
    def test_debt_cap_over_two_fails(self):
        r = self.repo
        r.write("tests/ev.py", EVAL_PY)
        for i in range(3):
            r.claim(f"PCC-{i}", "curve toy", [pin("tests/ev.py", EVAL_PY)])
        r.commit("c", EARLY)
        self.assertBlocked(self.gate(), "debt: 3 unverified PCC claims touched (>2)")

    def test_debt_cap_two_passes(self):
        r = self.repo
        r.write("tests/ev.py", EVAL_PY)
        for i in range(2):
            r.claim(f"PCC-{i}", "curve toy", [pin("tests/ev.py", EVAL_PY)])
        r.commit("c", EARLY)
        self.assertOk(self.gate())

    # ---- non-draft freeze ------------------------------------------------
    PR = staticmethod(lambda: {"draft": False, "number": 7, "repo": "o/r"})

    def test_md_added_before_ready_passes(self):
        self.repo.write("docs/a.md", "a\n")
        self.repo.commit("doc", EARLY)
        self.assertOk(self.gate(self.PR, lambda repo, n: READY))

    def test_md_added_after_ready_fails(self):
        self.repo.write("docs/a.md", "a\n")
        self.repo.commit("doc", LATE)
        self.assertBlocked(self.gate(self.PR, lambda repo, n: READY),
                           "non-draft freeze: .md files added after ready for review")

    def test_md_before_and_after_only_late_counts(self):
        self.repo.write("docs/early.md", "a\n")
        self.repo.commit("early", EARLY)
        self.repo.write("docs/late.md", "b\n")
        self.repo.commit("late", LATE)
        code, out = self.gate(self.PR, lambda repo, n: READY)
        self.assertEqual(code, 2)
        self.assertIn("docs/late.md", out)
        self.assertNotIn("docs/early.md", out)

    def test_unverified_claim_after_ready_fails(self):
        r = self.repo
        r.write("tests/ev.py", EVAL_PY)
        r.claim("PCC-1", "curve toy", [pin("tests/ev.py", EVAL_PY)])
        r.commit("c", LATE)
        self.assertBlocked(self.gate(self.PR, lambda repo, n: READY),
                           "new unverified PCC claims after ready for review: PCC-1")

    def test_draft_pr_has_no_freeze(self):
        self.repo.write("docs/a.md", "a\n")
        self.repo.commit("doc", LATE)
        self.assertOk(self.gate(lambda: {"draft": True, "number": 7, "repo": "o/r"},
                                lambda repo, n: READY))

    def test_timeline_unavailable_notice_and_no_failure(self):
        self.repo.write("docs/a.md", "a\n")
        self.repo.commit("doc", LATE)

        def boom(repo, n):
            raise RuntimeError("HTTP 403")

        code, out = self.gate(self.PR, boom)
        self.assertEqual(code, 0, out)
        self.assertIn("NOTICE: non-draft freeze check skipped", out)
        self.assertIn("HTTP 403", out)
        self.assertIn("STATUS: OK", out)

    def test_timeline_unavailable_still_runs_other_checks(self):
        r = self.repo
        r.write("tests/t.py", PY_TESTS)
        r.claim("PCC-2", "domain: non-ecdlp", [pin("tests/t.py", PY_TESTS)])
        r.commit("c", LATE)

        def boom(repo, n):
            raise RuntimeError("down")

        code, out = self.gate(self.PR, boom)
        self.assertEqual(code, 2)
        self.assertIn("NOTICE", out)
        self.assertIn("cites no evaluator test", out)

    # ---- freeze: ancestry rule -------------------------------------------
    def test_rebased_old_files_are_not_late(self):
        r = self.repo
        r.write("docs/old.md", "a\n")
        r.commit("old, date rewritten by a rebase", LATE)
        head = r.rev()
        r.write("docs/new.md", "b\n")
        r.commit("new", LATE)
        code, out = self.gate(self.PR, lambda repo, n: READY, lambda repo, n, t: head)
        self.assertEqual(code, 2, out)
        self.assertIn("docs/new.md", out)
        self.assertNotIn("docs/old.md", out)

    def test_rebased_only_old_files_pass(self):
        r = self.repo
        r.write("docs/old.md", "a\n")
        r.commit("old", LATE)
        head = r.rev()
        self.assertOk(self.gate(self.PR, lambda repo, n: READY, lambda repo, n, t: head))

    def test_wrong_clock_commit_after_ready_is_late(self):
        r = self.repo
        head = r.rev()
        r.write("docs/a.md", "a\n")
        r.commit("authored after ready, clock behind", EARLY)
        self.assertBlocked(self.gate(self.PR, lambda repo, n: READY, lambda repo, n, t: head),
                           "non-draft freeze: .md files added after ready for review")

    def test_unknown_ready_head_falls_back_to_dates(self):
        r = self.repo
        r.write("docs/a.md", "a\n")
        r.commit("late", LATE)
        res = self.gate(self.PR, lambda repo, n: READY, lambda repo, n, t: "0" * 40)
        self.assertBlocked(res, "non-draft freeze: .md files added after ready")
        self.assertIn("NOTICE", res[1])

    # ---- renames ---------------------------------------------------------
    def _move_claim_from_main(self, names):
        r = self.repo
        r.git("checkout", "-q", "main")
        for i, n in enumerate(names):
            r.write(f"docs/{n}.json", json.dumps(
                {"id": n, "scope": "curve toy", "statement": "s", "proofs": []}) + "\n")
        r.commit("old files", EARLY)
        r.git("checkout", "-q", "feature")
        r.git("merge", "-q", "--ff-only", "main")
        for n in names:
            (r.dir / "pcc/claims").mkdir(parents=True, exist_ok=True)
            r.git("mv", f"docs/{n}.json", f"pcc/claims/{n}.json")
        r.commit("move into claims", EARLY)

    def test_renamed_claim_is_evidence_checked(self):
        self._move_claim_from_main(["PCC-R1"])
        self.assertBlocked(self.gate(), "PCC-R1 has no committed eval_point(E, G, Q) test script")

    def test_renamed_claims_count_toward_debt_cap(self):
        r = self.repo
        r.write("tests/ev.py", EVAL_PY)
        r.git("checkout", "-q", "main")
        r.write("tests/ev.py", EVAL_PY)
        names = ["PCC-R1", "PCC-R2", "PCC-R3"]
        for n in names:
            r.claim(n, "curve toy", [pin("tests/ev.py", EVAL_PY)])
            (r.dir / f"pcc/claims/{n}.json").rename(r.dir / f"docs-{n}.json")
        r.commit("old files", EARLY)
        r.git("checkout", "-q", "feature")
        r.git("merge", "-q", "--ff-only", "main")
        for n in names:
            (r.dir / "pcc/claims").mkdir(parents=True, exist_ok=True)
            r.git("mv", f"docs-{n}.json", f"pcc/claims/{n}.json")
        r.commit("move", EARLY)
        self.assertBlocked(self.gate(), "debt: 3 unverified PCC claims touched (>2)")

    # ---- malformed claim files -------------------------------------------
    def _raw_claim(self, text):
        self.repo.write("pcc/claims/PCC-M.json", text)
        self.repo.commit("c", EARLY)
        return self.gate()

    def test_claim_top_level_list_blocked(self):
        self.assertBlocked(self._raw_claim("[]"), "PCC-M claim file is unreadable")

    def test_claim_top_level_string_blocked(self):
        self.assertBlocked(self._raw_claim('"x"'), "PCC-M claim file is unreadable")

    def test_claim_proofs_string_blocked(self):
        self.assertBlocked(self._raw_claim('{"scope": "curve", "proofs": "abc"}'),
                           "PCC-M claim file is unreadable")

    def test_claim_proof_entry_number_blocked(self):
        self.assertBlocked(self._raw_claim('{"scope": "curve", "proofs": [3]}'),
                           "PCC-M claim file is unreadable")

    def test_claim_subject_not_object_blocked(self):
        self.assertBlocked(self._raw_claim('{"scope": "curve", "proofs": [{"subject": "p"}]}'),
                           "PCC-M claim file is unreadable")

    # ---- Rust test matching ----------------------------------------------
    def rs(self, src, name="name"):
        self.repo.write("src/x.rs", src)
        return gate.defines_test("src/x.rs", name)

    def test_rust_stacked_attributes_with_semicolon_string(self):
        self.assertTrue(self.rs('#[test]\n#[ignore = "x; y"]\nfn name() {}\n'))
        self.assertTrue(self.rs('#[ignore = "x; {y}"]\n#[test]\nfn name() {}\n'))

    def test_rust_commented_test_not_found(self):
        self.assertFalse(self.rs("// #[test] fn name() {}\n"))
        self.assertFalse(self.rs("/* #[test]\nfn name() {} */\n"))
        self.assertFalse(self.rs('const S: &str = "#[test] fn name() {}";\n'))
        self.assertFalse(self.rs('const S: &str = r#"#[test] fn name() {}"#;\n'))

    def test_rust_test_attribute_must_be_adjacent(self):
        self.assertFalse(self.rs("#[test]\nfn other() {}\nfn name() {}\n"))
        self.assertFalse(self.rs("#[tokio::test]\nfn name() {}\n"))

    def test_rust_name_prefix_not_matched(self):
        self.assertFalse(self.rs("#[test]\nfn name_two() {}\n"))

    def test_rust_test_in_cfg_test_mod(self):
        self.assertTrue(self.rs("#[cfg(test)]\nmod t {\n    #[test]\n    fn name() {}\n}\n"))

    # ---- Python evaluator name forms -------------------------------------
    def py(self, src, name="name"):
        self.repo.write("t.py", src)
        return gate.defines_test("t.py", name)

    def test_python_bare_and_prefixed_names(self):
        self.assertTrue(self.py("def name():\n    pass\n"))
        self.assertTrue(self.py("def test_name():\n    pass\n"))
        self.assertFalse(self.py("def other():\n    pass\n"))

    # ---- symlinks --------------------------------------------------------
    def _sym_claim(self, pinpath, text=PY_TESTS):
        r = self.repo
        r.claim("PCC-S", "domain: non-ecdlp; evaluator: roundtrip", [pin(pinpath, text)])
        r.commit("c", EARLY)
        return self.gate()

    MSG = "PCC-S cites {}, which is a symlink or leaves the repository"

    def test_symlink_inside_repo_rejected(self):
        r = self.repo
        r.write("tests/real.py", PY_TESTS)
        os.symlink("real.py", r.dir / "tests/link.py")
        self.assertBlocked(self._sym_claim("tests/link.py"), self.MSG.format("tests/link.py"))

    def test_symlink_outside_repo_rejected(self):
        r = self.repo
        outside = Path(self._tmp.name).parent / "outside_gate_test.py"
        outside.write_text(PY_TESTS)
        self.addCleanup(outside.unlink)
        (r.dir / "tests").mkdir()
        os.symlink(outside, r.dir / "tests/link.py")
        self.assertBlocked(self._sym_claim("tests/link.py"), self.MSG.format("tests/link.py"))

    def test_dotdot_path_rejected(self):
        r = self.repo
        r.write("tests/t.py", PY_TESTS)
        p = "tests/../tests/t.py"
        self.assertBlocked(self._sym_claim(p), self.MSG.format(p))

    def test_symlinked_directory_rejected(self):
        r = self.repo
        r.write("real/t.py", PY_TESTS)
        os.symlink("real", r.dir / "linkdir")
        self.assertBlocked(self._sym_claim("linkdir/t.py"), self.MSG.format("linkdir/t.py"))

    # ---- all reasons -----------------------------------------------------
    def test_all_reasons_reported(self):
        r = self.repo
        r.write("tests/a.py", PY_TESTS)
        r.write("tests/b.py", PY_TESTS)
        r.claim("PCC-2", "domain: non-ecdlp; evaluator: roundtrip",
                [pin("tests/a.py", PY_TESTS + "#x\n"), pin("tests/b.py", PY_TESTS + "#y\n")])
        r.commit("c", EARLY)
        code, out = self.gate()
        self.assertEqual(code, 2)
        self.assertIn("evidence: PCC-2 pin mismatch for tests/a.py", out)
        self.assertIn("; evidence: PCC-2 pin mismatch for tests/b.py", out)


if __name__ == "__main__":
    unittest.main()
