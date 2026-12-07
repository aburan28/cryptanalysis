#!/usr/bin/env python3
"""Re-chain a branch's own PCC ledger entries onto the tip of another ref.

Usage: python3 tools/pcc/ledger_rebase.py --onto <ref> [--repo ROOT] [--dry-run] [--check]
  default --onto is origin/main; run it before merging main or pushing a branch
  that appended to pcc/ledger.jsonl. Never resolve a ledger conflict by keeping both sides.
  --dry-run prints the plan and writes nothing; --check only diagnoses.
  Exit codes: 0 ok (valid extension, or rebased), 3 needs a rebase (--check), 1 error.
  Only the branch's own entries get new seq/prev/hash; history the target has is untouched.

The ledger is append-only and hash-chained (AGENTS.md, "Sabotage is assumed").
A text merge that keeps both tails yields several chains restarting at a lower seq
(docs/pcc-ledger-rechain-2026-12-05.md); this tool prevents that. It reuses
tools/pcc/pcc.py (read_ledger_text, check_chain, check_prefix, entry_hash) unchanged.
"""

from __future__ import annotations

import argparse
import copy
import json
import os
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pcc  # noqa: E402

EXIT_OK, EXIT_ERROR, EXIT_REBASE = 0, 1, 3
SEQ_ERR = re.compile(r"^ledger\[(\d+)\]: seq is ")


class RebaseError(Exception):
    """A refusal with an exact reason (exit 1)."""


def git(root: Path, *args: str) -> subprocess.CompletedProcess:
    return subprocess.run(["git", "-C", str(root), *args], capture_output=True, text=True)


def repo_root(arg: str | None) -> Path:
    if arg:
        return Path(arg).resolve()
    r = subprocess.run(["git", "rev-parse", "--show-toplevel"], capture_output=True, text=True)
    if r.returncode != 0:
        raise RebaseError("not inside a git worktree (use --repo)")
    return Path(r.stdout.strip())


def parse(text: str, what: str) -> list[dict]:
    try:
        entries = pcc.read_ledger_text(text)
    except pcc.PccError as exc:
        raise RebaseError(f"{what}: {exc}") from exc
    for i, e in enumerate(entries):
        if not isinstance(e, dict):
            raise RebaseError(f"{what}: ledger[{i}]: entry is not a JSON object")
    return entries


def line(e: dict) -> str:
    return json.dumps(e, sort_keys=True, separators=(",", ":"), ensure_ascii=False) + "\n"


def classify(entries: list[dict], what: str) -> tuple[list[dict], str, list[int]]:
    """Return (flat entries in file order, shape, fork-start file indices).

    shape is "valid chain" or "concatenated forks". Anything else raises.
    """
    errors: list[str] = []
    pcc.check_chain(entries, errors)
    if not errors:
        return entries, "valid chain", []
    m = SEQ_ERR.match(errors[0])
    if not m:
        raise RebaseError(f"{what}: {errors[0]}")
    k = int(m.group(1))
    prefix, tail = entries[:k], entries[k:]
    if k == 0:
        raise RebaseError(f"{what}: {errors[0]}")
    starts: list[int] = []
    chain_prev: dict | None = None
    for off, e in enumerate(tail):
        i = k + off
        if e.get("schema") != pcc.LEDGER_SCHEMA:
            raise RebaseError(f"{what}: ledger[{i}]: schema is not {pcc.LEDGER_SCHEMA}")
        if e.get("hash") != pcc.entry_hash(e):
            raise RebaseError(f"{what}: ledger[{i}]: hash does not match its content (entry edited)")
        if e.get("type") not in {"genesis", "claim", "verdict", "bypass", "note"}:
            raise RebaseError(f"{what}: ledger[{i}]: unknown type {e.get('type')!r}")
        if chain_prev is not None and e.get("seq") == chain_prev["seq"] + 1 and e.get("prev") == chain_prev["hash"]:
            chain_prev = e
            continue
        seq = e.get("seq")
        if not isinstance(seq, int) or isinstance(seq, bool) or not 1 <= seq <= k:
            raise RebaseError(f"{what}: ledger[{i}]: seq is {seq!r}, not a fork restart at 1..{k} "
                              "(entry removed, inserted or reordered)")
        if e.get("prev") != prefix[seq - 1]["hash"]:
            raise RebaseError(f"{what}: ledger[{i}]: prev is not the hash of entry {seq - 1} "
                              "inside the valid prefix (not a fork of this ledger)")
        starts.append(i)
        chain_prev = e
    return entries, "concatenated forks", starts


def check_unique(entries: list[dict], what: str) -> None:
    seen: dict[str, int] = {}
    for i, e in enumerate(entries):
        h = e.get("hash")
        if h in seen:
            raise RebaseError(f"{what}: ledger[{i}]: duplicate hash (same entry as ledger[{seen[h]}])")
        seen[h] = i


def claim_index(entries: list[dict]) -> dict[str, list[dict]]:
    idx: dict[str, list[dict]] = {}
    for e in entries:
        if e.get("type") == "claim" and isinstance(e.get("body"), dict) and "claim_id" in e["body"]:
            idx.setdefault(str(e["body"]["claim_id"]), []).append(e)
    return idx


def content_key(e: dict) -> str:
    """Identity of an entry's content, independent of seq/prev/hash/at."""
    return json.dumps([e.get("type"), e.get("body"), e.get("sig")], sort_keys=True,
                      separators=(",", ":"), ensure_ascii=False)


def plan(target_text: str, work_text: str) -> dict:
    target = parse(target_text, "target ledger")
    errors: list[str] = []
    pcc.check_chain(target, errors)
    if errors:
        raise RebaseError(f"target ledger is broken: {errors[0]}")
    work, shape, starts = classify(parse(work_text, "working ledger"), "working ledger")
    check_unique(work, "working ledger")

    thashes = {e["hash"] for e in target}
    c = 0
    while c < len(work) and c < len(target) and work[c]["hash"] == target[c]["hash"]:
        c += 1
    own_raw = work[c:]
    for off, e in enumerate(own_raw):
        if e["hash"] in thashes:
            raise RebaseError(f"working ledger: ledger[{c + off}]: entry is in the target at another position "
                              "(history reordered); refusing")

    tclaims = claim_index(target)
    tcontent = {content_key(t): i for i, t in enumerate(target)}
    own: list[dict] = []
    skipped: list[str] = []
    seen_own: dict[str, dict] = {}
    for j, e in enumerate(own_raw):
        seq = e["seq"]
        # Duplicate by content, any entry type, anywhere in the target (re-chained copies).
        ti = tcontent.get(content_key(e))
        if ti is not None:
            what = str(e["body"]["claim_id"]) if e["type"] == "claim" and isinstance(e.get("body"), dict) \
                and "claim_id" in e["body"] else f"seq {seq} {e['type']}"
            skipped.append(f"{what} already in target as seq {ti} (same type, body, sig)")
            continue
        # A branch entry at a seq inside the target with a different hash is a concurrent fork
        # (its predecessor chain was already checked); `at` has one-second resolution so equal
        # type and `at` proves nothing. Only an edit in place is suspect: the entry after it
        # is still the target's own copy, unchanged.
        if seq < len(target) and e["hash"] != target[seq]["hash"] and j + 1 < len(own_raw):
            nxt = own_raw[j + 1]
            if nxt["seq"] < len(target) and content_key(nxt) == content_key(target[nxt["seq"]]) \
                    and (e.get("type"), e.get("at")) == (target[seq].get("type"), target[seq].get("at")):
                raise RebaseError(f"working ledger: entry with original seq {seq} is a possible rewrite of "
                                  f"target history (same {e['type']} at {e['at']}, different body or sig, "
                                  "and the entries after it are the target's unchanged)")
        if e.get("type") == "claim" and isinstance(e.get("body"), dict) and "claim_id" in e["body"]:
            cid = str(e["body"]["claim_id"])
            bh = pcc.sha256_obj(e["body"])
            others = tclaims.get(cid, [])
            if others:
                if any(pcc.sha256_obj(o["body"]) == bh for o in others):
                    skipped.append(f"{cid} already in the target with the same body")
                    continue
                raise RebaseError(f"claim id {cid} exists in the target with a different body; refusing")
            if cid in seen_own:
                if pcc.sha256_obj(seen_own[cid]["body"]) == bh:
                    skipped.append(f"{cid} appears twice in the branch with the same body")
                    continue
                raise RebaseError(f"claim id {cid} appears twice in the branch with different bodies; refusing")
            seen_own[cid] = e
        own.append(e)

    new: list[dict] = list(target)
    prev = target[-1]["hash"] if target else "0" * 64
    for e in own:
        n = copy.deepcopy(e)
        n["seq"], n["prev"] = len(new), prev
        n.pop("hash", None)
        n["hash"] = pcc.entry_hash(n)
        if {k for k in set(e) | set(n) if e.get(k) != n.get(k)} - {"seq", "prev", "hash"}:
            raise RebaseError("internal error: a field other than seq/prev/hash changed")
        new.append(n)
        prev = n["hash"]
    errors = []
    pcc.check_chain(new, errors)
    pcc.check_prefix(target, new, errors)
    if errors:
        raise RebaseError(f"re-chained ledger failed verification: {errors[0]}")

    # the text written: the target's own bytes, then the new lines
    out = target_text if target_text.endswith("\n") or not target_text else target_text + "\n"
    out += "".join(line(e) for e in new[len(target):])
    if pcc.read_ledger_text(out) != new:
        raise RebaseError("internal error: written text does not parse back to the planned ledger")

    errors = []
    pcc.check_prefix(target, work, errors)
    extension = shape == "valid chain" and not errors
    return {"target": target, "work": work, "shape": shape, "starts": starts, "common": c, "own": own,
            "skipped": skipped, "new": new, "text": out, "extension": extension}


def describe(p: dict, ref: str) -> list[str]:
    ids = [str(e["body"].get("claim_id", e["type"])) if e["type"] == "claim" else f"({e['type']})"
           for e in p["own"]]
    rows = [f"target {ref}: {len(p['target'])} entries, chain ok",
            f"working ledger: {len(p['work'])} entries, shape: {p['shape']}"]
    if p["shape"] == "concatenated forks":
        rows.append(f"  fork chains start at working-ledger lines {', '.join(str(i + 1) for i in p['starts'])} "
                    f"(valid prefix {p['starts'][0]} entries)")
    rows.append(f"common prefix with target: {p['common']} entries (fork point seq {p['common']})")
    if p["extension"]:
        rows.append("entries beyond the target: " + (f"{len(p['own'])}: " + ", ".join(ids) if ids else "0")
                    + " (already a valid extension; nothing to re-chain)")
    else:
        rows.append(f"own entries to re-chain: {len(p['own'])}" + (": " + ", ".join(ids) if ids else ""))
    rows += [f"skipped: {s}" for s in p["skipped"]]
    rows.append(f"new ledger: {len(p['new'])} entries, chain ok, target is a prefix")
    return rows


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Re-chain a branch's own PCC ledger entries onto another ref.")
    ap.add_argument("--onto", default="origin/main", help="git ref holding the target ledger")
    ap.add_argument("--repo", help="repository root (default: the current git worktree)")
    ap.add_argument("--dry-run", action="store_true", help="print the plan, write nothing")
    ap.add_argument("--check", action="store_true", help="diagnose only: exit 0 valid extension, 3 needs rebase, 1 error")
    args = ap.parse_args(argv)
    try:
        root = repo_root(args.repo)
        path = root / pcc.LEDGER_PATH
        r = git(root, "show", f"{args.onto}:{pcc.LEDGER_PATH}")
        if r.returncode != 0:
            raise RebaseError(f"cannot read {pcc.LEDGER_PATH} at {args.onto}: {(r.stderr or r.stdout).strip()}")
        if not path.is_file():
            raise RebaseError(f"{path} does not exist")
        work_text = path.read_text(encoding="utf-8")
        p = plan(r.stdout, work_text)
    except RebaseError as exc:
        print(f"ledger_rebase: REFUSED: {exc}", file=sys.stderr)
        return EXIT_ERROR
    for row in describe(p, args.onto):
        print(row)
    unchanged = p["text"] == work_text
    if args.check:
        if p["extension"]:
            print("check: working ledger is a valid extension of the target")
            return EXIT_OK
        print("check: the working ledger needs a rebase: "
              "python3 tools/pcc/ledger_rebase.py --onto " + args.onto)
        return EXIT_REBASE
    if args.dry_run:
        print("dry run: nothing written")
        return EXIT_OK
    if unchanged:
        print("nothing to do: the working ledger is already the planned ledger")
        return EXIT_OK
    tmp = path.with_name(path.name + ".rebase.tmp")
    tmp.write_text(p["text"], encoding="utf-8")
    os.replace(tmp, path)
    print(f"wrote {pcc.LEDGER_PATH}: {len(p['new'])} entries; review with git diff, then commit it")
    return EXIT_OK


if __name__ == "__main__":
    raise SystemExit(main())
