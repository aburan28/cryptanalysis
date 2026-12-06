#!/usr/bin/env python3
"""Research gate / pre-push and CI checks.

Enforces the invariants in AGENTS.md ("Research Gate, PCC Ledger & PR Hygiene"):

1. Non-draft freeze: an open, ready-for-review PR may not append `.md` files
   or net-new unverified PCC claims after it was marked ready for review.
   "After" is the latest `ready_for_review` timeline event (GitHub REST); only
   files and claims introduced by commits whose committer date is later count.
   If the timeline cannot be read the freeze check is skipped with a notice.
2. Evidence binding: every added PCC claim must cite a committed test script
   that defines `eval_point(E, G, Q)`, or, when its scope carries the marker
   `domain: non-ecdlp`, pin a committed test source that defines the test named
   by `evaluator: <test_name>` in its scope.
3. Debt ceiling: at most 2 unverified PCC claims touched by origin/main...HEAD,
   and no push while `tools/check_lab_parity.py` reports a lock mismatch.

Exit 0 on pass; 2 on block, with a `STATUS: BLOCKED (<reason>)` line.
"""

import argparse
import json
import os
import re
import hashlib
import shutil
import subprocess
import sys
import urllib.request
from datetime import datetime
from pathlib import Path

EVAL_RE = re.compile(
    r"(?im)^\s*(?:pub\s+)?(?:def|fn|function|proc)\s+eval_point\s*\(([^)]*)\)"
)
EVAL_ALT_RE = re.compile(
    r"(?im)^\s*eval_point\s*=\s*(?:function\s*)?\(([^)]*)\)"
)


def _root() -> Path:
    r = subprocess.run(
        ["git", "rev-parse", "--show-toplevel"], capture_output=True, text=True
    )
    if r.returncode != 0:
        print("STATUS: BLOCKED (not inside a git worktree)")
        raise SystemExit(2)
    return Path(r.stdout.strip())


ROOT = _root()


def run(cmd, timeout=120):
    return subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, timeout=timeout)


def fail(reason: str) -> None:
    print(f"STATUS: BLOCKED ({reason})")
    raise SystemExit(2)


def diff_entries(base: str):
    r = run(["git", "diff", "--name-status", f"{base}...HEAD"])
    if r.returncode != 0:
        fail(f"cannot diff {base}...HEAD: {(r.stderr or r.stdout).strip()}")
    out = []
    for line in r.stdout.splitlines():
        parts = line.split("\t")
        if len(parts) < 2:
            continue
        out.append((parts[0][0], parts[-1]))
    return out


def claim_id(path: str) -> str:
    return Path(path).stem


def standing(cid: str) -> str:
    pcc = ROOT / "tools" / "pcc" / "pcc.py"
    if not pcc.is_file():
        return "unverified"
    r = run([sys.executable, str(pcc), "standing", cid])
    text = (r.stdout + "\n" + r.stderr).strip()
    m = re.search(r":\s*([A-Za-z_]+)\s*$", text)
    return m.group(1).lower() if m else "unverified"


def load_claim(claim_path: str):
    try:
        return json.loads((ROOT / claim_path).read_text())
    except Exception:
        return None


def proof_pins(claim: dict):
    """Yield (path, sha256 or None) for every proof of a claim."""
    for proof in (claim or {}).get("proofs", []) or []:
        subject = proof.get("subject") or {}
        path = subject.get("path") or proof.get("path")
        sha = subject.get("sha256") or proof.get("sha256")
        if isinstance(path, str) and path:
            yield path, (sha if isinstance(sha, str) else None)


def proof_paths(claim_path: str):
    for path, _ in proof_pins(load_claim(claim_path)):
        yield path


def has_eval_point(path: str) -> bool:
    p = ROOT / path
    if not p.is_file():
        return False
    if run(["git", "ls-files", "--error-unmatch", path]).returncode != 0:
        return False
    text = p.read_text(errors="replace")
    for rx in (EVAL_RE, EVAL_ALT_RE):
        for m in rx.finditer(text):
            params = [
                re.split(r"[:=]", x.strip())[0].strip().lower()
                for x in m.group(1).split(",")
                if x.strip()
            ]
            if {"e", "g", "q"} <= set(params):
                return True
    return False


NON_ECDLP_MARKER = "domain: non-ecdlp"
EVALUATOR_RE = re.compile(r"evaluator:\s*([A-Za-z_][A-Za-z0-9_]*)")
# Words that make a claim an ECDLP claim; case-insensitive, whole-word match.
ECDLP_WORD_RE = re.compile(
    r"(?i)(?<![A-Za-z0-9_])(curves?|points?|scalars?|ecdlp|pollard\s+rho)(?![A-Za-z0-9_])"
)


def is_tracked(path: str) -> bool:
    return run(["git", "ls-files", "--error-unmatch", path]).returncode == 0


def defines_test(path: str, name: str) -> bool:
    """`#[test]`-annotated `fn name` (Rust) or `def test_<name>` (Python)."""
    text = (ROOT / path).read_text(errors="replace")
    n = re.escape(name)
    if path.endswith(".rs"):
        return re.search(r"#\[test\][^{};]*?\bfn\s+" + n + r"\s*[(<]", text) is not None
    if path.endswith(".py"):
        names = {n, re.escape("test_" + name)}
        return any(
            re.search(r"(?m)^\s*(?:async\s+)?def\s+" + c + r"\s*\(", text)
            for c in names
        )
    return False


def check_non_ecdlp(cid: str, claim: dict):
    """Return an error string, or None when the non-ECDLP evidence form holds."""
    scope = str(claim.get("scope") or "")
    statement = str(claim.get("statement") or "")
    text = (scope + "\n" + statement).replace(NON_ECDLP_MARKER, " ")
    m = ECDLP_WORD_RE.search(text)
    if m:
        return f"evidence: {cid} declares non-ecdlp but mentions {m.group(1).lower()}"
    em = EVALUATOR_RE.search(scope)
    if not em:
        return f"evidence: {cid} is non-ecdlp but cites no evaluator test"
    test = em.group(1)
    sources = [(p, h) for p, h in proof_pins(claim) if p.endswith((".rs", ".py"))]
    if not sources:
        return f"evidence: {cid} is non-ecdlp but pins no committed test source (.rs or .py)"
    reasons = []
    for path, sha in sources:
        f = ROOT / path
        if not f.is_file() or not is_tracked(path):
            reasons.append(f"evidence: {cid} cites {path}, which is not a committed file")
            continue
        if not sha:
            reasons.append(f"evidence: {cid} does not pin a sha256 for {path}")
            continue
        actual = hashlib.sha256(f.read_bytes()).hexdigest()
        if actual != sha.lower():
            reasons.append(
                f"evidence: {cid} pin mismatch for {path} (pinned {sha[:12]}, file {actual[:12]})"
            )
            continue
        if defines_test(path, test):
            return None
        reasons.append(f"evidence: {cid} names test {test} not found in {path}")
    return reasons[0]


def check_evidence(claim_path: str):
    """Return an error string for an added claim, or None."""
    cid = claim_id(claim_path)
    claim = load_claim(claim_path)
    if claim is None:
        return f"evidence: {cid} claim file is unreadable"
    if NON_ECDLP_MARKER in str(claim.get("scope") or ""):
        return check_non_ecdlp(cid, claim)
    if not any(has_eval_point(p) for p, _ in proof_pins(claim)):
        return f"evidence: {cid} has no committed eval_point(E, G, Q) test script"
    return None


def repo_slug():
    """owner/name from GITHUB_REPOSITORY, else the origin remote URL."""
    env = os.environ.get("GITHUB_REPOSITORY")
    if env:
        return env
    r = run(["git", "remote", "get-url", "origin"], timeout=20)
    m = re.search(r"([^/:]+)/([^/]+?)(?:\.git)?/?$", r.stdout.strip()) if r.returncode == 0 else None
    return f"{m.group(1)}/{m.group(2)}" if m else None


def pr_context():
    """{'draft': bool, 'number': int|None, 'repo': str|None} for an open PR,
    or None when there is no PR / no gh."""
    event = os.environ.get("GITHUB_EVENT_PATH")
    if event and Path(event).is_file():
        try:
            data = json.loads(Path(event).read_text())
            pr = data.get("pull_request")
            if pr is not None:
                repo = (data.get("repository") or {}).get("full_name") or repo_slug()
                return {"draft": bool(pr.get("draft")), "number": pr.get("number"), "repo": repo}
        except Exception:
            pass
    if shutil.which("gh") is None:
        return None
    r = run(["gh", "pr", "view", "--json", "isDraft,state,number"], timeout=20)
    if r.returncode != 0:
        return None
    try:
        data = json.loads(r.stdout)
    except Exception:
        return None
    if data.get("state") != "OPEN":
        return None
    return {"draft": bool(data.get("isDraft")), "number": data.get("number"), "repo": repo_slug()}


def pr_is_draft():
    """True/False for an open PR, or None when there is no PR / no gh."""
    ctx = pr_context()
    return None if ctx is None else ctx["draft"]


def _api_get(path: str):
    """GET a GitHub REST path: `gh api` when available, else GITHUB_TOKEN."""
    accept = "application/vnd.github+json"
    if shutil.which("gh") is not None:
        r = run(["gh", "api", "-H", f"Accept: {accept}", path], timeout=40)
        if r.returncode != 0:
            raise RuntimeError((r.stderr or r.stdout).strip().splitlines()[-1:] or ["gh api failed"])
        return json.loads(r.stdout)
    token = os.environ.get("GITHUB_TOKEN") or os.environ.get("GH_TOKEN")
    if not token:
        raise RuntimeError("no gh and no GITHUB_TOKEN")
    req = urllib.request.Request(
        "https://api.github.com/" + path,
        headers={"Accept": accept, "Authorization": f"Bearer {token}"},
    )
    with urllib.request.urlopen(req, timeout=40) as resp:
        return json.loads(resp.read().decode())


def fetch_ready_time(repo: str, number: int):
    """ISO time of the latest `ready_for_review` event of PR `number`.

    A PR opened as non-draft has no such event; its creation time is used.
    Raises on any lookup error (the caller skips the freeze check).
    """
    latest = None
    for page in range(1, 31):
        events = _api_get(f"repos/{repo}/issues/{number}/timeline?per_page=100&page={page}")
        for ev in events:
            if ev.get("event") == "ready_for_review" and ev.get("created_at"):
                t = ev["created_at"]
                if latest is None or parse_time(t) > parse_time(latest):
                    latest = t
        if len(events) < 100:
            break
    if latest is None:
        latest = _api_get(f"repos/{repo}/pulls/{number}")["created_at"]
    return latest


def parse_time(t: str) -> datetime:
    return datetime.fromisoformat(t.replace("Z", "+00:00"))


def appended_after(base: str, ready: str):
    """Paths added (status A) by non-merge commits in base..HEAD committed after `ready`."""
    cutoff = parse_time(ready)
    r = run(["git", "log", "--no-merges", "--format=%H %cI", f"{base}..HEAD"])
    if r.returncode != 0:
        fail(f"cannot list commits {base}..HEAD: {(r.stderr or r.stdout).strip()}")
    paths = set()
    for line in r.stdout.splitlines():
        sha, _, when = line.partition(" ")
        if not sha or parse_time(when) <= cutoff:
            continue
        d = run(["git", "diff-tree", "--root", "--no-commit-id", "--name-status", "-r", sha])
        for row in d.stdout.splitlines():
            parts = row.split("\t")
            if len(parts) >= 2 and parts[0][0] == "A":
                paths.add(parts[-1])
    return paths


def main(argv=None, pr_fn=None, ready_fn=None) -> int:
    """pr_fn / ready_fn replace the GitHub lookups (tests inject them)."""
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default="origin/main")
    ap.add_argument("--repo-name", default=ROOT.name)
    ap.add_argument("--skip-pr", action="store_true")
    ap.add_argument("--skip-parity", action="store_true")
    args = ap.parse_args(argv)

    entries = diff_entries(args.base)
    added = [p for s, p in entries if s == "A"]
    added_claims = [p for p in added if p.startswith("pcc/claims/") and p.endswith(".json")]
    touched_claims = [
        p for s, p in entries
        if s in ("A", "M") and p.startswith("pcc/claims/") and p.endswith(".json")
    ]

    # 3. Parity lock must agree before any new research commit is pushed.
    if not args.skip_parity:
        parity = ROOT / "tools" / "check_lab_parity.py"
        if parity.is_file():
            r = run([sys.executable, str(parity), "--repo", args.repo_name])
            if r.returncode != 0:
                detail = (r.stdout + r.stderr).strip().splitlines()
                fail("parity: " + (detail[-1] if detail else "lock mismatch"))

    # 1. Non-draft PR freeze, counted from the ready-for-review time.
    if not args.skip_pr:
        ctx = (pr_fn or pr_context)()
        if ctx is not None and ctx.get("draft") is False:
            try:
                if not ctx.get("number") or not ctx.get("repo"):
                    raise RuntimeError("PR number or repository unknown")
                ready = (ready_fn or fetch_ready_time)(ctx["repo"], ctx["number"])
                if not ready:
                    raise RuntimeError("no ready_for_review time")
                parse_time(ready)
            except Exception as exc:
                print(f"NOTICE: non-draft freeze check skipped (cannot read PR timeline: {exc})")
            else:
                late = appended_after(args.base, ready)
                md = [p for p in added if p.endswith(".md") and p in late]
                if md:
                    fail(f"non-draft freeze: .md files added after ready for review ({ready}): " + ", ".join(md[:5]))
                bad = [
                    claim_id(p) for p in added_claims
                    if p in late and standing(claim_id(p)) != "verified"
                ]
                if bad:
                    fail("non-draft freeze: new unverified PCC claims after ready for review: " + ", ".join(bad[:5]))

    # 2. Evidence binding for every new PCC claim.
    for path in added_claims:
        err = check_evidence(path)
        if err:
            fail(err)

    # 3. Unverified debt ceiling.
    unverified = [claim_id(p) for p in touched_claims if standing(claim_id(p)) == "unverified"]
    if len(unverified) > 2:
        fail(
            f"debt: {len(unverified)} unverified PCC claims touched (>2): "
            + ", ".join(unverified[:5])
        )

    print(
        "STATUS: OK "
        f"(base={args.base}, claims_touched={len(touched_claims)}, "
        f"unverified={len(unverified)}, added_md={sum(p.endswith('.md') for p in added)})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
