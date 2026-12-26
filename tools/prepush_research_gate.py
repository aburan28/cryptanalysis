#!/usr/bin/env python3
"""Research gate / pre-push and CI checks.

Enforces the invariants in AGENTS.md ("Research Gate, PCC Ledger & PR Hygiene"):

1. Non-draft freeze: an open, ready-for-review PR may not append `.md` files
   or net-new unverified PCC claims after it was marked ready for review.
   "After" is the PR head at the latest `ready_for_review` timeline event
   (GitHub REST): only files and claims introduced by commits reachable from
   HEAD but not from that head count (ancestry; rebases and clocks do not
   matter). If that head is unknown or not in the clone, committer dates later
   than the event are used, with a notice.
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
    r = run(["git", "diff", "--no-renames", "--name-status", f"{base}...HEAD"])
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
    """The parsed claim, or None when unreadable or not shaped like a claim
    (an object whose `proofs` is a list of objects with object `subject`s)."""
    try:
        claim = json.loads((ROOT / claim_path).read_text())
    except Exception:
        return None
    if not isinstance(claim, dict):
        return None
    proofs = claim.get("proofs")
    if proofs is None:
        return claim
    if not isinstance(proofs, list):
        return None
    for proof in proofs:
        if not isinstance(proof, dict):
            return None
        if proof.get("subject") is not None and not isinstance(proof.get("subject"), dict):
            return None
    return claim


def proof_pins(claim: dict):
    """Yield (path, sha256 or None) for every proof of a claim."""
    if not isinstance(claim, dict):
        return
    proofs = claim.get("proofs")
    for proof in proofs if isinstance(proofs, list) else []:
        if not isinstance(proof, dict):
            continue
        subject = proof.get("subject")
        subject = subject if isinstance(subject, dict) else {}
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


_RS_TOKEN_RE = re.compile(
    r"""//[^\n]*"""                                   # line comment
    r"""|/\*.*?\*/"""                                 # block comment
    r"""|b?r(?P<h>\#*)".*?"(?P=h)"""                   # raw string r#"..."#
    r"""|b?"(?:\\.|[^"\\])*\""""                      # string with escapes
    r"""|b?'(?:\\[^']*|[^'\\])'""",                   # char literal
    re.S,
)
_RS_FN_RE = (
    r"((?:#\[[^\]]*\]\s*)*)"
    r"(?:(?:pub(?:\([^)]*\))?|async|const|unsafe)\s+)*"
    r"(?<![A-Za-z0-9_])fn\s+{name}\s*[(<]"
)


def strip_rust(text: str) -> str:
    """Blank comments, string and char literals (keeps length and newlines)."""
    return _RS_TOKEN_RE.sub(lambda m: re.sub(r"[^\n]", " ", m.group(0)), text)


def defines_test(path: str, name: str) -> bool:
    """`#[test]`-annotated `fn name` (Rust) or `def name` / `def test_<name>` (Python)."""
    text = (ROOT / path).read_text(errors="replace")
    n = re.escape(name)
    if path.endswith(".rs"):
        clean = strip_rust(text)
        for m in re.finditer(_RS_FN_RE.format(name=n), clean):
            attrs = re.findall(r"#\[([^\]]*)\]", m.group(1))
            if any(a.strip() == "test" for a in attrs):
                return True
        return False
    if path.endswith(".py"):
        names = {n, re.escape("test_" + name)}
        return any(
            re.search(r"(?m)^\s*(?:async\s+)?def\s+" + c + r"\s*\(", text)
            for c in names
        )
    return False


def escapes_repo(path: str) -> bool:
    """True for a symlink, a path through a symlinked directory, a `..` path
    or anything resolving outside the repository."""
    rel = Path(path)
    if rel.is_absolute() or ".." in rel.parts:
        return True
    p = ROOT / rel
    if p.is_symlink():
        return True
    root = ROOT.resolve()
    resolved = p.resolve()
    return resolved != root / rel or root not in resolved.parents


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
        if escapes_repo(path):
            reasons.append(f"evidence: {cid} cites {path}, which is a symlink or leaves the repository")
            continue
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
    return "; ".join(reasons)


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


def fetch_ready_head(repo: str, number: int, ready: str):
    """SHA of the PR head at the `ready_for_review` event, or None.

    GitHub exposes no push time for a plain push, so the best server-side
    record is used: the `commit_id` of the ready event itself when the
    timeline carries one, else the newest `head_ref_force_pushed` event before
    `ready`. Otherwise None, and the caller falls back to committer dates.
    """
    cutoff = parse_time(ready)
    ready_sha = None
    forced = []
    for page in range(1, 31):
        events = _api_get(f"repos/{repo}/issues/{number}/timeline?per_page=100&page={page}")
        for ev in events:
            when = ev.get("created_at")
            if not when:
                continue
            if ev.get("event") == "ready_for_review" and when == ready and ev.get("commit_id"):
                ready_sha = ev["commit_id"]
            elif ev.get("event") == "head_ref_force_pushed" and ev.get("commit_id"):
                if parse_time(when) <= cutoff:
                    forced.append((parse_time(when), ev["commit_id"]))
        if len(events) < 100:
            break
    if ready_sha:
        return ready_sha
    return max(forced)[1] if forced else None


def _commit_exists(sha: str) -> bool:
    return run(["git", "cat-file", "-e", f"{sha}^{{commit}}"]).returncode == 0


def appended_after(base: str, ready: str, ready_head=None):
    """Paths added (status A) by non-merge commits in base..HEAD after the ready event.

    With `ready_head` (the PR head SHA at the ready event, present locally) the
    rule is ancestry: commits reachable from HEAD but not from `ready_head`;
    committer dates (rewritten by rebase and amend, set by the committer's
    clock) are not consulted. Without it, commits whose committer date is later
    than `ready` count.
    """
    cutoff = parse_time(ready)
    if ready_head and _commit_exists(ready_head):
        cmd = ["git", "log", "--no-merges", "--format=%H %cI", "HEAD", f"^{ready_head}", f"^{base}"]
        by_date = False
    else:
        if ready_head:
            print(f"NOTICE: PR head {ready_head[:12]} at ready time is not in this clone; "
                  "freeze counted by committer date")
        elif ready_head is None:
            print("NOTICE: PR head at ready time unknown; freeze counted by committer date")
        cmd = ["git", "log", "--no-merges", "--format=%H %cI", f"{base}..HEAD"]
        by_date = True
    r = run(cmd)
    if r.returncode != 0:
        fail(f"cannot list commits {base}..HEAD: {(r.stderr or r.stdout).strip()}")
    paths = set()
    for line in r.stdout.splitlines():
        sha, _, when = line.partition(" ")
        if not sha or (by_date and parse_time(when) <= cutoff):
            continue
        d = run(["git", "diff-tree", "--root", "--no-renames", "--no-commit-id", "--name-status", "-r", sha])
        for row in d.stdout.splitlines():
            parts = row.split("\t")
            if len(parts) >= 2 and parts[0][0] == "A":
                paths.add(parts[-1])
    return paths


def main(argv=None, pr_fn=None, ready_fn=None, ready_head_fn=None) -> int:
    """pr_fn / ready_fn / ready_head_fn replace the GitHub lookups (tests inject them)."""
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
                try:
                    head = (ready_head_fn or fetch_ready_head)(ctx["repo"], ctx["number"], ready)
                except Exception as exc:
                    head = None
                    print(f"NOTICE: PR head at ready time not readable ({exc})")
                late = appended_after(args.base, ready, head)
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
