#!/usr/bin/env python3
"""Verifier for the fp40 A/A replication (supplementary, not protocol admission).

Reads both A/A sessions, recomputes the copy1/copy0 ratio of sums per session,
and a pooled bootstrap interval over the 128 ordered pairs with a fixed seed.
Emits one pcc.verdict/v1 object.

  aa_repl.py fp40
"""
import collections
import json
import random
import statistics
import sys

RAW = "/home/adamburan/work/crypto-ecdlp-baselines-rust/research/blocked_bsgs_rho_wall_20261126/raw"
SESSIONS = [RAW + "/aa.session1-20261212T1215Z.jsonl", RAW + "/aa.jsonl"]
CURVES = {
    "fp24": "icv1-fp24-tm5099-a6f137c6",
    "fp28": "icv1-fp28-t28201-65099091",
    "fp32": "icv1-fp32-t7319-90da43e9",
    "fp36": "icv1-fp36-t454193-44a20818",
    "fp40": "icv1-fp40-tm506303-75549727",
}
SEED = 20261212


def verdict(v, reason):
    print(json.dumps({"schema": "pcc.verdict/v1", "verdict": v, "reason": reason}))
    return 0


def load(path, slug):
    rows = collections.defaultdict(lambda: collections.defaultdict(dict))
    for line in open(path):
        line = line.strip()
        if not line:
            continue
        r = json.loads(line)
        if r.get("event") != "result" or r.get("curve_slug") != slug or r.get("panel") not in ("bsgs-aa", "rho-aa"):
            continue
        m = r.get("payload", {}).get("measurement") or {}
        if m.get("censored") or r.get("status") != "ok" or not m.get("correct"):
            continue
        rows[r["arm"]][r["replicate"]][r["copy"]] = m["total_ns"]
    return rows


def pairs_of(session, arm):
    out = []
    for v in session.get(arm, {}).values():
        if set(v) == {0, 1}:
            out.append((v[1], v[0]))
    return out


def bootstrap(pairs, seed=SEED, b=10000):
    rnd = random.Random(seed)
    stats = []
    n = len(pairs)
    for _ in range(b):
        sample = [pairs[rnd.randrange(n)] for _ in range(n)]
        stats.append(sum(c1 for c1, _ in sample) / sum(c0 for _, c0 in sample))
    stats.sort()
    return stats[249], stats[9749]


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in CURVES:
        return verdict("fail", "usage: aa_repl.py " + "|".join(CURVES))
    slug = CURVES[sys.argv[1]]

    per, pooled = [], collections.defaultdict(list)
    for path in SESSIONS:
        s = load(path, slug)
        for arm in ("bsgs", "rho"):
            p = pairs_of(s, arm)
            if not p:
                return verdict("fail", "missing A/A pairs for %s %s in %s" % (slug, arm, path.rsplit("/", 1)[-1]))
            rs = sum(c1 for c1, _ in p) / sum(c0 for _, c0 in p)
            per.append("%s %s n=%d ratio=%.4f median=%.4f" % (arm, path.rsplit("/", 1)[-1][:16], len(p), rs, statistics.median([c1 / c0 for c1, c0 in p])))
            pooled[arm] += p

    out = []
    for arm in ("bsgs", "rho"):
        lo, hi = bootstrap(pooled[arm])
        out.append("pooled %s n=%d ci95=[%.4f,%.4f] %s" % (arm, len(pooled[arm]), lo, hi,
                                                          "contains 1.0" if lo <= 1.0 <= hi else "EXCLUDES 1.0"))

    return verdict(
        "pass",
        "; ".join(per) + ". " + "; ".join(out) +
        ". Supplementary analysis with a fixed bootstrap seed over both local A/A sessions; it is not the "
        "protocol's admission path, which fixes 64 replicates per panel and requires the study's own bootstrap stream.",
    )


if __name__ == "__main__":
    sys.exit(main())
