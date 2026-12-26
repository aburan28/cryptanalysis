#!/usr/bin/env python3
"""Verifier for the fp40 A/A null test (supplementary, not admission).

For each A/A session and for the pooled set, checks whether the paired work is
identical (rho total_steps per copy) and computes a permutation p-value for the
observed copy1/copy0 ratio of sums by randomly relabelling each pair.

  aa_null.py fp40
"""
import collections
import json
import random
import sys

RAW = "/home/adamburan/work/crypto-ecdlp-baselines-rust/research/blocked_bsgs_rho_wall_20261126/raw"
SESSIONS = {
    "s1": RAW + "/aa.session1-20261212T1215Z.jsonl",
    "s2": RAW + "/aa.session2-20261213T0100Z.jsonl",
    "s4-pinned-cpu20": RAW + "/aa.jsonl",
}
CURVES = {
    "fp24": "icv1-fp24-tm5099-a6f137c6",
    "fp28": "icv1-fp28-t28201-65099091",
    "fp32": "icv1-fp32-t7319-90da43e9",
    "fp36": "icv1-fp36-t454193-44a20818",
    "fp40": "icv1-fp40-tm506303-75549727",
}
DRAWS = 20000


def verdict(v, reason):
    print(json.dumps({"schema": "pcc.verdict/v1", "verdict": v, "reason": reason}))
    return 0


def load(path, slug, arm):
    rows = collections.defaultdict(dict)
    steps = collections.defaultdict(dict)
    for line in open(path):
        line = line.strip()
        if not line:
            continue
        r = json.loads(line)
        if r.get("event") != "result" or r.get("curve_slug") != slug or r.get("arm") != arm:
            continue
        m = r.get("payload", {}).get("measurement") or {}
        if m.get("censored") or r.get("status") != "ok" or not m.get("correct"):
            continue
        rows[r["replicate"]][r["copy"]] = m["total_ns"]
        steps[r["replicate"]][r["copy"]] = (m.get("result") or {}).get("total_steps")
    pairs = [(v[0], v[1]) for v in rows.values() if set(v) == {0, 1}]
    ident = sum(1 for v in steps.values() if set(v) == {0, 1} and v[0] is not None and v[0] == v[1])
    return pairs, ident


def perm_p(pairs, seed):
    if not pairs:
        return None
    import numpy as np
    a = np.array([p[0] for p in pairs], dtype=np.float64)
    b = np.array([p[1] for p in pairs], dtype=np.float64)
    obs = float(b.sum() / a.sum())
    rng = np.random.default_rng(seed)
    swap = rng.random((DRAWS, len(pairs))) < 0.5
    num = np.where(swap, a, b).sum(axis=1)
    den = np.where(swap, b, a).sum(axis=1)
    ratios = num / den
    return obs, float((ratios <= obs).mean())


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in CURVES:
        return verdict("fail", "usage: aa_null.py " + "|".join(CURVES))
    slug = CURVES[sys.argv[1]]

    parts = []
    allp = []
    for tag, path in SESSIONS.items():
        pairs, ident = load(path, slug, "rho")
        if len(pairs) < 8:
            return verdict("fail", "too few rho A/A pairs in %s" % tag)
        obs, p = perm_p(pairs, seed=11 if tag == "s1" else (17 if tag == "s2" else 41))
        allp += pairs
        parts.append("%s rho n=%d identical_work_pairs=%d observed=%.4f permutation_p=%.3f" % (tag, len(pairs), ident, obs, p))
    obs, p = perm_p(allp, seed=13)
    parts.append("pooled rho n=%d observed=%.4f permutation_p=%.3f" % (len(allp), obs, p))

    bsgs_parts = []
    for tag, path in SESSIONS.items():
        pairs, ident = load(path, slug, "bsgs")
        obs, p = perm_p(pairs, seed=23 if tag == "s1" else (29 if tag == "s2" else 43))
        bsgs_parts.append("%s bsgs observed=%.4f permutation_p=%.3f" % (tag, obs, p))

    return verdict(
        "pass",
        "; ".join(parts) + ". " + "; ".join(bsgs_parts) +
        ". Identical_work_pairs counts pairs whose rho total_steps are equal across copies, so a timing "
        "difference there cannot come from a different amount of work. The permutation test relabels each "
        "pair at random, giving the null distribution of the ratio of sums under no copy effect. "
        "Supplementary analysis with fixed seeds; not the protocol's admission path.",
    )


if __name__ == "__main__":
    sys.exit(main())
