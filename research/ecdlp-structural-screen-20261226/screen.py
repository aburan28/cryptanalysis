#!/usr/bin/env python3
"""Validate `crax ecc-safety` against the labeled challenges/elliptic corpus.

Non-arithmetic glue (AGENTS.md exception 3): extracts each prime-field
instance's parameters, runs the Rust `crax ecc-safety` screen, and compares
its verdict to the corpus's ground-truth family/tags. Computes no
cryptographic quantity itself. Run from the repo root:

    python3 research/ecdlp-structural-screen-20261226/screen.py
"""
import json
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
CRAX = ROOT / "suite/target/release/crax"
CORPUS = ROOT / "challenges/elliptic/corpus.json"


def run(p, a, b, gx, gy, n, h):
    cmd = [str(CRAX), "--json", "ecc-safety",
           "--p", str(p), "--a", str(a), "--b", str(b),
           "--gx", str(gx), "--gy", str(gy), "--n", str(n), "--h", str(h),
           "--min-order-bits", "8", "--min-largest-prime-factor-bits", "8"]
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=25)
    except subprocess.TimeoutExpired:
        return {"_error": "timeout>25s (screen cost grows with curve size; not a result)"}
    if r.returncode not in (0, 1):  # 0 ok, 1 = failed checks present (still valid JSON)
        return {"_error": r.stderr.strip()[:200] or f"exit {r.returncode}"}
    try:
        return json.loads(r.stdout)
    except Exception as e:
        return {"_error": f"parse: {e}; out={r.stdout[:150]}"}


def fe(v):
    # corpus stores field elements as 1-element arrays of decimal strings
    return v[0] if isinstance(v, list) else v


def main():
    corpus = json.loads(CORPUS.read_text())
    out = []
    for inst in corpus["instances"]:
        f = inst.get("field", {})
        if f.get("kind") != "prime":
            continue
        w = (inst.get("witness") or {}).get("point")
        if not w or inst.get("a") is None or inst.get("b") is None:
            continue
        p = fe([f["characteristic"]])
        print(f"  screening {inst['id']:28} ({f.get('cardinality_bits')} bits)...", flush=True)
        res = run(p, fe(inst["a"]), fe(inst["b"]), fe(w["x"]), fe(w["y"]),
                  inst.get("subgroup_order"), inst.get("cofactor", 1))
        if "_error" in res:
            out.append({"id": inst["id"], "family": inst["family"], "error": res["_error"]})
            continue
        rep = res.get("report", {})
        aut = res.get("automorphism", {})
        out.append({
            "id": inst["id"], "family": inst["family"], "tags": inst.get("tags", []),
            "bits": f.get("cardinality_bits"),
            "non_anomalous": rep.get("non_anomalous"),
            "non_supersingular": rep.get("non_supersingular"),
            "embedding_degree_corpus": inst.get("embedding_degree"),
            "fold": aut.get("rho_automorphism_fold"),
            "j": aut.get("j_invariant"),
            "failed": res.get("failed_checks", []),
        })
    (pathlib.Path(__file__).parent / "screen_results.json").write_text(json.dumps(out, indent=1))
    # quick console summary by family
    import collections
    byfam = collections.defaultdict(list)
    for r in out:
        byfam[r["family"]].append(r)
    print(f"screened {len(out)} prime-field instances")
    for fam in sorted(byfam):
        rs = byfam[fam]
        err = sum(1 for r in rs if "error" in r)
        folds = collections.Counter(r.get("fold") for r in rs if "error" not in r)
        anom = sum(1 for r in rs if r.get("non_anomalous", {}) and isinstance(r.get("non_anomalous"), dict) and "fail" in str(r.get("non_anomalous")).lower() or (isinstance(r.get("non_anomalous"), str) and r.get("non_anomalous") != "pass"))
        print(f"  {fam:28} n={len(rs):2} err={err} folds={dict(folds)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
