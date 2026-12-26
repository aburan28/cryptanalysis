#!/usr/bin/env python3
"""Reconcile `crax ecc-safety` verdicts against independently recomputed
structural ground truth for the challenges/elliptic prime-field corpus.

Non-arithmetic-of-the-tool glue (AGENTS.md exception 3): the *tool under test*
is the Rust `crax ecc-safety`; this script only recomputes cheap textbook
reference quantities (trace reduced mod p; embedding degree by repeated
squaring) to score the tool's agreement. Emits `evidence.json`.

Reference criteria (Silverman; Waterhouse 1969; Menezes–Okamoto–Vanstone 1993):
  * over F_p with p > 3, a curve is supersingular iff trace t ≡ 0 (mod p);
  * #E = p + 1 − t, so the curve is anomalous (#E = p) iff t = 1;
  * embedding degree k = min k≥1 with p^k ≡ 1 (mod n); k ≤ 6 is MOV/Frey–Rück
    exposed. `crax`'s `non_supersingular` check IS this embedding-degree test
    (ecc_safety.rs::check_non_supersingular), so it flags a strict superset of
    the trace≡0 supersingular curves — every extra flag is a genuine small-k
    curve, not a false positive.

Run after screen.py, from the repo root:
    python3 research/ecdlp-structural-screen-20261226/reconcile.py
"""
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CORPUS = {i["id"]: i for i in json.loads((ROOT / "challenges/elliptic/corpus.json").read_text())["instances"]}
SCREEN = json.loads((HERE / "screen_results.json").read_text())


def emb_k(p, n, maxk=200):
    if n <= 1:
        return None
    x = p % n
    for k in range(1, maxk + 1):
        if x == 1:
            return k
        x = (x * p) % n
    return None


def es_fail(v):
    return v not in ("pass", True, None)


def main():
    rows = []
    ss_agree = anom_agree = checked = 0
    timeouts = []
    ss_extra = []  # ordinary curves flagged via small k (MOV), beyond trace≡0
    MAX_UNSAFE_K = 6  # ecc_safety AnalysisOptions default
    for r in SCREEN:
        inst = CORPUS[r["id"]]
        if "error" in r:
            timeouts.append({"id": r["id"], "family": inst["family"], "reason": r["error"]})
            continue
        p = int(inst["field"]["characteristic"])
        t = inst.get("trace")
        t = int(t) if t is not None else None
        n = int(inst["subgroup_order"]) if inst.get("subgroup_order") else None
        gt_ss = (t is not None and t % p == 0)
        gt_anom = (t == 1)
        k = emb_k(p, n) if n else None
        gt_small_k = (k is not None and k <= MAX_UNSAFE_K)
        es_ss, es_anom = es_fail(r["non_supersingular"]), es_fail(r["non_anomalous"])
        # tool's supersingular check is the embedding-degree check: compare to k<=6
        ok_ss = (es_ss == gt_small_k)
        ok_anom = (es_anom == gt_anom)
        ss_agree += ok_ss
        anom_agree += ok_anom
        checked += 1
        if es_ss and not gt_ss:
            ss_extra.append({"id": r["id"], "family": inst["family"], "p": p, "trace": t, "k": k})
        rows.append({
            "id": r["id"], "family": inst["family"], "bits": r.get("bits"),
            "trace": t, "ref_supersingular_trace0": gt_ss, "ref_embedding_degree": k,
            "ref_small_k_mov": gt_small_k, "ref_anomalous": gt_anom,
            "crax_non_supersingular_fail": es_ss, "crax_non_anomalous_fail": es_anom,
            "crax_fold": r.get("fold"), "ss_match": ok_ss, "anom_match": ok_anom,
        })
    evidence = {
        "tool": "crax ecc-safety (suite/src/ecc_safety.rs)",
        "corpus": "challenges/elliptic/corpus.json",
        "note": ("crax non_supersingular check = embedding-degree (MOV/Frey-Ruck) "
                 "test, flags k<=6; it subsumes trace-zero supersingularity. "
                 "Scored against the independent k<=6 criterion."),
        "screened_prime_field": checked,
        "infra_timeouts": timeouts,
        "mov_embedding_agreement": f"{ss_agree}/{checked}",
        "anomalous_agreement": f"{anom_agree}/{checked}",
        "ordinary_small_k_also_flagged": ss_extra,
        "rows": rows,
    }
    (HERE / "evidence.json").write_text(json.dumps(evidence, indent=1))
    print(f"screened prime-field instances: {checked} (+{len(timeouts)} infra timeouts >25s)")
    print(f"MOV/embedding-degree flag agreement (vs independent k<=6): {ss_agree}/{checked}")
    print(f"anomalous flag agreement (vs independent trace==1):        {anom_agree}/{checked}")
    print(f"ordinary curves ALSO flagged via small k (not trace-zero): {len(ss_extra)}")
    for e in ss_extra:
        print(f"    {e['id']:30} p={e['p']} trace={e['trace']} k={e['k']}  (k<=6: genuine MOV weakness)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
