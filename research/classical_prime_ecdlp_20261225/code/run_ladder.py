#!/usr/bin/env python3
"""Run frozen ladder arms against public coordinate-only instances.

This runner never reads frozen_secrets.json.  It imports only the public
manifest fields (p,a,b,G,Q,r).
"""
import argparse
import json
import os
import time

from ec_counted import (
    Counters, Curve, bsgs, pollard_rho, direct_recurrence_scan,
    bm_linear_complexity, charged_from_snapshot, verify_scalar,
)


def public_instance(crec, trec):
    return {
        "p": int(crec["p"]),
        "a": int(crec["a"]),
        "b": int(crec["b"]),
        "G": tuple(crec["G"]),
        "Q": tuple(trec["Q"]),
        "r": int(crec["r"]),
        "bits": int(crec["bits"]),
        "target_index": int(trec["target_index"]),
        "scalar_commitment_sha256": trec["scalar_commitment_sha256"],
    }


def make_curve(inst):
    c = Counters()
    return Curve(inst["p"], inst["a"], inst["b"], inst["G"], inst["Q"], inst["r"], c), c


def run_arm(arm, inst):
    curve, c = make_curve(inst)
    t0 = time.perf_counter()
    if arm == "bsgs":
        out = bsgs(curve)
        out["censored"] = False
    elif arm == "rho":
        out = pollard_rho(curve)
        out["censored"] = not out["verified"]
    elif arm == "direct":
        out = direct_recurrence_scan(curve, max_point_adds=2_000_000)
    elif arm == "bm_probe":
        out = bm_linear_complexity(curve, 255, target_Q=True)
        out["censored"] = False
        out["verified"] = False
    else:
        raise ValueError(arm)
    elapsed = time.perf_counter() - t0
    counters = out.pop("counters")
    charged16 = charged_from_snapshot(counters, 16)
    charged0 = charged_from_snapshot(counters, 0)
    charged32 = charged_from_snapshot(counters, 32)
    # For BSGS/rho, keep scalar in raw results but do not treat it as externally
    # verified until verify_targets.py checks against sealed secrets.
    out.update({
        "arm": arm,
        "r": int(inst["r"]),
        "p": int(inst["p"]),
        "bits": int(inst["bits"]),
        "target_index": int(inst["target_index"]),
        "elapsed_seconds": elapsed,
        "charged_fp_mul_eq_w16": charged16,
        "charged_fp_mul_eq_w0": charged0,
        "charged_fp_mul_eq_w32": charged32,
        "counters": counters,
    })
    if arm == "bm_probe":
        out["space_field_words"] = 4 * 255 + 8  # 2L sequence + BM arrays (upper bound charge)
    elif arm == "direct":
        out["space_field_words"] = 2
    else:
        out["space_field_words"] = counters.get("memory_field_words", 0)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--instances", default="frozen_instances.json")
    ap.add_argument("--out", default="data/ladder_raw.json")
    ap.add_argument("--arms", default="bsgs,rho,direct,bm_probe")
    ap.add_argument("--bits", default="")
    ap.add_argument("--targets", default="0,1,2,3,4")
    ap.add_argument("--repeat-tag", default="main")
    args = ap.parse_args()
    arms = [a for a in args.arms.split(",") if a]
    want_bits = {int(x) for x in args.bits.split(",") if x} if args.bits else None
    want_t = {int(x) for x in args.targets.split(",") if x}
    manifest = json.load(open(args.instances))
    rows = []
    for crec in manifest["curves"]:
        if want_bits is not None and int(crec["bits"]) not in want_bits:
            continue
        for trec in crec["targets"]:
            if int(trec["target_index"]) not in want_t:
                continue
            inst = public_instance(crec, trec)
            for arm in arms:
                t0 = time.time()
                row = run_arm(arm, inst)
                row["repeat_tag"] = args.repeat_tag
                rows.append(row)
                print(
                    f"{args.repeat_tag} bits={inst['bits']} tgt={inst['target_index']} "
                    f"arm={arm} verified={row.get('verified')} "
                    f"censored={row.get('censored')} "
                    f"C16={row['charged_fp_mul_eq_w16']} "
                    f"t={row['elapsed_seconds']:.3f}s",
                    flush=True,
                )
                os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
                with open(args.out, "w") as f:
                    json.dump({
                        "schema": "classical-prime-ecdlp-ladder/v1",
                        "instances_sha256": manifest.get("secrets_sha256_commitment"),
                        "public_manifest": args.instances,
                        "rows": rows,
                    }, f, indent=2, sort_keys=True)
                    f.write("\n")


if __name__ == "__main__":
    main()
