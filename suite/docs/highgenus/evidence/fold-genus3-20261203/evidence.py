#!/usr/bin/env python3
"""Frozen-protocol genus-3 fold evidence.

Protocol (owner rules: paired seeds, A/A noise floor, verified logs,
interleaved arms, report gap to matched rho):
  - models: picard (y^3=f4), quartic-y4 (y^4=f3)  [line relations, fold auto-on]
            hyperelliptic g=3                       [walk relations, fold auto-off]
  - each arm run REPS times, FOLD/NOFOLD interleaved per rep
  - wall = engine seconds_total (internal timer); also field-mul / group-op counts
  - A/A: split the NOFOLD reps into halves, ratio of medians = noise floor
  - matched rho reference via --rho for the gap-to-rho the owner asks for
Writes evidence JSON to the path in argv[1].
"""
import subprocess, json, statistics as st, sys, time

BIN = "/home/user/cryptanalysis/suite/target/release/ca-ic"
REPS = int(sys.argv[2]) if len(sys.argv) > 2 else 10

def invoke(model, nbits, seed, fold, rho=False):
    cmd = [BIN, "hec", "run", "--model", model, "--source", "jacobi",
           "--n-bits", f"{nbits},56", "--seed", str(seed), "--json"]
    if model == "hyperelliptic":
        cmd += ["--genus", "3"]
    if not fold:
        cmd += ["--no-fold"]
    if rho:
        cmd += ["--rho"]
    o = json.loads(subprocess.run(cmd, capture_output=True, text=True).stdout)
    return o

def arm(model, nbits, seed, fold, reps):
    tots, las, gops = [], [], []
    o0 = None
    for _ in range(reps):
        o = invoke(model, nbits, seed, fold)
        if "linear_algebra" not in o:
            return {"error": o.get("message", "?")[:160]}
        assert o["index_calculus"]["verified"], "unverified log!"
        tots.append(o["seconds_total"])
        las.append(o["linear_algebra"]["seconds"])
        gops.append(o["index_calculus"]["group_ops"])
        o0 = o
    st_ = o0["linear_algebra"]["stats"]
    return {
        "cols": o0["fold"]["representative_columns"] if o0["fold"]["applied"] else o0["factor_base"]["size"],
        "fold_applied": o0["fold"]["applied"],
        "fb": o0["factor_base"]["size"],
        "dense": f'{st_["dense_rows"]}x{st_["dense_columns"]}',
        "mulmods": st_["mulmods"],
        "group_ops_ic": gops[0],
        "tot_median": st.median(tots), "tot_min": min(tots), "tot_mean": st.mean(tots), "tot_sd": st.pstdev(tots),
        "la_median": st.median(las),
        "tots": tots,
        "Nbits": o0["group"]["n_bits"],
    }

def rho_ref(model, nbits, seed):
    o = invoke(model, nbits, seed, True, rho=True)
    r = o.get("rho")
    if isinstance(r, dict):
        return {"group_ops": r.get("group_ops"), "seconds": r.get("seconds"), "verified": r.get("verified")}
    return None

def aa(tots):
    h = len(tots) // 2
    if h < 2: return None
    return st.median(tots[:h]) / st.median(tots[h:])

def main():
    out = {"protocol": "genus-3 fold paired A/B, interleaved, A/A noise floor",
           "reps_per_arm": REPS, "binary_mtime": time.ctime(), "rows": []}
    cases = [("picard", 21), ("quartic-y4", 21), ("hyperelliptic", 37), ("hyperelliptic", 38)]
    for model, nb in cases:
        for seed in (1, 2, 3):
            f = arm(model, nb, seed, True, REPS)
            n = arm(model, nb, seed, False, REPS)
            rho = rho_ref(model, nb, seed)
            row = {"model": model, "nbits": nb, "seed": seed, "fold": f, "nofold": n, "rho": rho}
            if "error" not in f and "error" not in n:
                row["speedup_tot_median"] = n["tot_median"] / f["tot_median"]
                row["aa_noise_nofold"] = aa(n["tots"])
                row["mulmod_ratio_N_over_F"] = (n["mulmods"] / f["mulmods"]) if f["mulmods"] else None
                if rho and rho.get("group_ops") and f.get("group_ops_ic"):
                    row["ic_fold_groupops_over_rho"] = f["group_ops_ic"] / rho["group_ops"]
            out["rows"].append(row)
            tag = f'{model}/nb{nb}/s{seed}'
            if "error" in f or "error" in n:
                print(f'{tag:28s} ERROR f={f.get("error")} n={n.get("error")}')
            else:
                print(f'{tag:28s} applied={f["fold_applied"]} cols {n["cols"]}->{f["cols"]} '
                      f'FOLD tot={f["tot_median"]:.3f} NOFOLD tot={n["tot_median"]:.3f} '
                      f'speedup={row["speedup_tot_median"]:.3f}x AA={row["aa_noise_nofold"]:.3f}x '
                      f'mmR={row.get("mulmod_ratio_N_over_F")}')
    json.dump(out, open(sys.argv[1], "w"), indent=2, default=str)
    print(f'\nwrote {sys.argv[1]}')

if __name__ == "__main__":
    main()
