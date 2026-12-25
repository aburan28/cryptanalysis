#!/usr/bin/env python3
"""Independent validator for LEAD-isogeny-pullback-base-20261212, phase 1.

Written by the validator subagent from the raw `ca-ic bench --json` cell
records alone; it shares no code with the producer's analysis (lead_sweep /
analyze.py). Python 3 standard library only.

    python3 validate.py [--producer-dir DIR] [--out REPORT.json]

It recomputes the producer's headline numbers (paired geometric means of
baseline S / lead S and of lead hit rate / baseline hit rate per cell and m),
checks that every row verified and that the six seeds are identical across
the three arms of each cell, and adds the consistency checks the raw records
allow (S = total_gae / sqrt(r), hit_rate = relations_found / targets_tried,
verdict.json maps equal the row values, arm identity, software and binary
bindings, rho reference arithmetic, status files). Every record field is
indexed with [] so a missing key raises instead of comparing None == None.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import math
import sys
from pathlib import Path

PRODUCER_DIR = Path(
    "/home/user/workspace/docs/notes/isogeny-factor-base-yield-20261212/runs/"
    "LEAD-isogeny-pullback-base-20261212/20261212T221245Z-phase1"
)
CRYPTANALYSIS_BINARY = Path("/home/user/cryptanalysis/suite/target/release/ca-ic")
CELLS = ("bench-prime-16", "bench-prime-18")
ARMS = {"baseline": None, "lead-m2": 2, "lead-m3": 3}
EXPECTED_REPEATS = 6
FULL_TOL = 1e-9  # relative tolerance for numbers the producer stated in full precision

# The producer's headline claims, copied from the dispatch ([pcc:unverified]).
CLAIMED_SPEEDUP = {
    ("bench-prime-16", 2): 0.7167106901620786,
    ("bench-prime-16", 3): 0.5904166708262374,
    ("bench-prime-18", 2): 0.7838726372315229,
    ("bench-prime-18", 3): 0.6349789102809278,
}
# Stated by the producer to three decimals; recomputed here to full precision.
CLAIMED_HIT_RATIO = {
    ("bench-prime-16", 2): 0.902,
    ("bench-prime-16", 3): 14.408,
    ("bench-prime-18", 2): 0.937,
    ("bench-prime-18", 3): 22.964,
}
HIT_RATIO_DECIMALS = 3


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load(path: Path):
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def geomean(values: list[float]) -> float:
    if not values or any(v <= 0 for v in values):
        raise ValueError(f"geometric mean needs positive values, got {values}")
    return math.exp(math.fsum(math.log(v) for v in values) / len(values))


def rel_close(a: float, b: float, tol: float) -> bool:
    return abs(a - b) <= tol * max(abs(a), abs(b), 1e-300)


def rows_by_seed(cell_json: dict) -> dict[int, dict]:
    """Index the 6 repeats by spec.seed; every key is read with [] on purpose."""
    out: dict[int, dict] = {}
    for row in cell_json["rows"]:
        seed = row["spec"]["seed"]
        if not isinstance(seed, int) or isinstance(seed, bool):
            raise TypeError(f"spec.seed is not an int: {seed!r}")
        if seed in out:
            raise ValueError(f"duplicate seed {seed}")
        # touch every field the headline depends on so a missing key fails loudly
        for key in ("s", "verified", "total_gae", "r", "recovered", "exhausted"):
            row[key]
        for key in ("hit_rate", "relations_found", "targets_tried", "summands"):
            row["decomposition"][key]
        row["factor_base"]["name"]
        row["spec"]["oracle"]
        row["spec"]["oracle_params"]
        row["spec"]["factor_base_params"]
        out[seed] = row
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--producer-dir", type=Path, default=PRODUCER_DIR)
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "validator_report.json")
    args = ap.parse_args()
    pdir: Path = args.producer_dir.resolve()

    cell_paths = {(c, a): pdir / "cells" / c / f"{a}.json" for c in CELLS for a in ARMS}
    verdict_path = pdir / "verdict.json"
    manifest_path = pdir / "manifest.json"
    raw_data = [{"path": str(p), "sha256": sha256_file(p)} for p in list(cell_paths.values()) + [verdict_path]]
    manifest_sha = sha256_file(manifest_path)

    cells = {k: load(p) for k, p in cell_paths.items()}
    verdict = load(verdict_path)
    manifest = load(manifest_path)
    by_seed = {k: rows_by_seed(v) for k, v in cells.items()}
    verdict_cells = {c["id"]: c for c in verdict["cells"]}
    manifest_cells = {c["id"]: c for c in manifest["cells"]}

    headline: list[dict] = []
    checks: list[dict] = []
    paired_detail: dict[str, dict] = {}

    # ---- claim 1 and claim 2: paired geometric means -------------------------
    for cell in CELLS:
        base = by_seed[(cell, "baseline")]
        for arm, m in ARMS.items():
            if m is None:
                continue
            lead = by_seed[(cell, arm)]
            seeds = sorted(base)
            if sorted(lead) != seeds:
                raise ValueError(f"{cell} {arm}: seeds differ from baseline; cannot pair")
            s_ratios = {sd: base[sd]["s"] / lead[sd]["s"] for sd in seeds}
            h_ratios = {sd: lead[sd]["decomposition"]["hit_rate"] / base[sd]["decomposition"]["hit_rate"] for sd in seeds}
            g_s = geomean(list(s_ratios.values()))
            g_h = geomean(list(h_ratios.values()))
            paired_detail[f"{cell} m={m}"] = {
                "pairs": len(seeds),
                "baseline_S_over_lead_S_by_seed": {str(sd): s_ratios[sd] for sd in seeds},
                "lead_hit_over_baseline_hit_by_seed": {str(sd): h_ratios[sd] for sd in seeds},
            }
            headline.append({
                "name": f"speedup geomean baseline_S/lead_S {cell} m={m}",
                "claimed": CLAIMED_SPEEDUP[(cell, m)],
                "recomputed": g_s,
                "rel_tol": FULL_TOL,
            })
            claimed_h = CLAIMED_HIT_RATIO[(cell, m)]
            # The producer stated this number to 3 decimals, so the tolerance is the
            # rounding half-ulp expressed relative to the claimed value.
            hit_tol = (0.5 * 10 ** (-HIT_RATIO_DECIMALS)) / abs(claimed_h)
            headline.append({
                "name": (f"hit-rate ratio geomean lead/baseline {cell} m={m} "
                         f"(claimed to {HIT_RATIO_DECIMALS} decimals; rel_tol is that rounding's half-ulp)"),
                "claimed": claimed_h,
                "recomputed": g_h,
                "rel_tol": hit_tol,
            })

    headline_pass = all(rel_close(h["claimed"], h["recomputed"], h["rel_tol"]) for h in headline)

    # ---- check: all rows verified -------------------------------------------
    bad_rows = []
    n_rows = 0
    top_flags = []
    for (cell, arm), cj in cells.items():
        top_flags.append((cell, arm, cj["all_verified"], cj["status"], cj["configurations_run"]))
        for sd, row in by_seed[(cell, arm)].items():
            n_rows += 1
            if row["verified"] is not True:
                bad_rows.append((cell, arm, sd, row["verified"]))
    top_ok = all(f[2] is True and f[3] == "complete" and f[4] == EXPECTED_REPEATS for f in top_flags)
    checks.append({
        "name": "all rows verified",
        "pass": not bad_rows and top_ok and n_rows == len(cells) * EXPECTED_REPEATS,
        "detail": (f"{n_rows} rows across {len(cells)} arms; rows with verified != true: {bad_rows or 'none'}; "
                   f"top-level all_verified/status/configurations_run per arm: "
                   + "; ".join(f"{c}/{a}: {v}/{s}/{n}" for c, a, v, s, n in top_flags)),
    })

    # ---- check: seeds identical across arms ----------------------------------
    seed_lists = {k: [r["spec"]["seed"] for r in v["rows"]] for k, v in cells.items()}
    per_cell_ok = {}
    for cell in CELLS:
        lists = [seed_lists[(cell, a)] for a in ARMS]
        per_cell_ok[cell] = all(l == lists[0] for l in lists) and len(set(lists[0])) == EXPECTED_REPEATS
    ref = seed_lists[(CELLS[0], "baseline")]
    across_cells = all(seed_lists[(c, "baseline")] == ref for c in CELLS)
    first_seed_matches_cmd = all(
        str(ref[0]) == arm["cmd"][arm["cmd"].index("--seed") + 1]
        for c in CELLS for arm in manifest_cells[c]["arms"]
    )
    checks.append({
        "name": "seeds identical across arms",
        "pass": all(per_cell_ok.values()),
        "detail": (f"per cell, the ordered seed lists of baseline/lead-m2/lead-m3 are equal with "
                   f"{EXPECTED_REPEATS} distinct seeds: {per_cell_ok}; seeds {ref}; "
                   f"same list in both cells: {across_cells}; first seed equals every manifest cmd --seed: "
                   f"{first_seed_matches_cmd}"),
    })

    # ---- extra: S = total_gae / sqrt(r) and hit_rate = found / tried ---------
    s_bad, h_bad, ex_bad = [], [], []
    for (cell, arm), rows in by_seed.items():
        for sd, row in rows.items():
            s_expected = row["total_gae"] / math.sqrt(row["r"])
            if not rel_close(row["s"], s_expected, 1e-9):
                s_bad.append((cell, arm, sd, row["s"], s_expected))
            d = row["decomposition"]
            h_expected = d["relations_found"] / d["targets_tried"]
            if not rel_close(d["hit_rate"], h_expected, 1e-9):
                h_bad.append((cell, arm, sd, d["hit_rate"], h_expected))
            if row["exhausted"] is not False:
                ex_bad.append((cell, arm, sd))
    checks.append({
        "name": "S equals total_gae/sqrt(r) and hit_rate equals relations_found/targets_tried in every row",
        "pass": not s_bad and not h_bad and not ex_bad,
        "detail": f"S mismatches: {s_bad or 'none'}; hit-rate mismatches: {h_bad or 'none'}; exhausted rows: {ex_bad or 'none'}",
    })

    # ---- extra: verdict.json values equal the raw rows ------------------------
    v_bad = []
    for cell in CELLS:
        vc = verdict_cells[cell]
        for sd, row in by_seed[(cell, "baseline")].items():
            if vc["baseline_s"][str(sd)] != row["s"]:
                v_bad.append((cell, "baseline_s", sd, vc["baseline_s"][str(sd)], row["s"]))
        for arm, m in ARMS.items():
            if m is None:
                continue
            bm = vc["by_m"][str(m)]
            if bm["status"] != "ok" or bm["pairs"] != EXPECTED_REPEATS:
                v_bad.append((cell, m, "status/pairs", bm["status"], bm["pairs"]))
            for sd, row in by_seed[(cell, arm)].items():
                if bm["lead_s"][str(sd)] != row["s"]:
                    v_bad.append((cell, f"lead_s m={m}", sd, bm["lead_s"][str(sd)], row["s"]))
            g = [h["recomputed"] for h in headline if h["name"] == f"speedup geomean baseline_S/lead_S {cell} m={m}"][0]
            if bm["better"] is not (g > 1.0):
                v_bad.append((cell, m, "better flag", bm["better"], g))
    verdict_fail_consistent = verdict["verdict"] == "FAIL" and verdict["carried_m"] == [] and not any(
        verdict_cells[c]["by_m"][str(m)]["better"] for c in CELLS for m in (2, 3))
    checks.append({
        "name": "verdict.json baseline_s/lead_s maps equal the raw row S values; pairs, better flags and FAIL verdict consistent",
        "pass": not v_bad and verdict_fail_consistent,
        "detail": (f"mismatches: {v_bad or 'none'}; verdict={verdict['verdict']!r}, carried_m={verdict['carried_m']}, "
                   f"no better=true in any (cell, m): {verdict_fail_consistent}"),
    })

    # ---- extra: arm identity -------------------------------------------------
    id_bad = []
    for cell in CELLS:
        size = manifest_cells[cell]["arms"][0]["config"]["factor_base"].split("size=")[1]
        r_values = set()
        recovered_by_seed: dict[int, set] = {}
        for arm, m in ARMS.items():
            for sd, row in by_seed[(cell, arm)].items():
                r_values.add(row["r"])
                recovered_by_seed.setdefault(sd, set()).add(row["recovered"])
                fb = row["factor_base"]["name"]
                sp = row["spec"]
                want_fb = "prime-abscissa" if m is None else "isogeny-pullback"
                want_params = {} if m is None else {"m": str(m)}
                want_summands = 2 if m is None else m
                if (fb != want_fb or sp["factor_base"] != want_fb or sp["oracle"] != "mitm"
                        or sp["oracle_params"] != want_params or row["decomposition"]["summands"] != want_summands
                        or sp["factor_base_params"]["size"] != size):
                    id_bad.append((cell, arm, sd, fb, sp["oracle"], sp["oracle_params"],
                                   row["decomposition"]["summands"], sp["factor_base_params"]))
        if len(r_values) != 1:
            id_bad.append((cell, "r differs across arms", sorted(r_values)))
        multi = {sd: v for sd, v in recovered_by_seed.items() if len(v) != 1}
        if multi:
            id_bad.append((cell, "recovered log differs across arms for a seed", multi))
    checks.append({
        "name": "arm identity: baseline is prime-abscissa+mitm, lead-mK is isogeny-pullback+mitm m=K with summands K, same size, same r and same recovered log per seed",
        "pass": not id_bad,
        "detail": f"problems: {id_bad or 'none'}; sizes from manifest: "
                  + ", ".join(f"{c}: {manifest_cells[c]['arms'][0]['config']['factor_base']}" for c in CELLS),
    })

    # ---- extra: software and binary bindings --------------------------------
    sw_bad = []
    commit = manifest["cryptanalysis"]["commit"]
    blake3s = set()
    for (cell, arm), cj in cells.items():
        sw = cj["software"]
        blake3s.add(sw["binary_blake3"])
        if sw["git_commit"] != commit or sw["git_dirty"] is not False:
            sw_bad.append((cell, arm, sw["git_commit"], sw["git_dirty"]))
    manifest_bin = manifest["binaries"]["ic"]
    if CRYPTANALYSIS_BINARY.exists():
        disk_sha = sha256_file(CRYPTANALYSIS_BINARY)
        bin_note = (f"on-disk {CRYPTANALYSIS_BINARY} sha256 {disk_sha} "
                    f"{'==' if disk_sha == manifest_bin['sha256'] else '!='} manifest {manifest_bin['sha256']}")
        bin_ok = disk_sha == manifest_bin["sha256"]
    else:
        bin_note = f"{CRYPTANALYSIS_BINARY} not present at validation time; manifest sha256 {manifest_bin['sha256']} not re-hashed"
        bin_ok = False
    checks.append({
        "name": "software binding: every arm records manifest commit with git_dirty false, one binary_blake3, manifest ca-ic sha256 matches the on-disk binary",
        "pass": not sw_bad and len(blake3s) == 1 and bin_ok and manifest["cryptanalysis"]["dirty"] is False,
        "detail": (f"commit {commit}; manifest dirty={manifest['cryptanalysis']['dirty']}; arm mismatches: {sw_bad or 'none'}; "
                   f"binary_blake3 values: {sorted(blake3s)} (blake3 not re-hashed: no blake3 tool in the standard library); "
                   f"{bin_note}; manifest.json sha256 {manifest_sha}"),
    })

    # ---- extra: rho reference arithmetic and S/rho ratios --------------------
    rho_bad = []
    for cell in CELLS:
        bj = cells[(cell, "baseline")]
        rho = bj["rho_reference"]
        per = rho["per_run"]
        mean_s = math.fsum(r["s"] for r in per) / len(per)
        if len(per) != rho["runs"] or rho["runs"] != 8 or not all(r["verified"] is True for r in per):
            rho_bad.append((cell, "runs/verified", len(per), rho["runs"]))
        if not rel_close(mean_s, rho["mean_s"], 1e-9) or rho["all_verified"] is not True:
            rho_bad.append((cell, "mean_s", mean_s, rho["mean_s"]))
        vr = verdict_cells[cell]["rho_reference"]
        if vr["mean_s"] != rho["mean_s"] or vr["runs"] != rho["runs"]:
            rho_bad.append((cell, "verdict rho_reference", vr["mean_s"], rho["mean_s"]))
        # verdict.json's S/rho figures are the arithmetic mean of S over rho's mean S (not the
        # geomean used for the paired speedup; trunk tools/lead_sweep.py lines 902 and 948).
        base_mean = math.fsum(r["s"] for r in by_seed[(cell, "baseline")].values()) / len(by_seed[(cell, "baseline")])
        if not rel_close(base_mean / rho["mean_s"], verdict_cells[cell]["baseline_s_over_rho"], 1e-9):
            rho_bad.append((cell, "baseline_s_over_rho", base_mean / rho["mean_s"], verdict_cells[cell]["baseline_s_over_rho"]))
        for arm, m in ARMS.items():
            if m is None:
                continue
            lead_mean = math.fsum(r["s"] for r in by_seed[(cell, arm)].values()) / len(by_seed[(cell, arm)])
            got = verdict_cells[cell]["by_m"][str(m)]["lead_s_over_rho"]
            if not rel_close(lead_mean / rho["mean_s"], got, 1e-9):
                rho_bad.append((cell, f"lead_s_over_rho m={m}", lead_mean / rho["mean_s"], got))
            if cells[(cell, arm)]["rho_reference"] is not None:
                rho_bad.append((cell, arm, "lead arm carries its own rho_reference (expected none, --rho-runs 0)"))
    checks.append({
        "name": "rho reference: 8 verified runs, mean_s recomputed, verdict S/rho ratios equal arithmetic-mean(S)/rho mean_s",
        "pass": not rho_bad,
        "detail": (f"problems: {rho_bad or 'none'}; rho mean_s: "
                   + ", ".join(f"{c}: {cells[(c, 'baseline')]['rho_reference']['mean_s']}" for c in CELLS)
                   + "; the S/rho figures aggregate S by arithmetic mean while the speedup is a geomean of paired ratios, "
                     "and they are stated without the AGENTS.md 5a pricing band (0/0.1/1 GAE): context, not a ranking against rho"),
    })

    # ---- extra: status files ---------------------------------------------------
    st_bad = []
    for cell in CELLS:
        for arm in ARMS:
            st = load(pdir / "cells" / cell / f"{arm}.status.json")
            if st["status"] != "ok" or st["exit_code"] != 0 or st["killed_by"] is not None:
                st_bad.append((cell, arm, st["status"], st["exit_code"], st["killed_by"]))
            if verdict_cells[cell]["arms"][arm]["status"] != "ok":
                st_bad.append((cell, arm, "verdict arm status", verdict_cells[cell]["arms"][arm]["status"]))
    checks.append({
        "name": "status files: every arm exited 0 with status ok and no kill",
        "pass": not st_bad,
        "detail": f"problems: {st_bad or 'none'}",
    })

    status = "pass" if headline_pass and all(c["pass"] for c in checks) else "fail"
    report = {
        "schema": "validator-report/v1",
        "validator": f"validator subagent (independent code), {dt.date.today().isoformat()}",
        "status": status,
        "evidence_dir_note": "raw_data paths are absolute paths to the producer's records in the workspace checkout",
        "raw_data": raw_data,
        "headline": headline,
        "checks": checks,
        "paired_ratios": paired_detail,
        "method": (
            "Loaded the six `ca-ic bench --json` cell records and verdict.json from the producer's run directory, "
            "hashed each with SHA-256, and indexed every arm's rows by spec.seed using strict [] access so a missing "
            "field raises. For each cell and m I paired the baseline and lead rows on identical seeds and took the "
            "geometric mean (exp of the fsum of logs over 6) of baseline s / lead s and of lead decomposition.hit_rate / "
            "baseline decomposition.hit_rate; the speedup claims are compared at rel_tol 1e-9, the hit-rate claims, "
            "which the producer stated to three decimals, at the rounding half-ulp (0.0005/|claimed|). I then checked "
            "that every row's verified is literally true with top-level all_verified and status complete, that the "
            "ordered seed lists of the three arms agree per cell with six distinct seeds and match the manifest's --seed, "
            "and recomputed what the records allow: s = total_gae/sqrt(r), hit_rate = relations_found/targets_tried, "
            "verdict.json's baseline_s/lead_s maps, pairs and better flags, arm identity (factor-base name, oracle m, "
            "summands, size, r, recovered log per seed), software commit/dirty flags and the manifest's ca-ic sha256 "
            "against the on-disk binary, the rho reference mean and the verdict's S/rho ratios (arithmetic mean of S over rho mean_s, the producer's rule), "
            "and the per-arm status files. "
            "status is pass only when every headline is within its rel_tol and every check passes."
        ),
        "code_sha256": sha256_file(Path(__file__).resolve()),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2, sort_keys=False) + "\n", encoding="utf-8")

    print(f"status: {status}")
    for h in headline:
        ok = rel_close(h["claimed"], h["recomputed"], h["rel_tol"])
        print(f"  [{'ok' if ok else 'MISMATCH'}] {h['name']}: claimed {h['claimed']!r} recomputed {h['recomputed']!r} rel_tol {h['rel_tol']:.3e}")
    for c in checks:
        print(f"  [{'ok' if c['pass'] else 'FAIL'}] {c['name']}")
        print(f"        {c['detail']}")
    print(f"report: {args.out}")
    return 0 if status == "pass" else 1


if __name__ == "__main__":
    sys.exit(main())
