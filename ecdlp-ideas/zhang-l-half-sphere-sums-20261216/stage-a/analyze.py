#!/usr/bin/env python3
"""Summarise Stage A results (results.jsonl) against the preregistered
predictions of PROTOCOL.md. Non-arithmetic glue only: it reads the JSON the
Rust runner wrote and prints a Markdown summary plus the outcome word.

usage: python3 -I analyze.py results.jsonl [--md REPORT_TABLES.md]
"""
import json
import sys


def load(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line:
                rows.append(json.loads(line))
    return rows


def main():
    path = sys.argv[1]
    md_out = None
    if "--md" in sys.argv:
        md_out = sys.argv[sys.argv.index("--md") + 1]
    rows = load(path)
    lines = []
    p1_viol = 0
    p1_instances = 0
    p1_evals = 0
    p2_ok = 0
    p2_total = 0
    controls_failed_as_required = 0
    controls_total = 0
    excluded = []
    spot_pass = 0
    spot_total = 0
    lines.append("| kind | label | field | #E | blocks | path | expected (order, log) | found (order, log) | P1 viol. | bad wit. | control log | Omega evals | wall s |")
    lines.append("|---|---|---|---:|---|---|---|---|---:|---:|---|---:|---:|")
    for r in rows:
        if "excluded" in r:
            excluded.append(r)
            continue
        if r["kind"] == "ecc2k130":
            spot_total += 1
            spot_pass += 1 if r["all_pass"] else 0
            continue
        p2 = r["p2"]
        p2_total += 1
        ok = p2["order_matches"] and p2["log_matches"] and not p2["bad_witnesses"]
        p2_ok += 1 if ok else 0
        viol = sum(len(x["order_violations"]) + len(x["log_violations"]) for x in r["p1"])
        if r["p1"]:
            p1_instances += 1
            p1_viol += viol
            p1_evals += sum(x["omega_evals"] for x in r["p1"])
        ctl = r.get("control")
        ctl_txt = "-"
        if ctl is not None:
            if r["kind"] == "absence":
                # the companion is a positive solve, not a shifted control
                ctl_txt = "companion ok" if (ctl["order_matches"] and ctl["log_matches"] and not ctl["bad_witnesses"]) else "companion FAILED"
            elif "sphere" not in p2["path"]:
                # the control shifts the logarithm *table*; an instance solved
                # entirely by enumeration has no table, so the control is not
                # applicable there (protocol section 3, "Negative control")
                ctl_txt = "n/a (no sphere block, no table)"
            else:
                controls_total += 1
                failed = (ctl["log"] != r["expected_log"]) or bool(ctl["bad_witnesses"])
                controls_failed_as_required += 1 if failed else 0
                ctl_txt = f"{ctl['log']} ({'fails as required' if failed else 'PASSED: void'}), bad={len(ctl['bad_witnesses'])}"
        lines.append(
            f"| {r['kind']} | {r['label']} | {r['field'].split(' ')[0]} | {r['n_e']} | {r['blocks']} | {','.join(p2['path'])} k0={p2['k0']} | ({r['expected_order']}, {r['expected_log']}) | ({p2['order']}, {p2['log']}) | {viol} | {len(p2['bad_witnesses'])} | {ctl_txt} | {p2['omega_evals']} | {r['wall_s']:.1f} |"
        )
    spot_lines = []
    for r in rows:
        if r.get("kind") == "ecc2k130":
            spot_lines.append(f"ECC2K-130 spot {r['label']}: planted k = {r['planted_k']}, chain steps {r['chain_steps']}, all_pass = {r['all_pass']}, wall {r['wall_s']:.1f} s")
            for c in r["checks"]:
                spot_lines.append(f"  - {c['column']} index {c['index']}: expected {'nonzero' if c['expected_nonzero'] else 'zero'}, got Omega = 0x{c['omega_hex'][:16]}..., pass={c['pass']}, {c['recursive_evals']} recursive W evaluations, {c['wall_s']:.2f} s")
    void = controls_total > 0 and controls_failed_as_required < controls_total
    if void:
        outcome = "void (a negative control passed)"
    elif p1_viol == 0 and p2_ok == p2_total and spot_pass == spot_total:
        outcome = "confirmed"
    else:
        outcome = "falsified (see violations)"
    summary = [
        f"Instances: {p2_total} solved instances, {len(excluded)} excluded, {spot_total} ECC2K-130 spot checks.",
        f"P1: {p1_viol} support violations over {p1_instances} instances ({p1_evals} exhaustive Omega evaluations).",
        f"P2: {p2_ok}/{p2_total} instances with order and logarithm (or absence) recovered and no bad witness.",
        f"Negative controls: {controls_failed_as_required}/{controls_total} failed as required.",
        f"ECC2K-130 spot checks: {spot_pass}/{spot_total} all-pass.",
        f"Outcome word: **{outcome}**. [pcc:unverified]",
    ]
    text = "\n".join(summary) + "\n\n" + "\n".join(lines) + "\n\n" + "\n".join(spot_lines) + "\n"
    if excluded:
        text += "\nExcluded instances:\n" + "\n".join(f"- {e['label']}: {e['excluded']}" for e in excluded) + "\n"
    print(text)
    if md_out:
        with open(md_out, "w") as fh:
            fh.write(text)


if __name__ == "__main__":
    main()
