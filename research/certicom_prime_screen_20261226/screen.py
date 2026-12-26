#!/usr/bin/env python3
"""Certicom prime-challenge structural screen: ECCp-79 + ECCp-131.

Non-arithmetic glue (AGENTS.md exception 3): transcribes each curve's
parameters verbatim from its cited authoritative source, runs the Rust
`crax ecc-safety` screen, and records the verdict. It computes no
cryptographic quantity itself. `crax`'s `generator_on_curve` and
`non_singular` checks independently catch any transcription slip.

Only the two Certicom ECCp curves with authoritative in-repo parameters are
screened; the other seven (89/97/109/163/191/239/359) are not parameterized
in the attached repos and `ecdb` has no token in this environment, so they
are reported blocked, never invented.

    python3 research/certicom_prime_screen_20261226/screen.py
"""
import json
import pathlib
import subprocess

ROOT = pathlib.Path(__file__).resolve().parents[2]
CRAX = ROOT / "suite/target/release/crax"
OUT = pathlib.Path(__file__).resolve().parent / "evidence.json"

# Params transcribed verbatim from the cited source; `base` says how to read
# them. Provenance lets an auditor diff each value against its source file.
CURVES = [
    {
        "name": "ECCp-79",
        "base": 16,
        "p":  "62CE5177412ACA899CF5",
        "a":  "39C95E6DDDB1BC45733C",
        "b":  "1F16D880E89D5A1C0ED1",
        "gx": "315D4B201C208475057D",
        "gy": "035F3DF5AB370252450A",
        "n":  "62CE5177407B7258DC31",
        "h":  1,
        "provenance": {
            "repo": "isogeny-labs/crypto",
            "commit": "e16a40df903f977ecc87cc9fb9a81f64f6630801",
            "path": "examples/eccp79_rho.rs",
            "sha256": "2bcd976dc2f0c56787f378f0bd0c294c470416173957d30531eb9c14615aacc2",
        },
    },
    {
        "name": "ECCp-131",
        "base": 10,
        "p":  "1550031797834347859248576414813139942411",
        "a":  "1399267573763578815877905235971153316710",
        "b":  "1009296542191532464076260367525816293976",
        "gx": "1317953763239595888465524145589872695690",
        "gy": "434829348619031278460656303481105428081",
        "n":  "1550031797834347859219047037805205710577",
        "h":  1,
        "provenance": {
            "repo": "isogeny-labs/crypto",
            "commit": "e16a40df903f977ecc87cc9fb9a81f64f6630801",
            "path": "docs/curves/sources/certicom-prime-models.json (record ECCp-131; src/ecc/curve_zoo.rs)",
            "sha256": "b6caa9330b5fac162a2e23956dc7e68e96bbaa6eb58ece65d2a237066b840648",
        },
    },
]

BLOCKED = ["ECCp-89", "ECCp-97", "ECCp-109", "ECCp-163",
           "ECCp-191", "ECCp-239", "ECCp-359"]


def run(c):
    d = lambda k: str(int(c[k], c["base"]))
    cmd = [str(CRAX), "--json", "ecc-safety",
           "--p", d("p"), "--a", d("a"), "--b", d("b"),
           "--gx", d("gx"), "--gy", d("gy"), "--n", d("n"), "--h", str(c["h"]),
           "--min-order-bits", "8", "--min-largest-prime-factor-bits", "8"]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
    if r.returncode not in (0, 1):
        return {"_error": r.stderr.strip()[:300] or f"exit {r.returncode}"}
    return json.loads(r.stdout)


def main():
    out = {"screened": [], "blocked": {c: "no in-repo params; ecdb token unavailable" for c in BLOCKED}}
    ok = True
    for c in CURVES:
        res = run(c)
        rep = res.get("report", {})
        # generator_on_curve + non_singular independently validate the transcription
        gen_ok = rep.get("generator_on_curve") == "pass" and rep.get("non_singular") == "pass"
        if not gen_ok:
            ok = False
        out["screened"].append({
            "name": c["name"], "provenance": c["provenance"],
            "input_decimal": {k: str(int(c[k], c["base"])) for k in ("p", "a", "b", "gx", "gy", "n")},
            "ecc_safety": res,
        })
        auto = res.get("automorphism", {})
        print(f"{c['name']:>9}: all_pass={res.get('all_pass')} "
              f"generator_on_curve={rep.get('generator_on_curve')} "
              f"fold={auto.get('rho_automorphism_fold')} (x{auto.get('rho_speedup'):.4f}) "
              f"failed={res.get('failed_checks')}")
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nwrote {OUT.relative_to(ROOT)}; 2 screened, {len(BLOCKED)} blocked (no params/ecdb).")
    print("transcription self-check (generator_on_curve & non_singular):", "PASS" if ok else "FAIL")
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
