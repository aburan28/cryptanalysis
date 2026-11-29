#!/usr/bin/env python3
"""Extra non-blocking check: the hand-typed 'within about 0.1 us of D' (D = 3 and 10 us) in RESULTS.md / make_results.py.
local development check, not a benchmark record, [pcc:unverified].  Reads summary.json only; deterministic."""
import json
s = json.load(open("/home/user/cryptanalysis/research/rsa_classical_leads_20261129/rsaorc/repair/summary.json"))["h3_repair"]
for st in ("n1", "n2"):
    for D in ("3", "10"):
        b = s[st]["by_D"].get(D)
        if b:
            sh = b["mean_signed_median_diff_ns"]
            print(f"{st} D={D} us: realised shift {sh:.0f} ns, |shift - D| = {abs(sh - 1000*int(D)):.0f} ns, within 100 ns: {abs(sh-1000*int(D)) <= 100}")
