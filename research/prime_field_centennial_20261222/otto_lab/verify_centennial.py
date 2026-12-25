#!/usr/bin/env python3
import json, sys

req = json.load(sys.stdin)
d = req["artifact"]
assert d["study_id"] == "PRIME-FIELD-CENTENNIAL-20261222"
assert d["combined_span"]["count"] == 240
assert d["prior_campaign_span"]["count"] + 1 + d["extension_span"]["count"] == 240
assert d["gh_pr_list_100"]["count"] == 100
det = d["detail_3350_3374"]
assert det["total"] == 25
assert det["research_branch_count"] == 22
assert det["otto_audited_count"] == 22
assert det["lean_theorem_sum_readable"] == 184
assert det["verified_sub_rho_prime_order_algorithms"] == 0
assert d["centennial_lean_bounds"]["theorems"] == 12
assert d["centennial_lean_bounds"]["sorry_count"] == 0
print(json.dumps({
    "status": "accept",
    "detail": "240 PR span, 22/22 Otto-audited research PRs in #3350-#3374, 184 readable Lean theorems, 12 centennial Lean theorems (0 sorry), 0 verified sub-rho algorithms",
    "score": det["research_branch_count"],
}))
