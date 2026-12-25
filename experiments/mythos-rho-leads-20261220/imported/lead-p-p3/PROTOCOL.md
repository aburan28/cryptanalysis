# LEAD-P-P3 — P3 Kummer radix-2^rho presentation

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `engineering`; recorded disposition: proposed; ranked #10; expected null)
**Tier**: adjacent (engineering) — imported live record; not curated by mythos-run-rho
**Column**: FB · **Evidence strength**: desk ·
**pcc**: unverified · **worker**: W9 ·
**PR**: None (None)
**Converted**: 2026-12-20
**Status**: `engineering` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Chain over radix-2^rho digits instead of bits to cut the variable count at equal base size.

## Why this verdict (as recorded)

Derived only: column exponent 1.087 to 0.775 at rho=3, but the degree cannot drop below the binary chain's because digit sums in base 2^rho dominate binary digit sums; expected null for ECDLP cost, possible matrix-size gain (leads_20261112 README P3). Nearby measured evidence on digit presentations (chase L3: D grows linearly in digit count for base 3/4/mixed radix; digits worse than the one-variable base) concerns digit expansions of x, not Kummer chains. Not run.

## Cheapest next test (as recorded)

Cheap at k<=12: certified LFD of radix-8 vs binary chain with the existing closure engine.

## Exponent delta / distance to rho (as recorded)

0 expected (degree not lower than binary chain) / not quantified

## Sources checked (as recorded)

- crypto:research/leads_20261112/README.md
- crypto:research/prime_leads_chase_20261113/README.md

## Notes (as recorded)

Nearest id LEAD-ICP-digit-presentation-solving-degree. research-kb MCP, ecdb and the lead atlas were not available in this container; grep over crypto repo only.

## Redteam (as recorded)

redteam: none recorded

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
