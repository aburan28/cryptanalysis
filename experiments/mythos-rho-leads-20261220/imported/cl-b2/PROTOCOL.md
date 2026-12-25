# CL-B2 — B2 paired translate x(R+-T)

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `engineering`; recorded disposition: Unresolved under 5a; order flips across the band)
**Tier**: adjacent (engineering) — imported live record; not curated by mythos-run-rho
**Column**: ENG · **Evidence strength**: toy ·
**pcc**: unverified · **worker**: W9 ·
**PR**: None (None)
**Converted**: 2026-12-20
**Status**: `engineering` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

One inversion yields x(R+T) and x(R-T); doubles points per probe.

## Why this verdict (as recorded)

Projected 6.0x rising to 25.7x at w=0 and 12.9x to 32.6x at w=1 over 20-32 bits, derived not measured; equals the repo's sibling-point mechanism (CountedGroup::sibling_pair, ic_boundary.rs) and a store-all rho with siblings gains the same 2x (0.50-0.52 measured), so the ratio does not move (chase-synthesis.md; ledger row B2).

## Cheapest next test (as recorded)

The 5a band measurement is already the repo's verdict 'unresolved'; no new test.

## Exponent delta / distance to rho (as recorded)

0 / 6.0x->25.7x (w=0), 12.9x->32.6x (w=1), derived, 20-32 bits (ledger row B2)

## Sources checked (as recorded)

- crypto:research/prime_field_ic_closure_20261112/closure-ledger.md
- crypto:research/prime_field_ic_closure_20261112/prime-field-ideas.md
- crypto:research/prime_field_ic_closure_20261112/chase-synthesis.md
- crypto:docs/ic/LEADERBOARD.md

## Notes (as recorded)

Whole explicit-table family B1-B13: ledger section 2 says every measured or projected arm stays 4.5x-33x above matched rho, gap growing with size where measured (strong at 16-32 bits, not a proof). research-kb MCP, ecdb and the lead atlas were not available in this container; grep over crypto repo only. Evidence directories cited by the ledger live under another session's /tmp scratchpad (ad79db08-...), not in this container, so the numbers are quoted from the ledger and not re-read.

## Redteam (as recorded)

redteam: none recorded

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
