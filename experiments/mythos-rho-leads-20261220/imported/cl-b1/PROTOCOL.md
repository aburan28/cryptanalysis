# CL-B1 — B1 CM-orbit base j=0/1728

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `engineering`; recorded disposition: Real constant-factor gain inside IC, already in repo (E1/E6/E12); exponent unchanged)
**Tier**: adjacent (engineering) — imported live record; not curated by mythos-run-rho
**Column**: FB · **Evidence strength**: toy ·
**pcc**: unverified · **worker**: W9 ·
**PR**: None (None)
**Converted**: 2026-12-20
**Status**: `engineering` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Base made of order-6 automorphism orbits on j=0/1728 curves.

## Why this verdict (as recorded)

20,064 runs checked, summary regeneration timed out (ledger row B1). Gap to order-6 rho 4.6x rising to 7.9x over 16-22 bits (w=0, fermat); IC about n^0.64 vs rho n^0.51; net gain over folded incumbent 1.25-1.62 (below sqrt3). Reproduces E1/E6/E12 of crypto:research/notes/index-calculus/RESEARCH_GLV_INVARIANT_FACTOR_BASES.md, so not a new lead (chase-synthesis.md).

## Cheapest next test (as recorded)

Nothing new; any gain is a constant on the baseline.

## Exponent delta / distance to rho (as recorded)

0 (IC n^0.64 vs rho n^0.51: gap widens) / 4.6x rising to 7.9x vs order-6 rho, 16-22 bits (ledger row B1)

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
