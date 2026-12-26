# CL-B13 — B13 batched affine normalisation

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `engineering`; recorded disposition: Already implemented)
**Tier**: adjacent (engineering) — imported live record; not curated by mythos-run-rho
**Column**: ENG · **Evidence strength**: desk ·
**pcc**: unverified · **worker**: W9 ·
**PR**: None (None)
**Converted**: 2026-12-20
**Status**: `engineering` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Montgomery's trick for batched affine normalisation.

## Why this verdict (as recorded)

Montgomery batch inversion is already in the baseline: crypto:src/cryptanalysis/ic_framework/plugins.rs lines 3324-3343 (f.batch_inv over diffs, one inversion per sweep; read today). Relabelling or accounting change, not an improvement.

## Cheapest next test (as recorded)

Nothing; already counted in the incumbent.

## Exponent delta / distance to rho (as recorded)

0 / not quantified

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
