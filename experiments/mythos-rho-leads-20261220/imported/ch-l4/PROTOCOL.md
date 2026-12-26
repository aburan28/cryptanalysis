# CH-L4 — L4 lifting with growing rank

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `open`; recorded disposition: no attack; new per-trial bound; scope narrowed on review; route not closed)
**Tier**: live (open) — imported live record; not curated by mythos-run-rho
**Column**: LIFT · **Evidence strength**: desk ·
**pcc**: unverified · **worker**: W9 ·
**PR**: None (None)
**Converted**: 2026-12-20
**Status**: `open` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Lift E and the points to Q/number field with growing rank so that a dependent lift gives a relation; reduce mod p.

## Why this verdict (as recorded)

Theorem X (paper only): per-trial success <= |M|/q independent of lift construction, number-field degree and height normalisation, closing Prop 3 of the closure note. Xedni bound stops excluding rho-beating rates at rank about sqrt(log p / log log p); fixed-lift (Silverman-Suzuki) at about log p / log rho. Checker: sound with gaps; the headline 'ranks 7-8 excluded at 256 bits' is unsupported because height ratios were measured only on lifts that carry no relation; number-field step is Q-only. Blocked in practice by an unproved step (no known fast way to find a small-height preimage of the reduction map). Continuation protocol: growing-rank lifting stays blocked until an explicit public small-height lift selector exists.

## Cheapest next test (as recorded)

An explicit public small-height lift selector, then one scaling panel; until then paper work (per continuation protocol table).

## Exponent delta / distance to rho (as recorded)

unknown; no finite gap quotable / not quantified (chase README L4)

## Sources checked (as recorded)

- crypto:research/prime_leads_chase_20261113/README.md
- crypto:research/prime_leads_chase_20261113/L4-check/CHECK.md
- crypto:research/prime_leads_chase_20261113/L4-lifting/PROOF.md
- crypto:research/prime_leads_chase_20261113/CONTINUATION_PROTOCOL.md

## Notes (as recorded)

Iwasawa R2 (IW-R2) closes the Q case conditional on Lang's height conjecture; the chase says the route is not closed. Both recorded. research-kb MCP, ecdb and the lead atlas were not available in this container; grep over crypto repo only.

## Redteam (as recorded)

redteam reviewed: True; change: False; prior verdict: open; reason: Keep open/desk/flagship: Theorem X is sound with gaps (L4-check/CHECK.md); growing-rank lifting stays open, blocked in practice on an explicit public small-height lift selector (CONTINUATION_PROTOCOL table). This is the second live exponent-level question named by the closure ledger (row A8).

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
