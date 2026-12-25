# LEAD-P-P2 — P2 Kummer free-extension lift k=15-18

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `blocked`; recorded disposition: proposed; ranked #9; owner's call on GPU route)
**Tier**: adjacent (blocked) — imported live record; not curated by mythos-run-rho
**Column**: FB · **Evidence strength**: none ·
**pcc**: unverified · **worker**: W9 ·
**PR**: None (None)
**Converted**: 2026-12-20
**Status**: `blocked` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Seed the D=6 to 7 lift from the free-extension law so V_6(k) for k=15..17 needs no new elimination; decide 1 in V_7(k).

## Why this verdict (as recorded)

Not run. Stage 1 would build V_6(15..17) from the committed V_6(14) basis and test Reduction B at D=6; the only measurement that could reopen cell 0.1 on slope is 1 in V_7(18) (plateau longer than four). Needs about 6 H200-hours for stage 1 and more for lifts (leads_20261112 README table row 9). Session log 2026-11-12 06:20 lists P1 stage 2 GPU as an open thread; no P2 record found in grep of research/ and session logs 11-12..14.

## Cheapest next test (as recorded)

Stage 1: direct V_6(15) hash vs free-extension hash on a rented H200 (about 6 GPU-hours).

## Exponent delta / distance to rho (as recorded)

could reopen 0.1 only if plateau exceeds four levels; expected low-information confirmation / not quantified

## Sources checked (as recorded)

- crypto:research/leads_20261112/README.md
- crypto:research/leads_20261112/lanes/lane_P_prime.md
- crypto:docs/session-logs/2026-11-12.md

## Notes (as recorded)

Related growth evidence: the ml-cryptanalysis growth-law proof (LFD unbounded, slope >=1/14) is cited in leads_20261112 section 0, not re-read here. research-kb MCP, ecdb and the lead atlas were not available in this container; grep over crypto repo only.

## Redteam (as recorded)

redteam reviewed: True; change: False; prior verdict: blocked; reason: Blocked on GPU route with evidence none is accurate; no record found.

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
