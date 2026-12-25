# LEAD-P-P1 — P1 Kummer penultimate quotient law

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `blocked`; recorded disposition: proposed; ranked #2 (stage 0-1 cheap))
**Tier**: adjacent (blocked) — imported live record; not curated by mythos-run-rho
**Column**: FB · **Evidence strength**: toy ·
**pcc**: unverified · **worker**: W9 ·
**PR**: 3967 (None)
**Converted**: 2026-12-20
**Status**: `blocked` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

At depth D=LFD-1 the closure quotient has codimension 2.5-5.7 times B=2^k, so closure-type solvers must pay about 3B per target, the cost of enumerating the base.

## Why this verdict (as recorded)

Stage 0 reproduced all 12 committed q/B values to the digit; stage 1 (fresh primes 13313, 15361, 19457, 18 closures, D=3 k=2..9, D=4 k=4..9) matched all 72 plateau cells exactly, so the closure profile is instance-independent; the band [2.5,6.0] holds at j<=3 only and the ratio keeps falling outside the plateau (D=3: 4.47, 3.56, 2.66, 1.89 at j=4..7) (RESULTS.md). The corollary 'any closure-type solver pays at least about 3B per target' remains a heuristic about that solver class. Decisive stage 2 = direct D=6 closure at k=15, predicted q=167,665, about 6 H200-hours, owner's call on the rented-GPU route; not run.

## Cheapest next test (as recorded)

Stage 2: direct D=6 closure at k=15 (predicted q=167,665) on a rented H200-class GPU (about 6 GPU-hours), after the owner authorises the route.

## Exponent delta / distance to rho (as recorded)

if it holds: cell 0.1 becomes engineering-only independent of slope / not quantified

## Sources checked (as recorded)

- crypto:research/leads_20261112/README.md
- crypto:research/leads_chase_20261112/RESULTS.md
- crypto:docs/session-logs/2026-11-12.md

## Notes (as recorded)

Instance-independence confirmed, mechanism not tested. Study PR #3967 as named in session log 2026-11-12 06:20 UTC; merge state not verified. research-kb MCP, ecdb and the lead atlas were not available in this container; grep over crypto repo only.

## Redteam (as recorded)

redteam reviewed: True; change: False; prior verdict: blocked; reason: Blocked on the owner's GPU-route authorisation is accurate; stage 1 matched 72/72 cells (RESULTS.md). Note it is a closure-type lower-bound heuristic (BARRIER-like): its positive outcome closes, not advances.

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
