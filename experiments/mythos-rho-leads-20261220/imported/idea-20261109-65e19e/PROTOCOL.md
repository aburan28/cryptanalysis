# IDEA-20261109-65e19e — Quasi-quadratic p-adic height (EDS)

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `unexamined`; recorded disposition: status=proposed; class=representation; novelty=unverified; recommended_priority=medium; lead_delta.kind=advances_next_action; linked lead LEAD-ICB-quasi-subfield-polynomials atlas disposition=open_next_step (crypto:research/lead_sweep_20261110/leads.json))
**Tier**: live (unexamined) — imported live record; not curated by mythos-run-rho
**Column**: LIFT · **Evidence strength**: none ·
**pcc**: unverified · **worker**: W5 ·
**PR**: 3186 (OPEN)
**Converted**: 2026-12-20
**Status**: `unexamined` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

On torsion sections the unique quasi-quadratic p-adic height is Lambda(R)=-log_p(b_R^2)/(4N) with b_R Ward's EDS periodicity constant; P1 (quasi-quadratic law with a universal sign eps) and P2 (k^2 scaling) are to be checked on all pairs.

## Why this verdict (as recorded)

Proposed only; no repository study since 2026-11-09 computes EDS periodicity constants modulo p^{m+1} (grep of research/ and session logs finds no hit for IDEA-20261109-65e19e or its mechanism). It needs an elliptic-net recursion and a p-adic log at precision p^7, more than a quick stdlib toy, though the torsion lift itself is now available in my padic.py. The related first-layer and DFT-support studies (crypto:research/p2_lift_linear_complexity_20261110/README.md) say the p-adic lift carries no k-signal, so the expected outcome is a null; the record claims exponent delta 0.

## Cheapest next test (as recorded)

Implement the net recursion mod p^7 for 10 calibration primes p<=2^12 and test P1 on all N^2/2 pairs and P2 on 10 random R; compiled or Sage, minutes.

## Exponent delta / distance to rho (as recorded)

0 (self-declared) / not quantified

## Sources checked (as recorded)

- ideas-corpus:ledger/proposals/IDEA-20261109-65e19e.yaml
- ideas-corpus:ideas/mythos-20261109-p-adic-more.md
- ideas-corpus:idea_index.json
- ideas-corpus:pr-triage-20261110.md
- crypto:docs/session-logs/2026-11-1{0..4}.md and research/ grep for IDEA-20261109-65e19e: no hit
- note: research-kb MCP and ecdb unavailable in this container; grep only
- crypto:research/lead_sweep_20261110/LEAD-ICB-quasi-subfield-polynomials/RESULT.md
- crypto:research/p2_lift_linear_complexity_20261110/README.md

## Notes (as recorded)

Linked lead mismatch: LEAD-ICB-quasi-subfield-polynomials is about binary quasi-subfield polynomial factor bases (its toy checks Bluher root counts, max 3 at prime n), unrelated to the p-adic height. Could be argued 'refuted' as a barrier but nothing was measured, so kept unexamined.

## Redteam (as recorded)

redteam: none recorded

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
