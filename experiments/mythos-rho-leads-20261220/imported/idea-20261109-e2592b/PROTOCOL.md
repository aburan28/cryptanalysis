# IDEA-20261109-e2592b — e2592b Coleman = E^nat coord

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `unexamined`; recorded disposition: YAML status: proposed, approved_by: null; wave tag [adaptation] (wave lead 5); PR #3192 MERGED)
**Tier**: live (unexamined) — imported live record; not curated by mythos-run-rho
**Column**: LIFT · **Evidence strength**: none ·
**pcc**: unverified · **worker**: W7 ·
**PR**: 3192 (MERGED)
**Converted**: 2026-12-20
**Status**: `unexamined` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

The Coleman integral of x dx/y between torsion-section lifts is claimed equal to -2 times the difference of the E^nat(Z_p) torsion coordinates c_nat, computable in O(n log N) against Theta(p n) for Coleman, so it carries no scalar information.

## Why this verdict (as recorded)

Claim A needs Sage's p-adic Coleman integration (absent here) so it was not tested. What was verified today is only the E^nat cocycle structure over F_p that c_nat reduces to (IDEA-20261109-410419: cocycle, oddness, order-N section hold on 12 curves). Consistent in spirit with the closed p-adic-canonical-section theorem; the specific Coleman identity and the time asymmetry are untested.

## Cheapest next test (as recorded)

Six prime-order curves with 10^3<p<10^4, n=6: c_nat in plain Python versus Sage Coleman integrals with the sign of lambda fixed by the four-point cocycle check (needs Sage).

## Exponent delta / distance to rho (as recorded)

0 (self-declared) / not quantified

## Sources checked (as recorded)

- ideas-corpus:ledger/proposals/IDEA-20261109-e2592b.yaml
- ideas-corpus:ideas/mythos2-20261109-cohomology.md
- crypto:research/lead_sweep_20261110/LEAD-EXO-padic-jet-canonical-lift/RESULT.md
- crypto:research/ecdlp_subexp_ideas_20261110/README.md

## Notes (as recorded)

Depends on 410419's chart; no independent check of the Coleman side. | research-kb MCP and ecdb not available in this container (grep only); crypto-autoresearcher atlas is vault-encrypted and unread

## Redteam (as recorded)

redteam: none recorded

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
