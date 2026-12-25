# LEAD-TRF-function-field-xedni-lift — function-field xedni: alpha=3 linear

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `open`; recorded disposition: open_next_step)
**Tier**: live (open) — imported live record; not curated by mythos-run-rho
**Column**: LIFT · **Evidence strength**: toy ·
**pcc**: unverified · **worker**: W4 ·
**PR**: None (None)
**Converted**: 2026-12-20
**Status**: `open` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Lift relations to sections of elliptic surfaces y^2=x^3+a(t)x+b(t) over F_p(t).

## Why this verdict (as recorded)

Exhaustive count at p=5,7,11,13 gives prescribed-fibre lift probability exactly p^-3 (alpha_hat=3.0000) for the linear (a,x,y) section shape (research/lead_sweep_20261110/LEAD-TRF-function-field-xedni-lift/RESULT.md); atlas reopen condition is a shape with exponent below 1/2 derived before measuring (crypto:research/prime_field_lead_assessment_20261107/atlas_survey.md). The 2026-11-12 lifting proof covers Q and number fields but not function fields (Proposition 3, crypto:research/prime_field_ic_closure_20261112/finish/lifting/PROOF.md). Negative for one shape; the lead is not closed.

## Cheapest next test (as recorded)

Derive prescribed-fibre exponents for degree-2 and dimension-surplus section families by exact count at p<=13, then check for alpha<1/2.

## Exponent delta / distance to rho (as recorded)

needs alpha<1/2; linear section shape gives alpha=3 / not quantified

## Sources checked (as recorded)

- crypto:research/prime_field_lead_assessment_20261107/atlas_survey.md
- crypto:research/lead_sweep_20261110/leads.json
- crypto:research/lead_sweep_20261110/LEAD-TRF-function-field-xedni-lift/RESULT.md
- research-kb MCP and ecdb not available in this container (grep only)
- crypto:research/prime_field_ic_closure_20261112/finish/lifting/PROOF.md

## Notes (as recorded)

Result near-tautological per PROTOCOL.md s6; A/A arm cannot detect noise because counts are exact.

## Redteam (as recorded)

redteam reviewed: True; change: False; prior verdict: open; reason: Open/toy is right: exact p^-3 for the linear section shape and PROOF.md covers Q and number fields, not function fields; the exact-count test at p<=13 for degree-2 shapes is cheap and decisive for the shape class.

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
