# LEAD-ICP-xedni-function-field-sections — function-field xedni sections

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `open`; recorded disposition: open_next_step)
**Tier**: live (open) — imported live record; not curated by mythos-run-rho
**Column**: LIFT · **Evidence strength**: desk ·
**pcc**: unverified · **worker**: W2 ·
**PR**: None (None)
**Converted**: 2026-12-20
**Status**: `open` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Use Mordell-Weil sections of elliptic surfaces over F_p(t) as a relation source via lifting.

## Why this verdict (as recorded)

Atlas survey line 25: exact alpha = 3 for the family examined; needs alpha < 1/2; reopen only with a surface family with a dimension surplus. The sweep toy (lead_sweep_20261110/LEAD-ICP-xedni-function-field-sections/RESULT.md) found alpha_hat 0.8875 for an unstructured integer-lift proxy (inconclusive; far above 1/2), which does not touch the function-field family. The kernel-of-reduction lemma may collapse this with four sibling leads, not found yet.

## Cheapest next test (as recorded)

Run the bounded H-XEDN-4a5b50 search or find a dimension-surplus surface family; local CPU.

## Exponent delta / distance to rho (as recorded)

unknown; viable source needs lift exponent alpha < 1/2, measured/exact alpha = 3 for unstructured case / P_lift(p) = (1-2/p+p^-3)/(2p^3), alpha=3, checked on 596,268,874 slots (atlas_survey.md line 25)

## Sources checked (as recorded)

- crypto:research/lead_sweep_20261110/LEAD-ICP-xedni-function-field-sections/RESULT.md
- crypto:research/prime_leads_chase_20261113/README.md
- crypto:research/prime_field_lead_assessment_20261107/atlas_survey.md
- crypto:research/lead_sweep_20261110/leads.json
- research-kb MCP and ecdb NOT available in this container; grep used instead

## Notes (as recorded)

No newer study than the 11-07 survey and chase L4 (shared lifting bound); evidence strength desk because the exact count is arithmetic only.

## Redteam (as recorded)

redteam reviewed: True; change: False; prior verdict: open; reason: Open/desk is defensible: alpha=3 exact for the examined family (atlas_survey.md line 25) and reopening needs a dimension-surplus family; the target is attached by lifting, so Lemma T does not apply and Theorem X's scope does not cover function fields.

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
