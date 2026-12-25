# LEAD-EXO-lange-winterhof-interpolation — Lange-Winterhof: paper unread

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `blocked`; recorded disposition: open_next_step (no next_step text))
**Tier**: adjacent (blocked) — imported live record; not curated by mythos-run-rho
**Column**: BARRIER · **Evidence strength**: desk ·
**pcc**: unverified · **worker**: W4 ·
**PR**: None (None)
**Converted**: 2026-12-20
**Status**: `blocked` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Interpolation-degree bounds (Lange-Winterhof) as a source of low-degree structure in the DL labelling.

## Why this verdict (as recorded)

Survey: 'paper not yet read; zero compute' (crypto:research/prime_field_lead_assessment_20261107/atlas_survey.md). The sweep toy only measured the full-interpolant degree deficit (0 on 5 curves), which is generic for any labelling and says nothing about the theorem (research/lead_sweep_20261110/LEAD-EXO-lange-winterhof-interpolation/RESULT.md).

## Cheapest next test (as recorded)

Obtain COCOON 2002 LNCS 2387 pp.137ff, record the theorem statement and scope; desk.

## Exponent delta / distance to rho (as recorded)

unknown / not quantified

## Sources checked (as recorded)

- crypto:research/prime_field_lead_assessment_20261107/atlas_survey.md
- crypto:research/lead_sweep_20261110/leads.json
- crypto:research/lead_sweep_20261110/LEAD-EXO-lange-winterhof-interpolation/RESULT.md
- research-kb MCP and ecdb not available in this container (grep only)

## Notes (as recorded)

Blocked on a missing paper, not on compute.

## Redteam (as recorded)

redteam reviewed: True; change: True; prior verdict: blocked; reason: Verdict 'blocked on the paper' is fair, but column ORACLE is wrong: Lange-Winterhof (COCOON 2002) is, as recalled (paper not re-read here), a set of LOWER bounds on the degree/sparsity of polynomials interpolating the EC discrete log, i.e. a barrier. Column should be BARRIER and the expected outcome of reading it is a closure, not an oracle. Strength desk (recalled literature), not none.

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
