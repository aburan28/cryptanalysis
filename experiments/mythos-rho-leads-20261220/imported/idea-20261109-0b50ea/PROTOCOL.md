# IDEA-20261109-0b50ea — 0b50ea Cartier defect vs zeta

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `unexamined`; recorded disposition: YAML status: proposed, approved_by: null; wave tag [adaptation] (wave lead 5); PR #3242 OPEN)
**Tier**: live (unexamined) — imported live record; not curated by mythos-run-rho
**Column**: LIFT · **Evidence strength**: none ·
**pcc**: unverified · **worker**: W7 ·
**PR**: 3242 (OPEN)
**Converted**: 2026-12-20
**Status**: `unexamined` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

The Cartier defect delta(P) of the algebraic third-kind form w_P is claimed to equal (1-A)(c(P)-c_0) with c the finite-field zeta, and the interpolation degree of k->delta(kP) is predicted to be generic (>= N-3).

## Why this verdict (as recorded)

Neither prediction was run: the Cartier computation needs Sage and nothing in /home/user/crypto reproduces it. Context only: the closed families 'only homomorphic section is prime-to-p torsion' (LEAD-TRF-padic-canonical-section, closed, proof, crypto:research/ecdlp_subexp_ideas_20261110/README.md) and the full-rank low-degree sweep (LEAD-EXO-low-degree-query-lower-bound, 0/12 mismatches) make a null overwhelmingly likely, but they test different functions. Related toy run today on the c function itself: see IDEA-20261109-410419.

## Cheapest next test (as recorded)

Sage, 20 prime-order curves p<=2^12 with N<p (half j=0): delta(kP) by C(f dx)=(d^{p-1}f/dx^{p-1})^{1/p} dx, affine fit of delta against c(P), interpolation degree of k->delta(kP), hybrid spectrum; hours of Sage coding, seconds of compute.

## Exponent delta / distance to rho (as recorded)

0 (self-declared) / not quantified

## Sources checked (as recorded)

- ideas-corpus:ledger/proposals/IDEA-20261109-0b50ea.yaml
- ideas-corpus:ideas/fable2-20261109-cohomology.md
- crypto:research/ecdlp_subexp_ideas_20261110/README.md
- crypto:research/prime_field_lead_assessment_20261107/atlas_survey.md
- crypto:research/lead_sweep_20261110/LEAD-EXO-low-degree-query-lower-bound/RESULT.md

## Notes (as recorded)

Lead mapped to LEAD-ICP-pkm-tower-algebraic-oracle (open_blocked) looks arbitrary: the mechanism is differential-form cohomology, unrelated to the PKM tower. | research-kb MCP and ecdb not available in this container (grep only); crypto-autoresearcher atlas is vault-encrypted and unread

## Redteam (as recorded)

redteam: none recorded

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
