# IDEA-20261109-b43920 — b43920 Bilinear section presentation

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `unexamined`; recorded disposition: YAML status: proposed, approved_by: null; wave tag [adaptation] (wave lead 4); PR #3187 OPEN)
**Tier**: live (unexamined) — imported live record; not curated by mythos-run-rho
**Column**: ORACLE · **Evidence strength**: none ·
**pcc**: unverified · **worker**: W7 ·
**PR**: 3187 (OPEN)
**Converted**: 2026-12-20
**Status**: `unexamined` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Keep the L((m+1)O) section coefficients as unknowns (MinRank / support-minors style) instead of a determinant, to test whether the F4 wall degree at a mu_B base moves by more than 1.

## Why this verdict (as recorded)

No run for this exact presentation exists in /home/user/crypto (grep for the id and mechanism returns nothing). Nearby closures say presentation changes mostly rename the same degree: L3 digit lab Theorem F (first-fall lower bound for unsplit presentations; checker 'sound with gaps'), factor-base encyclopedia A10 e-ring/power-sum presentations FAILED ('shared-factor syzygy'), closure-ledger A9 BKK presentation choice 'ruled out as an exponent lead' (desk). None of these tests a bilinear presentation, so the verdict stays unexamined.

## Cheapest next test (as recorded)

F4 (groebner_compare in the crypto repo or msolve on a CPU host) at B in {7,13,19}, smallest calibration prime p=1 mod B, 20 decomposable + 20 random targets, D_wall for bilinear vs determinant presentation (hours of coding, minutes to hours of F4).

## Exponent delta / distance to rho (as recorded)

0 (self-declared) / not quantified; PKM tower m=8 sits at E~0.43 if D(8,3)=9 vs >=0.65 if >=10 (research/prime_leads_chase_20261113/README.md), this presentation is not placed on that scale

## Sources checked (as recorded)

- ideas-corpus:ledger/proposals/IDEA-20261109-b43920.yaml
- ideas-corpus:ideas/mythos-20261109-port-more.md
- crypto:research/prime_leads_chase_20261113/README.md
- crypto:docs/ic/factor-base-encyclopedia/README.md
- crypto:research/prime_field_ic_closure_20261112/closure-ledger.md

## Notes (as recorded)

The hosted harness 'groebner_compare' is also in the crypto repo root; no F4 binary was run here. Not a flagship: the live exponent question is D(8,3) of the Kummer tower. | research-kb MCP and ecdb not available in this container (grep only); crypto-autoresearcher atlas is vault-encrypted and unread

## Redteam (as recorded)

redteam: none recorded

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
