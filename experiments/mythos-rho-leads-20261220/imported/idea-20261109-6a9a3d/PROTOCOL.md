# IDEA-20261109-6a9a3d — Gowers U3 of log image of x<p^b

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `unexamined`; recorded disposition: status: proposed; class: barrier; lead LEAD-EXO-weak-class-instrument-calibration; lead_delta.kind: advances_next_action; PR OPEN)
**Tier**: live (unexamined) — imported live record; not curated by mythos-run-rho
**Column**: BARRIER · **Evidence strength**: none ·
**pcc**: unverified · **worker**: W6 ·
**PR**: 3237 (OPEN)
**Converted**: 2026-12-20
**Status**: `unexamined` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

U^3 statistic of the discrete-log image of coordinate factor bases F_beta={x<p^beta} against random and planted quadratic-Bohr sets.

## Why this verdict (as recorded)

Nothing in the repo computes U^3 of a factor-base log image. Closest are the F3 spectrum/energy study (U^2-level, null-matched, research/coord_spectrum_20261110/README.md, which states rule 3 does not bound U^3) and my toy for the sibling record dc7411 (orbit-sequence U3 on one size, inside the random band). Not run for this object.

## Cheapest next test (as recorded)

One curve with N<=2^12: enumerate kP, build A for beta in {0.3..0.6}, compute U^3 by N FFTs (Bluestein for non-power-of-2 N) against 20 random negation-closed subsets and a planted quadratic set; Rust, minutes.

## Exponent delta / distance to rho (as recorded)

0 (self-declared) / not quantified

## Sources checked (as recorded)

- ideas-corpus:ledger/proposals/IDEA-20261109-6a9a3d.yaml
- ideas-corpus:ideas/fable-20261109-barriers.md
- crypto:research/lead_sweep_20261110/LEAD-EXO-weak-class-instrument-calibration/RESULT.md
- crypto:docs/session-logs/2026-11-1{0..4}.md and research/{prime_field_ic_closure_20261112,prime_leads_chase_20261113,prime_ic_leads_20261110}: grep for IDEA-20261109-6a9a3d returned no hit anywhere in /home/user/crypto or /home/user/cryptanalysis
- crypto:research/coord_spectrum_20261110/README.md (F3 run, closed by rule 3)
- research-kb MCP and ecdb not available in this container; grep over /home/user/crypto and /home/user/cryptanalysis only; crypto-autoresearcher atlas is vault-encrypted and was not read.

## Notes (as recorded)

No result. Planned test was too heavy for pure Python at N<=2^16; only attempted analogue is dc7411. Related lead EXO-weak-class-instrument-calibration swept an additive-character statistic, AUC 0.37-0.52 (lead_sweep RESULT.md). All content [pcc:unverified].

## Redteam (as recorded)

redteam: none recorded

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
