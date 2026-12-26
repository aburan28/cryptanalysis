# Zhang Appendix A.4 Gaussian-sum instrument: partial ladder and precision failure below eps = 2^-10

- **Status:** open
- **Kind:** resource limit (ladder); implementation gap (precision regime); measurement gap (incumbent unpriced)
- **Affected work:** `ecdlp-ideas/zhang-l-half-sphere-sums-20261216/zs5-gaussian-sum/` (PROTOCOL.md, RESULT.md, REVIEW.md), workspace model `docs/decompositions/zhang-sphere-sum/model.json` option `nodes.gaussian-sum.appendix-a-recursion`, workspace ACTIVE item ZS-5, cryptanalysis PR #3158
- **Next action owner:** ZS lane (unassigned after PR #3158)
- **Last updated:** 2026-12-22

## Problem

The preregistered ladder `s = 2..12` for the dimension prefactor of the paper's Appendix A.4 recursion was run only at `s = 1..3`, because one `s = 3` cell takes about 25 minutes and the `s = 4` stretch cell hit its 3600 s limit with no output; and the instrument returns silent wrong values for `eps <= 2^-11` (outside the frozen cells), so the model option's own kill wording on `s = 2..12` cannot be claimed and the instrument cannot be used at small eps. [pcc:unverified]

## Evidence and uncertainty

- **Observed:** 18 cells at `s = 1..3`, `eps = 2^-2, 2^-4`, 3 replicates, all agreeing with direct enumeration to 4.3e-15 (`results.jsonl`, sha256 `48e5a1c03d16fbecfb968c4782e98699910f2970ebdf7c29122560873d7c1864`); OLS `log2(ring ops per level) = 11.325 + 6.177 s`, 95 percent half-width 0.075, lack-of-fit F(1,15) = 25.5; `s = 4` censored (bench record `20261222T0041Z-zhang-zs5-gaussian-sum-s4-stretch`); reviewer probes with relative error 1.0 in 8 of 12 runs at `s = 1`, `eps = 2^-11..2^-16`, and 0.56 at `s = 2`, `eps = 2^-12` (REVIEW.md C5). [pcc:unverified]
- **Derived or proved:** the paper's own counts give a floor of `2^s (2^(s+1)-1) 2^(2s+1)` operations per level, 4.16 bits per unit `s`, 42.0 bits at `s = 10` (REVIEW.md C4). Hypotheses: one operation per half translate, A.4 as written. [pcc:unverified]
- **Suspected explanation:** for the precision failure, unknown; the reviewer's extra guard bits do not repair it, so it is not plain rounding. For the ladder, the measured `2^(6.2 s)` cost itself.
- **Missing capability:** a sampled-T-call mode of the instrument (count one level on a sample of calls) to reach `s = 4, 5` in minutes; a priced direct arm and an external theta evaluator (FLINT `acb_theta` or PARI, not installed).
- **What this evidence does not establish:** any statement about `s >= 4`, the asymptotic constant, or the `(s+1)^(s+1)` comparator (a formula in no stated unit); nothing about the paper's `2^O(s)` form beyond its consistency with the data.

## What would unblock it

- [ ] Sampled-T-call ladder at `s = 4, 5` with the same counters, bench-recorded, giving five distinct `s` values and a lack-of-fit test.
- [ ] Diagnosis of the `eps <= 2^-11` failure with a unit test that fails before the fix and passes after; direct enumeration as the control.
- [ ] Direct arm priced in ring operations per point on the same rows.

Meeting the first two conditions would license the model option's kill wording or refute it; the third makes the incumbent comparison a measurement rather than a formula.

## Next discriminating step

- **Action or proof obligation:** add `--sample-calls N` to `suite/examples/zhang_gaussian_sum.rs`, run `s = 4, 5` at `eps = 2^-2`, 3 replicates, under a bench record.
- **Inputs and controls:** frozen seeds (`seeds.json`), direct enumeration where feasible, the `s = 1..3` cells as the overlap check.
- **Execution limits and stop condition:** about 10 minutes of CPU; stop if a sampled cell exceeds 15 minutes.
- **Outcomes and next actions:** slope interval on five points excluding 3 bits per `s` licenses the model kill; a slope falling toward the 4.16 floor changes the intercept story, not the acceptance (already excluded).
- **Recheck trigger:** the sampled mode landing, or an installed external theta evaluator.

## Resolution and history

- 2026-12-22: opened after the red-team review of ZS-5 (REVIEW.md). Unresolved.
