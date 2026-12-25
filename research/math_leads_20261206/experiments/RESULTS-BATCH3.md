# math_leads — batch 3 results

Exploratory runs of `BATCH3-PLAN.md` (Sage/PARI, single runs, public
synthetic parameters, no speed claim). Verdicts per each lead's own gate.
All claims are unverified assertions [pcc:unverified].

| # | Verdict | What was measured |
|---|---------|-------------------|
| Y1/Y1b | **SUPPORT** | The reassessment's graph-of-ω class is real: the smallest non-scalar norm in O_K = Z[ω] is exactly 238 167 291 = (1−D_K)/4 (ω ∈ O_K \ Z[π], b=1). Z[π] itself has nothing below ~2.1e9 — the class lives in the maximal order only. |
| Y2 | **SUPPORT (headline)** | The norm-3 ideal class has exponent vector [1]: it GENERATES Cl(O_K). Crater cycle length = **11596 = h(O_K)** — a single cycle, with the two horizontal 3-isogeny directions (𝔭₃, 𝔭̄₃) traversing it in ± steps. The reassessment's "explicit Z/11596 torsor reachable by degree-3 Vélu steps" is confirmed: the entire isogeny class is one horizontal cycle. |
| Y4 | **KILL** | Multiplicative-subgroup base x³¹⁷¹=1: 0/200000 density hits (expected 1.48e-6), 0/200000 product-closure hits. The set is ~750× sparser than the pair-sum baseline; the cheap membership test cannot compensate. |
| Y5 | **SUPPORT (enabler)** | Factor-base discrete logs via PARI `elllog` BSGS: 200 of 751 interval-base targets logged in 2.3 s (~12 ms each), 20/20 verified by scalar multiplication. Logs are now a minutes-scale commodity — the additive-energy, Katz-convolution and sixth-moment leads (reassessment ranks #2/#3/#5) are unblocked. |
| Y6 | **RECORDED** | Bruin/Diem-style line relations on the p'=1009 quartic surrogate (c=185, 1132 points): the residual quadratic after a line through two curve points has both roots rational at rate 0.566 (conjugate-pair baseline ~0.5; exactly-one-root almost never, 2/1997). Mild excess over the conjugate baseline; the factor-base hit-rate comparison is still owed. |

## Batch-3 net effect

- The crater structure is now fully explicit: one 11596-cycle, generator
  norm-3 class, and the smallest genuine endomorphism degree ≈ 2.4e8. The
  between-curve leads (Cl-torsor walks, Cl-Fourier orbits) now have exact
  parameters to price against.
- The log enabler (Y5) unblocks three of the reassessment's top-ranked
  leads at minutes-scale cost.
- One kill (Y4, subgroup factor base).

Raw logs: `results-b3/*.log`. Scripts: `batch3/*.sage`.
