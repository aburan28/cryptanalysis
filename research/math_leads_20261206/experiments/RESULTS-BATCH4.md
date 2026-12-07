# math_leads — batch 4 results

Exploratory runs of `BATCH4-EXPERIMENTS.md` (Sage/PARI/Python, single runs,
public synthetic parameters, no speed claim). Verdicts per each lead's own
gate. All claims are unverified assertions [pcc:unverified].

| # | Verdict | What was measured |
|---|---------|-------------------|
| Z0 | **SUPPORT (enabler)** | All 751 interval-base logs recovered via PARI `elllog` in 8.2 s (~11 ms each), 50/50 verified by scalar multiplication; saved as `results-b4/logs.json`. |
| Z1 | **KILL (clean negative)** | Additive-energy closure of S_log = ±(L+L): 401/10⁶ triples, rate 4.01e-4 vs uniform baseline 3.94e-4 — **enrichment 1.019**. The log-image pair-key set is additively indistinguishable from a random set; the BSG-based enrichment premise dies. |
| Z2 | **KILL (clean negative)** | Katz-convolution sparse DFT of the base indicator (2¹⁵ frequencies): E\|S_j\|² = 751.9 vs uniform prediction B = 751; variance 565 746 vs exponential prediction 564 001; max 8 343 far below B². The spectrum is flat — no spectral structure in the base indicator. |
| Z3 | **SUPPORT (signal found)** | Sixth-moment 3-coverage: mean reps 0.0981 vs Poisson λ = 0.0987 (mean matches), but **E[reps²] = 0.303 vs 0.108 (2.8×) and E[reps³] = 0.963 vs 0.129 (7.5×)**, max reps 6 (Poisson chance ≈ 1.4e-7 per target). The coverage distribution is heavily over-dispersed — representation counts cluster. The sixth-moment selection signal is real; ranking candidate bases by exact moments is the follow-up. |
| Z4 | **RECORDED (pricing bar)** | Crater step costs: Φ₃ j-step 0.12 ms; Vélu point transfer 7 062 µs/point in Sage (isogeny construction itself also measured). Even at an optimistic 100× C-speedup for degree-3 Vélu (~70 µs), a between-curve walk step costs ~10³× a relation-walk step (~15 ns). Every between-curve/Cl-torsor lead now carries an explicit bar: ≥10³× yield-per-step versus the single-curve walk, or it does not pay. |

## Batch-4 net effect

- Two clean kills (Z1 additive energy, Z2 Katz spectrum) remove two of the
  reassessment's top-ranked leads on their own gates; the Y5 enabler made
  them cheap to decide.
- One genuine signal (Z3 over-dispersion): the moment-based base-selection
  family survives and has its next experiment defined (rank interval bases by
  exact sixth moment, predict coverage excess).
- The between-curve leads carry a quantified pricing bar from Z4.

Raw logs: `results-b4/*.log`, enabler artifact `results-b4/logs.json`.
Scripts: `batch4/*.sage`.
