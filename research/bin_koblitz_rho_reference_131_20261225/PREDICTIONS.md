# Preregistered Predictions: Wave 62B Matched Koblitz Rho Reference & `ECC2K-130` Audit (`BIN-KOBLITZ-RHO-REFERENCE-131-20261225`)

Frozen in Commit 1 before any Rust or Lean 4 implementation is written or executed. All numerical predictions carry `[pcc:unverified]`.

## Predictions

- **P1 (Panel 1 Exact `sqrt(2n)` Koblitz Reduction & `100%` Replay Verification):**
  Across $E_0(\mathbb{F}_{2^n})$ for $n \in \{23, 29, 37, 43\}$ (`32` targets/size, `512` total live solves), `100.0%` (`512/512`) verify `[k_rec]G == Q`, `100.0%` (`512/512`) pass independent unbatched DP-trail replay certificates, exact-seed A/A replays are bit-identical (`ratio = 1.000000`), and alternating wall-time A/A drift stays `<= 1.0%`. Pooled step reduction `plain_parallel_rho / signed_frob_strong_rho` tracks $\sqrt{2n}$ (`~6.78x, 7.62x, 8.60x, 9.27x`) within `[0.80, 1.25] * sqrt(2n)` at every rung, while `negation_only_rho` tracks $\sqrt{2} = 1.414x$ (`confidence: 0.94`) `[pcc:unverified]`.

- **P2 (Panel 1 Canonical `W = 32 -> 64 -> 1024` Batched Step-Pricing Drop):**
  Pricing the identical $\langle -1, \tau \rangle$ strong Koblitz walk with Montgomery batching across `W = 32 -> 64 -> 1024` preserves exact `1.0000` step parity between Arm 3 (`W = 32`) and Arm 4 (`W = 1024`) while cutting `finv/step` by `32x` (`1/32 -> 1/1024`) and reducing canonical EEA-priced `fmul/step` ($5 + (I - 3)/W$, $I = 180$) from `10.531 fmul/step` at `W = 32` to `7.766 fmul/step` at `W = 64` and `5.173 fmul/step` at `W = 1024` (`2.036x` step-cost reduction, strictly widening Table A's IC-to-rho gap by `~2.0x`), with Itoh–Tsujii raw `fmul/step` converging cleanly to `5.004..5.005 fmul/step` (`confidence: 0.98`) `[pcc:unverified]`.

- **P3 (Panel 2 `ECC2K-130` Exact Dual-Basis Isomorphism & `>= 3x..10x` `ONB-II` Canonicalisation Speedup):**
  On `ECC2K-130` ($E_0(\mathbb{F}_{2^{131}})$), all `512/512` (`100.0%`) dual-basis isomorphism checks $\Phi: \text{Poly131} \leftrightarrow \text{ONB131}$ pass (`+`, `*`, `^2 = rotl_131`, and curve equation $y^2 + xy = x^3 + 1$), and `canon_onb131` (exact minimal cyclic rotation) outperforms `canon_poly131` (exact 130-squaring polynomial chain) by `>= 5x` (exceeding the `>= 3x..10x` target) with `0` mismatches against exhaustive 131-rotation scan (`confidence: 0.96`) `[pcc:unverified]`.

- **P4 (Panel 2 Live `131`-Bit `ECC2K-130` Walk Integrity & Reference Projection):**
  The live `ECC2K-130` signed-Frobenius walks (`W = 64` and `W = 1024`, `524,288` total live `131`-bit EC steps at DP density $2^{-14}$) verify `100.0%` (`1,088/1,088`) on-curve final points, `100.0%` (`512/512`) strict $\langle -1, \tau \rangle$-equivariance (`step(tau^j(P)) == tau^j(step(P))` and `step(-P) == -step(P)`), `100.0%` independent DP-trail replay certificates on all emitted DPs (`>= 15` DPs observed vs `32.0` expected), and anchor the canonical `ECC2K-130` matched rho reference at `~2^{60.81}` steps $\times$ `~5.17..5.50 fmul/step` (`~2^{63.2..63.3}` canonical `fmul`) (`confidence: 0.97`) `[pcc:unverified]`.

- **P5 (Panel 3 Prime-Field $E(\mathbb{F}_p)$ Batch-Pricing Parity & `Omega(sqrt(N))` Invariance):**
  Across `8` prime-order curves (`24..36b`, `256` solves across `W in {16, 32, 64, 1024}`), `256/256` (`100.0%`) verify `[k_rec]G == Q`, `64/64` (`100.0%`) exhibit exact `0`-diff `step_count` invariance across all four batch widths, instrumented `fmul/step` drops cleanly from `7.688` (`ops30`) / `10.813` (`ops80`) at `W = 16` to `6.026` / `6.075 fmul/step` at `W = 1024`, and the empirical OLS log-log scaling slope stays within `[0.45, 0.55]` (`Omega(sqrt(N))` strictly unchanged) (`confidence: 0.98`) `[pcc:unverified]`.

- **P6 (Panel 4 Zero-Dependency Core Lean 4 Formalization):**
  `lean/BinKoblitzRhoReference.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 55` constructive proved theorems, `0 sorry`, and standard axioms only (`confidence: 0.99`) `[pcc:unverified]`.
