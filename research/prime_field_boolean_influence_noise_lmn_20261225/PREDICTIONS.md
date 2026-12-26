# Pre-Registered Predictions (`PRIME-BOOLEAN-INFLUENCE-NOISE-LMN-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Panel 1A & 1B Positive Controls — Instrument Sensitivity):**
  - Exact Parseval error `< 1e-12` and direct-vs-Fourier influence discrepancy `< 1e-12` on `100%` of control instances (`b in {10, 12, 14, 16}`) `[pcc:unverified]`.
  - Control 1A: `junta3_mux` achieves $I[f] = 1.500$, $\mathrm{Stab}_{0.9} = 0.855$, $W^{\le 2} = 1.000$, and `LMN` accuracy `>= 99%`; `majority` achieves $I[f] \approx \sqrt{2b/\pi} \ll b/2$, $\mathrm{Stab}_{0.9} > 0.70$, $W^{\le 2} > 0.60$, and `LMN` accuracy `>= 85%`; `ltf_weighted` and `mod_linear_msb` achieve $I[f] \ll b/2$, $\mathrm{Stab}_{0.9} > 0.75$, $W^{\le 2} > 0.65$, and `LMN` accuracy `>= 85%`; Goldreich–Levin detects `>= 1` heavy character above $\tau(b) = 4\sqrt{b/2^b}$ on `100%` of controls `[pcc:unverified]`.
  - Control 1B (Live Anomalous `#E(F_p) = p` Smart Lift): `87,040/87,040` (`100.0%`) exact $k_{\text{smart}} == k$ recovery across `b in {10, 12, 14, 16}`, exact `1`-junta spectrum $\mathrm{Inf}_{b-1} = 1.000000$, $I[f] = 1.000000$, $\mathrm{Stab}_{0.9} = 0.900000$, $W^{\le 1} = 1.000000$, and `100.0%` held-out `LMN` accuracy `[pcc:unverified]`.
  - *Instrument failure threshold:* Any Parseval error `>= 1e-12`, any Smart-lift mismatch, or any Control 1A/1B `LMN` held-out accuracy `< 85%` `[pcc:unverified]`.

- **P2 (Panel 2A — Uniform Per-Bit Influences & Maximal Total Influence on Prime-Order `E(F_p)`):**
  - Across `24` prime-order curves (`b in {10, 12, 14, 16}`) and `5` predicates (`120` exact `2^b` spectra, Parseval `< 1e-12`), every bit position $i = 0, \dots, b-1$ satisfies $\mathrm{Inf}_i(f) = 0.500 \pm O(2^{-b/2})$ with zero MSB/LSB/middle-bit concentration, and normalized total influence $I[f]/(b/2)$ matches `1.000` with `max |pooled Z| < 2.0` across all `5` predicates against the `20x` matched random-function null `[pcc:unverified]`.
  - *Falsification of obstruction / positive lead:* Any predicate with pooled `|Z| >= 3.0` on $I[f]/(b/2)$ or any bit position $i$ showing systematic influence concentration deviating from `0.500` by `>= 3 sigma` across curves `[pcc:unverified]`.

- **P3 (Panel 2B — Noise Sensitivity on Prime-Order `E(F_p)`):**
  - For all $\rho \in \{0.5, 0.8, 0.9, 0.95\}$, prime-order `E(F_p)` noise stability $\mathrm{Stab}_\rho(f)$ matches the exact random-function baseline $((1+\rho)/2)^b$, noise-operator energy $\|T_\rho f\|_2^2 = \mathrm{Stab}_{\rho^2}(f)$ matches $((1+\rho^2)/2)^b$, and distinct-point stability $\mathrm{Stab}_\rho^{\neq}(f)$ collapses to `0.000 +/- O(2^{-b/2})` with `max |pooled Z| < 2.0` across all `(predicate, rho)` pairs `[pcc:unverified]`.
  - *Falsification of obstruction / positive lead:* Any `(predicate, rho)` with pooled `|Z| >= 3.0` excess noise stability over random Boolean functions `[pcc:unverified]`.

- **P4 (Panel 2C — Exponentially Decaying Low-Degree Fourier Weight $W^{\le d}[f]$):**
  - For all $d \in \{1, 2, 3, 4\}$, $W^{\le d}[f]$ matches the exact binomial fraction $\sum_{j \le d} \binom{b}{j} / 2^b$ (`max |pooled Z| < 2.0`), decaying exponentially from `b = 10` to `b = 16` (e.g. $W^{\le 2}$ drops from `~0.0547` at `10b` to `~0.00209` at `16b`), and $\max_S |\hat{f}(S)|$ matches the random-function extreme-value null `[pcc:unverified]`.
  - *Falsification of obstruction / positive lead:* Any `(predicate, d)` with pooled `|Z| >= 3.0` excess low-degree spectral weight `[pcc:unverified]`.

- **P5 (Panel 3 — Live `LMN` Coin-Flip Barrier & Zero Goldreich–Levin Heavy Characters vs `W = 16` Pollard $\rho$):**
  - Across `16` prime-order curves (`b in {10, 12, 14, 16}`) and `5` predicates (`80` instances each in $O(b^2)$ and $O(2^{b/2})$ training regimes), live degree-`2` `LMN` held-out accuracy equals **`50.0%`** (`|mean_acc - 0.50| < 0.01`, `max |pooled Z| < 2.0`), exact **`0`** Fourier coefficients exceed Goldreich–Levin threshold $\tau(b) = 4\sqrt{b / 2^b}$ (and live GL tree-pruning extracts `0` heavy characters vs `100%` recovery on controls), while **`64/64`** matched $W = 16$ Pollard $\rho$ solves verify `[k_rec]G == Q` with $O(\sqrt{N})$ OLS step slope in `[0.42, 0.58]` `[pcc:unverified]`.
  - *Falsification of obstruction / positive lead:* Any predicate achieving held-out `LMN` accuracy `>= 52%` (`|Z| >= 3.0`) or `>= 1` Goldreich–Levin heavy coefficient above $\tau(b)$ `[pcc:unverified]`.

- **P6 (Panel 4 — Constructive Core Lean 4 Formalization):**
  - `lean/BooleanInfluenceNoiseLmn.lean` builds cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 55` proved theorems, `0 sorry`, and standard axioms only (`propext`, `Quot.sound`, `Classical.choice` at most), proving exact Parseval, influence-degree, noise-stability Fourier, `LMN` $L_2$ and disagreement lower bounds, and Goldreich–Levin heavy-hitter cardinality bounds `[pcc:unverified]`.
