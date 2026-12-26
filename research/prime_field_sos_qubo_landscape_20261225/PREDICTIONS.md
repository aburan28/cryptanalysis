# Pre-Registered Predictions (`PRIME-SOS-QUBO-LANDSCAPE-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Zero Neighbor Autocorrelation & White-Noise Walsh Spectrum on `E(F_p)`):** Across all `32` prime-order curves (`b in {10, 12, 14, 16}`) and all `4` coordinate potentials (`l1_torus_x`, `hamming_x`, `l2_xy`, `residue_s3`), mean 1-bit-flip autocorrelation satisfies `|rho_1| < 0.05` (consistent with `0.000` white noise) and mean Walsh–Hadamard degree satisfies `|d_W - b/2| < 0.35`, with no smoothing trend as `b` grows (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* If any prime-order coordinate potential achieves `mean rho_1 > 0.15` or shifts mean Walsh degree below `0.40 * b` consistently across `b = 10..16` `[pcc:unverified]`.

- **P2 (Exponential Local-Minima Explosion & Vanishing Basin of `k*`):** On continuous-valued prime-order potentials (`l1_torus_x`, `l2_xy`, `residue_s3`), the strict local-minima ratio `M_loc / (2^b / (b + 1))` concentrates tightly around `1.00` (mean within `[0.90, 1.10]` at `b in {10, 12, 14, 16}`), while exact steepest-descent basin fraction `|Basin(k*)| / 2^b` decays exponentially at `O(b / 2^b)` (falling below `0.005` by `b = 14` and `< 0.001` by `b = 16`) (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* If any coordinate potential suppresses `M_loc / (2^b / (b + 1))` below `0.50` or maintains `|Basin(k*)| / 2^b > 0.05` at `b = 14..16` `[pcc:unverified]`.

- **P3 (Panel 1 Positive Control Calibration):** On `anomalous_psi_hamming` (`#E(F_p) = p` via Smart's $p$-adic lift) and `convex_qubo_ctrl` across `b in {10, 12, 14, 16}`, exact `M_loc = 1` on `100%` of instances, mean `rho_1 > 0.80` (`1 - 2/b` on `anomalous_psi_hamming`), and `100.0%` single-start steepest-descent recovery in `<= b` steps (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any instance of `anomalous_psi_hamming` or `convex_qubo_ctrl` with `M_loc != 1` or recovery `< 100%` `[pcc:unverified]`.

- **P4 (Panel 2 Positive Control Calibration & Prime-Order SoS/GW Null):**
  - On `planted_ising_ferromagnet`, `planted_maxcut_ctrl`, and `anomalous_psi_hamming` (`b in {6, 8, 10, 12}`), Degree-2 Lasserre SDP + Goemans–Williamson rounding achieves `> 95%` (target `100.0%`) exact ground-state `s*` recovery and top-eigenvector overlap `> 0.95` in $O(b^3)$ time (`[pcc:unverified]`).
  - On prime-order $E(\mathbb{F}_p)$ (`32` curves, `b in {6, 8, 10, 12}`, both Degree-2 and Degree-4 Lasserre relaxations), Goemans–Williamson exact recovery probability matches the uniform guess baseline `1 / 2^b` (aggregated binomial `|Z| < 2.5`), mean top-eigenvector overlap scales as random unit-sphere projection $O(1/\sqrt{b})$ (no alignment with `s*`), and degree-`<= 2` Walsh variance fraction $\eta_2$ decays exponentially as $O(b^2 / 2^b)$ (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* If Degree-2 or Degree-4 Lasserre rounding on prime-order $E(\mathbb{F}_p)$ exceeds `1 / 2^b` with `Z > 3.5` across `b = 8..12` or maintains overlap `> 0.70` at `b = 12` `[pcc:unverified]`.

- **P5 (Live `SA` & `PT` $\Theta(N)$ Scaling vs Matched `W = 16` Pollard $\rho$ $\Theta(\sqrt{N})$):** Across `12..18b` (`24` prime-order curves, `48` targets), steepest-descent restarts, Simulated Annealing (`SA`), and `8`-replica Parallel Tempering (`PT`) all exhibit OLS log-log scaling exponents in `[0.85, 1.15]` (consistent with `1.00`, blind $\Theta(N)$ search), whereas matched `W = 16` cycle-free Pollard $\rho$ verifies `48/48` (`100%`) solves with OLS exponent in `[0.42, 0.58]` (consistent with `0.50`, $\Theta(\sqrt{N})$), outperforming `SA`/`PT` by `> 100x` by `18b`; meanwhile the exact same `SA`/`PT`/`SD` code solves `anomalous_psi_hamming` and `convex_qubo_ctrl` in `O(b)` / `O(b log b)` evaluations (`100%` solved) (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* If `SA` or `PT` achieves an OLS scaling exponent `< 0.75` on prime-order `E(F_p)` across `12..18b` `[pcc:unverified]`.

- **P6 (Core Lean 4 Formalization):** `lean/SosQuboLandscapeObstruction.lean` builds cleanly under `leanprover/lean4:v4.34.1` with zero external dependencies, `>= 35` theorems, `0 sorry`, `0 axiom`, `0 native_decide`, and standard core axioms only (`[pcc:unverified]`).
