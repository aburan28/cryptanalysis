# Pre-Registered Predictions (`PRIME-CHARACTER-TENSOR-RANK-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Kloosterman Square-Root Cancellation):** Across all `48` curves (`12..18b`) and `768` total `(curve, a, b)` twisted elliptic Kloosterman sums, `max |K_E(a, b)| / sqrt(p)` remains bounded below `6.0` (consistent with the Weil/Bombieri $O(\sqrt{p})$ ceiling) with zero bit-length growth trend across `12..18b` (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* If any curve class (`j = 0`, `j = 1728`, or `generic`) exhibits normalized $|K_E(a, b)| / \sqrt{p}$ growing as $p^{\epsilon}$ with fitted log-log slope $> 0.15$ or exceeding $10.0$ `[pcc:unverified]`.

- **P2 (Discrete-Log Character Pseudorandomness):** Across all `48` curves (`12..18b`), the exact full-spectrum normalized maxima $M_C(E) = \max_{u \ne 0} |C_E(u)| / \sqrt{N}$ and $M_D(E) = \max_{a, u \ne 0} |D_E(u, a)| / \sqrt{N}$ match the `random_permutation_null` within `[0.85, 1.15]` ratio of geometric means and scale as $O(\sqrt{\ln N})$ with $M / \sqrt{\ln N} \in [0.85, 1.45]$ (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* If $M_C(E)$ or $M_D(E)$ exceeds `1.5x` the matched `random_permutation_null` mean or shows power-law growth $N^{\delta}$ ($\delta > 0.10$) `[pcc:unverified]`.

- **P3 (Multiplicative-Group Positive Control Calibration):** On all `48` matched primes $p$, the exact same Bluestein FFT detector recovers `u* = (p - 1)/2` on $\mathbb{F}_p^*$ with exact full-cycle coherence `|C_mul_full(u*)| = p - 1` (`100.0%`, ratio `1.000000`) and punctured coherence `|C_mul(u*)| = p - 2`, separating from the matched permutation null by `> 50 sigma` at every bit-length `12..18b` (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any curve with coherence error $> 10^{-4}$ or separation `< 50 sigma` `[pcc:unverified]`.

- **P4 (Planted Arithmetic Progression Detection):** On all `70` `(curve, B)` cells of the `planted_group_ap` homogeneous tensor (`14` curves $\times$ `5` sizes $B \in \{16, 24, 32, 48, 64\}$), the Strassen commutator rank is identically `0`, flattening rank equals $B - 1$, and real Gram top-1 energy fraction $\sigma_1^2 / \sum \sigma_i^2$ exceeds `2.5x` the matched `random_x` tensor in the dense regime (`10..11b`, $B = 64$) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any nonzero Strassen commutator on `planted_group_ap` or failure to separate its Gram concentration from `random_x` `[pcc:unverified]`.

- **P5 (Natural `E(F_p)` Tensor Non-Commutativity & Null Equivalence):** Across `interval_x`, `qr_coset_x`, and `random_x` (both homogeneous $T_E$ and target-shifted $T_E^{(Q)}$), relation density matches Poisson $\text{nnz} \approx B^3 / N$ (ratio within `[0.7, 1.3]` when expected $\text{nnz} \ge 20$), flattening ranks and Strassen commutator lower bounds match the exact-`nnz` `random_sparse_tensor_null` within `10%`, and in the dense regime (`10..11b`, $B \in \{48, 64\}$) Strassen's commutator bound strictly exceeds flattening rank (`R_lb / rank(T_(1)) >= 1.25`, reaching `~1.35..1.50x`), falsifying commutative low-rank AP factorization (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* If any natural factor-base family reduces $R_{\text{lb}}(T_E)$ below `0.75x` of the `nnz`-matched `random_sparse_tensor_null` or collapses the Strassen commutator rank to `<= 0.1 * r` `[pcc:unverified]`.

- **P6 (Matched Pollard $\rho$ Pricing & Lean 4 Formalization):** All `192/192` matched $W = 16$ cycle-free Pollard $\rho$ instances (`12..18b`) solve and verify `[x_rec]P == Q` with $S_\rho \in [1.0, 2.0]$, strictly dominating $m = 3$ bilinear relation search at every bit-length above `12b`; and `lean/CharacterTensorRank.lean` compiles cleanly under `leanprover/lean4:v4.34.1` with `>= 32` theorems, `0 sorry`, and standard axioms only (`[pcc:unverified]`).
