# Preregistered Predictions: `PRIME-WAGNER-KTREE-GENERALIZED-BIRTHDAY-NONLOCALITY-EC-20261225` (`EXP-PWAG-001`)

All predictions below are preregistered prior to implementation and execution. Every empirical target carries `[pcc:unverified]`.

## P1 — Panel 1: Live Wagner `4`-Tree & `8`-Tree Sub-Rho Positive Control A (`F_2^b` & `Z/pZ`)
- **P1.1:** `wagner_4tree_xor` (`12b..27b`), `wagner_8tree_xor` (`12b..27b`), and `wagner_4tree_modp` (`12b..27b`, and `12b..24b` sub-range) each achieve `16/16` (`100.0%`) exact zero-sum solutions (`0` verification failures) [pcc:unverified].
- **P1.2:** OLS $\log_2(\text{ops})$ vs $b$ scaling slopes satisfy:
  - `wagner_4tree_xor`: $\alpha \in [0.29, 0.38]$ ($\approx 0.33 \ll 0.50$) [pcc:unverified].
  - `wagner_4tree_modp`: $\alpha \in [0.29, 0.38]$ ($\approx 0.33 \ll 0.50$) [pcc:unverified].
  - `wagner_8tree_xor`: $\alpha \in [0.21, 0.30]$ ($\approx 0.25 \ll 0.50$) [pcc:unverified].
  - Matched `birthday_2list_xor` and `birthday_2list_modp`: $\alpha \in [0.46, 0.54]$ ($\approx 0.50$) [pcc:unverified].
- **P1.3:** At `24b..27b`, `wagner_8tree_xor` beats matched `2`-list birthday by `> 30x` in list-size / memory (reaching `> 80x..100x` at `27b`) and `> 15x..30x` in total counted operations [pcc:unverified].

## P2 — Panel 2: Live Wagner `4`-Tree `x`-Coordinate Zero-Sum on $E(\mathbb{F}_p)$ Positive Control B
- **P2.1:** Across all `20` prime-order curves (`12b..21b`), live Wagner `4`-Tree finds `20/20` (`100.0%`) exact $x$-coordinate zero-sums $(x(P_1)+x(P_2)+x(P_3)+x(P_4)) \bmod p = 0$ with sub-rho OLS slope $\alpha \in [0.28, 0.39]$ ($\approx 0.33 \ll 0.50$) [pcc:unverified].
- **P2.2:** Across all harvested $x$-zero-sums (`> 200` total across the `20` curves), `0` (`0.0%`) satisfy the actual elliptic-curve group zero-sum $P_1 +_E P_2 +_E P_3 +_E P_4 = \mathcal{O}$ [pcc:unverified].

## P3 — Panel 3: Cold $E(\mathbb{F}_p)$ Non-Locality, Prefix Destruction, Tree Failure & Davenport Constant
- **P3.1 (Panel 3A — `28,000` Conditioned Pairs):**
  - $\mathbb{F}_2^b$ XOR low-$t$-bit suffix preservation: exact `1.0000` (`100.00%`, `28,000/28,000`) across $t \in \{3, 4, 5, 6\}$ [pcc:unverified].
  - $\mathbb{Z}/p\mathbb{Z}$ modular preservation: unsigned small-prefix $\ge 0.49$ ($\approx 50.0\%$), centered same-width $\approx 75.0\%$, centered half-width exact `1.0000` (`100.00%`) across $t \in \{3, 4, 5, 6\}$ [pcc:unverified].
  - Cold $E(\mathbb{F}_p)$ low-$t$-bit suffix AND top-$t$-bit small-$x$ prefix: both collapse to uniform random $2^{-t}$ (`0.125, 0.0625, 0.03125, 0.015625` within $|Z_{\text{unif}}| < 3.0$ per $t$-stratum), yielding a $> 100\sigma$ collapse below $\mathbb{Z}/p\mathbb{Z}$ ($50\%$) and $\mathbb{F}_2^b$ ($100\%$) [pcc:unverified].
- **P3.2 (Panel 3B — `28` Cold Curves `12b..18b`):**
  - Filtered $O(N^{1/3})$ Wagner `4`-Tree yields `0/28` cold EC group collisions [pcc:unverified].
  - Unfiltered Level-2 collision rate matches generic birthday $|L_{01}| \cdot |L_{23}| / N$ with zero tree amplification [pcc:unverified].
  - Prefix-prediction `AUC` lands in `[0.47, 0.53]` ($\approx 0.50$) and bias-corrected `MI_bc <= 0.01` bits ($\approx 0.000$ bits) [pcc:unverified].
- **P3.3 (Panel 3C — Davenport Constant):**
  - On all `8` small prime-order curves, `N - 1` copies of $G$ contain exact `0` nonempty zero-sum subsequences while `N` copies sum to $\mathcal{O}$ (`D(E(F_p)) = N`), whereas `100.0%` of random `(b + 1)`-tuples in $\mathbb{F}_2^b$ contain a nonempty zero-sum (`D(F_2^b) = b + 1`) [pcc:unverified].

## P4 — Panel 4: End-to-End Live Benchmarks
- `cold_ec_pollard_rho_w16_neg` achieves `112/112` (`100.0%`) verified ECDLP recoveries (`[k_rec]G == Q`) across `28` cold curves (`12b..18b`) with OLS slope $\alpha \in [0.45, 0.56]$ ($\approx 0.50$) and $O(1)$ RAM, whereas `cold_ec_wagner_4tree_group_probe` achieves `0/28` sub-rho group collisions [pcc:unverified].

## P5 — Panel 5: Lean 4 Formalization
- `lean/WagnerKTreePrefixNonlocalityEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 120` public constructive theorems, `0 sorry`, `0 admit`, `0 axiom`, `0 native_decide`, and standard axioms `[propext, Quot.sound]` only [pcc:unverified].

## Falsification Criteria
The obstruction hypothesis is falsified if ANY of the following holds:
1. Cold $E(\mathbb{F}_p)$ low-$t$-bit suffix or top-$t$-bit small-$x$ prefix preservation exceeds $2^{-t} + 0.03$ with $Z > 5\sigma$ across `28,000` conditioned pairs.
2. Live $O(N^{1/3})$ Wagner `4`-Tree produces systematic sub-rho EC group collisions across the `28` cold curves exceeding $3\times$ generic $|L_{01}||L_{23}| / N$ with verified non-trivial discrete-log recovery.
3. Any positive control (Panel 1 or Panel 2) fails `100%` verification or fails to exhibit sub-rho OLS slope $< 0.40$ (invalidating the harness).
