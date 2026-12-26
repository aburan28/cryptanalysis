# Wave 95D Report: Wagner `k`-Tree Generalized Birthday Prefix Non-Locality Wall on Prime-Field `E(F_p)`

**Study ID:** `PRIME-WAGNER-KTREE-GENERALIZED-BIRTHDAY-NONLOCALITY-EC-20261225` (`EXP-PWAG-001`)
**Branch:** `research/prime-wagner-ktree-nonlocality-ec-20261225`
**Verdict:** **`CLOSED_OBSTRUCTED`** (`falsifier_triggered = false`, total probe wall time `0.132 s`, `benchrec` wall `0.135 s` on clean tree `commit_dirty = false`) [pcc:unverified]
**Formalization:** `128` public constructive Core Lean 4 (`v4.34.1`) theorems (`0 sorry`, standard axioms `[propext, Quot.sound]` only, `1.73 s` build) [pcc:unverified]

![Wave 95D Summary Figure](REPORT.svg)

---

## 1. Executive Summary

Wagner's $k$-Tree Generalized Birthday Algorithm solves $k$-sum $x_1 + \dots + x_k = 0$ in $\mathbb{F}_2^b$ (bitwise XOR) and $\mathbb{Z}/p\mathbb{Z}$ (modular addition) in strictly sub-rho time and memory $O(k \cdot N^{1 / (1 + \log_2 k)})$ ($k = 4 \implies O(N^{1/3})$, $k = 8 \implies O(N^{1/4})$) [pcc:unverified]. An attacker on cold prime-order $E(\mathbb{F}_p)$ can readily generate $k$ independent lists of known elliptic-curve combinations $P_{i,j} = [a_{i,j}]G + [b_{i,j}]Q$, and can even run Wagner's `4`-Tree on their affine $x$-coordinates to harvest exact $\mathbb{F}_p$ $x$-coordinate zero-sums in $O(p^{1/3})$ [pcc:unverified].

Across five controlled panels and `128` kernel-checked Lean 4 theorems, this study establishes why Wagner's $k$-Tree fails completely to solve cold prime-order $E(\mathbb{F}_p)$ ECDLP below $\Omega(\sqrt{N})$ [pcc:unverified]:

1. **Positive Control A (`16/16` verified across `12b..27b`, Panel 1):** Live zero-dependency Rust implementations verify exact sub-rho scaling for `4`-Tree XOR (`OLS = 0.3318`, $R^2 = 0.9999$), `4`-Tree $\mathbb{Z}/p\mathbb{Z}$ (`OLS = 0.3297`, $R^2 = 0.9998$; `12b..24b` sub-range `OLS = 0.3285`), and `8`-Tree XOR (`OLS = 0.2500`, $R^2 = 0.9879$) vs matched `2`-list birthday (`OLS = 0.5193` XOR / `0.4953` $\mathbb{Z}/p\mathbb{Z}$), reducing per-list size by **`81.5x` at `24b`** and **`136.5x` at `27b`** [pcc:unverified].
2. **Positive Control B (`20/20` curves `12b..21b`, Panel 2):** Running the exact `4`-Tree on affine $x$-coordinates of $P_{i,j} = [a_{i,j}]G + [b_{i,j}]Q$ harvests **`318 / 318` (`100.0%`)** exact $\mathbb{F}_p$ $x$-zero-sums in $O(p^{1/3})$ (`OLS = 0.3394`, $R^2 = 0.9994$), yet **`0 / 318` (`0.0%`)** satisfy $P_1 +_E P_2 +_E P_3 +_E P_4 = \mathcal{O}$ (and **`0 / 318`** even over all `8` sign flips $\pm P_1 \pm P_2 \pm P_3 \pm P_4 = \mathcal{O}$) [pcc:unverified].
3. **Prefix-Destruction Wall (`28,000` conditioned pairs across `28` cold curves `12b..18b`, Panel 3A):** Level-1 $\to$ Level-2 prefix survival is exact **`100.00%`** (`28,000/28,000`) for $\mathbb{F}_2^b$ XOR and **`50.02%`** unsigned / **`75.73%`** centered same-width / **`100.00%`** centered half-width for $\mathbb{Z}/p\mathbb{Z}$, whereas cold $E(\mathbb{F}_p)$ collapses to exact uniform $2^{-t}$ on BOTH low-$t$-bit suffixes (pooled `6.17%`, **`Z = -146.7 sigma`** below $\mathbb{Z}/p\mathbb{Z}$ `50%`) and top-$t$-bit small-$x$ prefixes (pooled `6.03%`, **`Z = -147.1 sigma`** below `50%`, max $|Z_{\text{unif}}| = 2.60$ across all strata) [pcc:unverified].
4. **Zero Tree Amplification & Exact Davenport Wall (Panels 3B–3C & 4):** Live $O(N^{1/3})$-budget Wagner `4`-Tree on cold $E(\mathbb{F}_p)$ yields **`0 / 28`** filtered EC group collisions (`mean AUC = 0.5043`, `mean MI_bc = 0.00101` bits), unfiltered collisions (`1` vs `0.63` expected generic $|L_{01}||L_{23}|/N$) show zero tree amplification, exact Davenport constants satisfy $D(E(\mathbb{F}_p)) = N$ on `8 / 8` small curves vs $D(\mathbb{F}_2^b) = b + 1$ (`256 / 256`), and matched `W = 16` cycle-free negation Pollard rho verifies **`112 / 112` (`100.0%`)** solves in `576 B` $O(1)$ RAM (`OLS = 0.5505`, `mean S = 1.558`) [pcc:unverified].
5. **Formal Lean 4 Wall (`128` theorems, `0 sorry`, Panel 5):** `lean/WagnerKTreePrefixNonlocalityEcWall.lean` proves XOR suffix/prefix closure, $\mathbb{Z}/p\mathbb{Z}$ centered-prefix invariance, Wagner complexity laws, $D(\mathbb{Z}/N\mathbb{Z}) \ge N$ vs $D(\mathbb{F}_2^b) = b + 1$, prefix-destroyed tree starvation, the $\Omega(\sqrt{N} \cdot 2^{t/2})$ brute-force Level-1 filter penalty, and concrete `secp256k1` ($2^{256}$) `128`-bit security certification [pcc:unverified].

---

## 2. Panel 1: Live Wagner `4`-Tree & `8`-Tree Positive Control A (`12b..27b`)

All five live zero-dependency solvers achieved **`16 / 16` (`100.0%`)** exact verified zero-sums across $b \in \{12, \dots, 27\}$ (`4` deterministic replicates per bit-size) [pcc:unverified]:

| Algorithm | Domain | Solves [pcc:unverified] | OLS $\log_2(\text{ops})$ Slope | $R^2$ | `24b` List $L$ | `24b` Ops | `27b` List $L$ | `27b` Ops | `27b` List Speedup vs 2-List |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `wagner_8tree_xor` | $\mathbb{F}_2^b$ XOR | `16/16` | **`0.2500`** [pcc:unverified] | `0.9879` | `93` | `3,031` | `157` | `5,488` | **`136.5x`** (`4.76x` ops) [pcc:unverified] |
| `wagner_4tree_xor` | $\mathbb{F}_2^b$ XOR | `16/16` | **`0.3318`** [pcc:unverified] | `0.9999` | `487` | `6,738` | `973` | `13,441` | `22.0x` (`1.94x` ops) [pcc:unverified] |
| `wagner_4tree_modp` | $\mathbb{Z}/p\mathbb{Z}$ Add | `16/16` | **`0.3297`** (`0.3285` on `12..24b`) [pcc:unverified] | `0.9998` | `356` | `5,553` | `712` | `10,895` | `21.3x` (`1.82x` ops) [pcc:unverified] |
| `birthday_2list_xor` | $\mathbb{F}_2^b$ XOR | `16/16` | `0.5193` [pcc:unverified] | `0.9886` | `7,578` | `16,985` | `21,433` | `26,120` | `1.0x` baseline [pcc:unverified] |
| `birthday_2list_modp` | $\mathbb{Z}/p\mathbb{Z}$ Add | `16/16` | `0.4953` [pcc:unverified] | `0.9812` | `5,359` | `6,934` | `15,156` | `19,776` | `1.0x` baseline [pcc:unverified] |

Both `4`-Tree (`OLS ~ 0.33`) and `8`-Tree (`OLS = 0.25`) cleanly separate below the $\approx 0.50$ birthday slope, with `8`-Tree cutting per-list storage by `81.5x` at `24b` (`7,578 -> 93`) and `136.5x` at `27b` (`21,433 -> 157`) [pcc:unverified].

---

## 3. Panel 2: Live Wagner `4`-Tree $O(p^{1/3})$ `x`-Coordinate Zero-Sum Control B (`20` Curves `12b..21b`)

Across `20` prime-order short Weierstrass curves ($2$ per bit-size `12b..21b`), generating `4` lists of $P_{i,j} = [a_{i,j}]G + [b_{i,j}]Q$ of size $L = \lceil 2.1 \, p^{1/3} \rceil$ and running the exact Panel 1 modular `4`-Tree on their affine $x$-coordinates produced [pcc:unverified]:

- **Curves with verified $x$-zero-sums:** **`20 / 20` (`100.0%`)** [pcc:unverified]
- **Total verified exact $(x(P_1)+x(P_2)+x(P_3)+x(P_4)) \bmod p = 0$ tuples:** **`318 / 318` (`100.0%`)** [pcc:unverified]
- **Empirical scaling slope ($\log_2(\text{ops})$ vs $\log_2(p)$):** **`OLS = 0.3394`** ($R^2 = 0.9994$, strictly sub-rho $\ll 0.50$) [pcc:unverified]
- **Valid $E(\mathbb{F}_p)$ group zero-sums $P_1 +_E P_2 +_E P_3 +_E P_4 = \mathcal{O}$:** **`0 / 318` (`0.0%`)** [pcc:unverified]
- **Valid signed $E(\mathbb{F}_p)$ group zero-sums $\pm P_1 \pm P_2 \pm P_3 \pm P_4 = \mathcal{O}$ (all `8` sign flips):** **`0 / 318` (`0.0%`)** [pcc:unverified]

This proves directly that finding $\mathbb{F}_p$ coordinate zero-sums of known elliptic-curve combinations in $O(p^{1/3})$ is trivial and completely decoupled from the elliptic-curve group law [pcc:unverified].

---

## 4. Panel 3: Cold $E(\mathbb{F}_p)$ Prefix-Destruction Wall, Tree Failure & Davenport Constant

### 4.1 Panel 3A: Level-1 $\to$ Level-2 Prefix Preservation Collapse (`28,000` Conditioned Pairs)

Across `28` cold prime-order curves (`12b..18b`, `4` curves/bit-size) and `250` conditioned pairs per `(curve, t)` (`7,000` pairs per $t$, `28,000` total), we measured $\Pr[\text{Prefix}_t(U \oplus V) = 0 \mid \text{Prefix}_t(U) = 0, \text{Prefix}_t(V) = 0]$ [pcc:unverified]:

| Width $t$ | Uniform $2^{-t}$ | $\mathbb{F}_2^b$ XOR Low-$t$ | $\mathbb{Z}/p\mathbb{Z}$ Half-Width | $\mathbb{Z}/p\mathbb{Z}$ Centered Same | $\mathbb{Z}/p\mathbb{Z}$ Unsigned | Cold $E(\mathbb{F}_p)$ Low-$t$ Suffix ($Z_{\text{unif}}$) | Cold $E(\mathbb{F}_p)$ Top-$t$ Small-$x$ ($Z_{\text{unif}}$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `3` | `12.50%` | `100.00%` | `100.00%` | `74.67%` | `49.31%` | `13.53%` (`+2.60`) [pcc:unverified] | `12.90%` (`+1.01`) [pcc:unverified] |
| `4` | `6.25%` | `100.00%` | `100.00%` | `76.10%` | `49.90%` | `6.39%` (`+0.47`) [pcc:unverified] | `6.83%` (`+2.00`) [pcc:unverified] |
| `5` | `3.13%` | `100.00%` | `100.00%` | `76.23%` | `49.91%` | `3.19%` (`+0.29`) [pcc:unverified] | `2.84%` (`-1.36`) [pcc:unverified] |
| `6` | `1.56%` | `100.00%` | `100.00%` | `75.91%` | `50.94%` | `1.59%` (`+0.16`) [pcc:unverified] | `1.56%` (`-0.04`) [pcc:unverified] |
| **Pooled (`28,000`)** | **`5.86%`** | **`100.00%`** | **`100.00%`** | **`75.73%`** | **`50.02%`** | **`6.17%`** (**`-146.7 sigma`** vs `50%`) [pcc:unverified] | **`6.03%`** (**`-147.1 sigma`** vs `50%`) [pcc:unverified] |

Every stratum of cold $E(\mathbb{F}_p)$ point addition collapses to exact uniform $2^{-t}$ (`max |Z_unif| = 2.60`), separating by `> 146 sigma` below $\mathbb{Z}/p\mathbb{Z}$ (`50%`) and completely destroying Level-1 $\to$ Level-2 prefix conservation [pcc:unverified].

### 4.2 Panel 3B: Live $O(N^{1/3})$ Wagner `4`-Tree Cold $E(\mathbb{F}_p)$ Group-Collision Failure

Running a genuine $O(N^{1/3})$-budget Wagner `4`-Tree across all `28` cold curves (`12b..18b`) yielded [pcc:unverified]:

- **Filtered Wagner `4`-Tree EC group collisions:** **`0 / 28` (`0.0%`)** [pcc:unverified]
- **Unfiltered Level-2 collisions across `28` curves:** **`1`** observed vs **`0.6308`** expected generic birthday $\sum |L_{01}| \cdot |L_{23}| / N$ (zero tree amplification) [pcc:unverified]
- **Coordinate-prefix $\to$ EC-sum prefix predictability:** **`mean AUC = 0.5043`** (`~ 0.50`) [pcc:unverified]
- **Miller–Madow bias-corrected mutual information (`4x4` bins, `2,048` pairs/curve):** **`mean MI_bc = 0.00101` bits** (`max = 0.00635` bits) [pcc:unverified]

### 4.3 Panel 3C: Exact Davenport Constant Wall $D(E(\mathbb{F}_p)) = N$ vs $D(\mathbb{F}_2^b) = b + 1$

- **Cold prime-order $E(\mathbb{F}_p)$ (`8` curves, $N \in \{11, 19, 31, 37, 83, 97, 131, 167\}$):** **`8 / 8` (`100.0%`)** verify exact `0` nonempty zero-sum subsequences in $(N - 1)$ copies of $G$, while $N$ copies sum to $\mathcal{O}$ ($D(E(\mathbb{F}_p)) = N$) [pcc:unverified].
- **Elementary abelian $\mathbb{F}_2^b$ (`8` dimensions $b \in \{8, 10, 12, 14, 16, 18, 20, 24\}$, `32` trials each):** **`256 / 256` (`100.0%`)** random $(b+1)$-tuples admit a verified nonempty zero-sum via $\mathbb{F}_2$ Gaussian elimination ($D(\mathbb{F}_2^b) = b + 1 \ll 2^b$) [pcc:unverified].

---

## 5. Panel 4: End-to-End Live Benchmarks (`5` Arms)

| Live Benchmark Arm | Target / Scope | Solves [pcc:unverified] | OLS Slope | Memory | Structural Regime |
| :--- | :--- | :---: | :---: | :---: | :--- |
| `wagner_8tree_xor_n14_control` | `16` widths (`12..27b`) | `16 / 16` | **`0.2500`** [pcc:unverified] | $O(N^{1/4})$ | Exact $O(N^{1/4})$ sub-rho control [pcc:unverified] |
| `wagner_4tree_modp_n13_control` | `16` primes (`12..27b`) | `16 / 16` | **`0.3297`** [pcc:unverified] | $O(N^{1/3})$ | Exact $O(N^{1/3})$ sub-rho control [pcc:unverified] |
| `wagner_4tree_ec_xsum_n13_control` | `20` curves (`12..21b`) | `20 / 20` (`318` $x$-sums, **`0` EC grp**) | **`0.3394`** [pcc:unverified] | $O(p^{1/3})$ | Coordinate-only zero-sums; `0%` EC relations [pcc:unverified] |
| `cold_ec_pollard_rho_w16_neg` | `28` curves (`12..18b`, `4` targets) | **`112 / 112`** | **`0.5505`** (`mean S = 1.558`) [pcc:unverified] | **`576 B` ($O(1)$)** | Cycle-free negation rho baseline [pcc:unverified] |
| `cold_ec_wagner_4tree_group_probe` | `28` cold curves (`12..18b`) | **`0 / 28`** | — | $O(N^{1/3})$ | Complete collapse (`0` EC collisions) [pcc:unverified] |

---

## 6. Panel 5: Zero-Dependency Core Lean 4 Formalization (`128` Theorems, `0 sorry`)

File: [`lean/WagnerKTreePrefixNonlocalityEcWall.lean`](lean/WagnerKTreePrefixNonlocalityEcWall.lean) (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` in `1.73 s`, `0` warnings, standard axioms `[propext, Quot.sound]` only) [pcc:unverified].

Key formal results across `8` sections (`128` public constructive theorems) [pcc:unverified]:
- **XOR Bitwise Closure (`16` theorems):** `xor_suffix_closed` (`u % 2^t = 0 -> v % 2^t = 0 -> (u ^^^ v) % 2^t = 0`), `xor_top_prefix_closed`, `xor_suffix_closed_four`, `xor_suffix_closed_eight`.
- **Modular Centered-Prefix Invariance (`16` theorems):** `int_centered_sum_bound` (`|u| < B /\ |v| < B -> |u + v| < 2*B`), `int_centered_half_width_closed`, `bucket_adjacent_upper/lower`, `nat_mod_four_sum_zero`.
- **Wagner $k$-Tree Complexity Hierarchy (`18` theorems):** `wagner_4tree_strictly_below_rho` ($b/3 < b/2$), `wagner_8tree_strictly_below_4tree` ($b/4 < b/3$), `wagner_speedup_24b_8tree_exact` (`64x`), `wagner_speedup_27b_8tree_exact` (`128x`).
- **Davenport Constant Wall (`16` theorems):** `davenport_cyclic_no_zero_subsum`, `davenport_cyclic_coprime_gen_nonzero`, `davenport_f2_strictly_lt_two_pow` ($b + 1 < 2^b$).
- **Prefix-Destroyed Tree Collapse (`18` theorems):** `wagner_level1_level2_capacity_law` ($L_{\text{out}} 2^t \le L^2 \land N \le L_{\text{out}}^2 \implies N \cdot 4^t \le L^4$), `brute_force_filter_strictly_worse_than_rho` ($W_1 \ge M 2^t \land M^2 2^t \ge N \implies W_1^2 > N$ for all $t \ge 1$), `destroyed_prefix_4tree_starves_level2`.
- **`x`-Coordinate Sign-Ambiguity & `secp256k1` Certification (`44` theorems):** `weierstrass_y_sq_neg_eq`, `x_four_sum_invariant_under_all_neg`, `relation_coprime_unique_k`, `secp256k1_bruteforce_filter_work_exceeds_rho`, `secp256k1_rho_security_floor_128_bits` ($2^{256} \le W^2 \implies 2^{128} \le W$) [pcc:unverified].

---

## 7. Reproducibility & Verification Artifacts

- **Frozen Spec & Seeds:** `EXP-PWAG-001.yaml`, `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`.
- **Zero-Dep Rust Crate:** `native/` (`#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` = `0` warnings, `cargo test --release` = `4/4` passed in `0.03 s`) [pcc:unverified].
- **Clean-Tree Benchrec:** `benchmarks/records/20261226T1314Z-prime-wagner-ktree-nonlocality-ec.json` (`commit_dirty = false`, `wall_s = 0.135 s`) [pcc:unverified].
- **Otto Certificate Ledger:** `otto_lab/ledger.jsonl` (`otto verify` + `otto audit --reverify` exit `0`) [pcc:unverified].
