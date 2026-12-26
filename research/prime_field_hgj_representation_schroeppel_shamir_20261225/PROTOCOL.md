# Protocol: Representation-Technique (`HGJ`), Wagner `4`-List, Low-Hamming-Weight `MITM`, & `O(N^{1/4})`-RAM Schroeppel–Shamir vs Cold Prime-Order `E(F_p)` ECDLP (`PRIME-HGJ-REPRESENTATION-SCHROEPPEL-SHAMIR-20261225`)

- **Study ID:** `PRIME-HGJ-REPRESENTATION-SCHROEPPEL-SHAMIR-20261225`
- **Expspec ID:** `EXP-PHRS-001`
- **Wave:** Wave 68C
- **Branch:** `research/prime-hgj-representation-schroeppel-shamir-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `0 sorry`, `0` custom axioms), synthetic modular subset-sum instances and cold synthetic prime-order `E(F_p)` curves only.

## 1. Core Scientific Question

In modular subset-sum ($\sum_{i} a_i x_i \equiv S \pmod M$), **Howgrave-Graham–Joux (`HGJ`, $O(2^{0.337 n})$)** and **Wagner's `k`-tree ($O(2^{b/(1+\log_2 k)})$)** decisively beat the $O(2^{n/2})$ square-root barrier by combining redundant representations with intermediate modular bit-filtering ($L_1 + L_2 \equiv c \pmod{2^r}$), while **Schroeppel–Shamir** cuts `MITM` RAM from $O(2^{n/2})$ to $O(2^{n/4})$. We test rigorously:

- **Q1 (Positive Controls — Sub-$\sqrt{N}$ Subset-Sum & Low-Hamming-Weight `E(F_p)`):** Do our zero-dependency Rust implementations of (1A) `HGJ` intermediate-bit-filtered `4`-list merge and Wagner `4`-list generalized birthday (`16..28b`) recover `100.0%` exact solutions with OLS scaling slopes strictly below `0.50` (`~0.33..0.38`), and (1B) split-list `MITM` on low-Hamming-weight `E(F_p)` scalars (`h in {2, 4}`, `16..32b`) achieve `100.0%` verified `[k_rec]G == Q` recovery in $O(\binom{b/2}{2})$ operations, beating `W = 16` `<-1>`-quotient Pollard $\rho$ by `> 100x..500x` at `32b` `[pcc:unverified]`?
- **Q2 (Non-Homomorphic Intermediate-Bit Barrier & Hamming/`NAF` Cliff on Cold `E(F_p)`):** On `24` cold prime-order `E(F_p)` curves (`14..22b`, `49,152` verified `4`-tuples `P_1 + P_2 + P_3 + P_4 == Q`), does filtering `x(P_1 + P_2) mod 2^r` (or `y`-LSB, `x`-MSB, or Legendre/parity) leak `0.000` bits of mutual information about `x(P_3 + P_4) mod 2^r` (`Pr[hit] = 2^{-r}`, `max |Z| < 2.5`) versus `100.0%` determinism (`MI = r` bits) in modular subset-sum? And as Hamming-weight density `h/b -> 0.50` across `14..20b`, does split-list `MITM` saturate at $2^{b/2}/\sqrt{\pi b/4}$ (`slope -> 0.50`), while `NAF` signed-digit encoding preserves exact bijection cardinality `|NAF(N)| = N` with zero search-space reduction below $\sqrt{N}$ `[pcc:unverified]`?
- **Q3 (Live `O(N^{1/4})`-RAM Schroeppel–Shamir `4`-List MITM vs `2`-List BSGS & `O(1)`-RAM `<-1>`-Quotient Pollard $\rho$):** Across `18` cold prime-order `E(F_p)` curves (`12..20b`, `100%` verified `[k_rec]G == Q`), does exact `4`-list Schroeppel–Shamir genuinely cut peak RAM from $O(N^{1/2})$ (`slope ~ 0.50`) to $O(N^{1/4})$ (`slope ~ 0.25`) while remaining strictly locked at $\Omega(N^{1/2})$ time (`slope >= 0.50` on monotone `Z/NZ` min-heap and `~ 0.75` on non-monotone `E(F_p)` bucket-sliced `4`-list MITM), losing to `O(1)`-RAM `W = 16` `<-1>`-quotient Pollard $\rho$ in BOTH RAM and total ops `[pcc:unverified]`?
- **Q4 (Machine-Checked Structural Obstruction in Core Lean 4):** Can we formally prove in zero-dependency core Lean 4 (`v4.34.1`, `>= 65` constructive theorems, `0 sorry`, `0` custom axioms) modular additive congruence preservation, the middle-binomial lower bound $2^{2k} \le (2k+1)\binom{2k}{k}$, canonical `NAF` uniqueness and exact bijection cardinality `|NAF(N)| = N`, the exact `HGJ` cancellation theorem under independent $2^{-r}$ intermediate filtering, and the Schroeppel–Shamir `4`-way product identity $L_1 L_2 L_3 L_4 \ge N \implies \max(L_1 L_2, L_3 L_4) \ge \sqrt{N}$ `[pcc:unverified]`?

## 2. Panel 1: Positive Controls (`HGJ`, Wagner `4`-List, & Low-Hamming-Weight `E(F_p)`)

### 2.1 Control 1A — Modular Subset-Sum `HGJ` & Wagner `4`-List (`16..28b`)
- **Corpus:** `b in [16, 18, 20, 22, 24, 26, 28]`, `6` deterministic instances per bit-length (`42` instances per solver, `126` total verified modular solves).
- **Solvers:**
  1. **`mitm_2list` (`O(2^{b/2})` baseline):** Splits `[0..b)` into two halves of size `b/2`, builds `2^{b/2}` left sums and probes `2^{b/2}` right sums against `S mod 2^b`. Verifies exact `sum a_i x_i == S mod 2^b` and `x_i in {0, 1}`.
  2. **`hgj_4list` (`HGJ` intermediate-bit-filtered `4`-list merge):** Planted weight-`b/2` binary vector `x* in {0, 1}^b` with balanced-half representation splits (`L_1` and `L_3` draw disjoint subsets of the left half `L`; `L_2` and `L_4` draw disjoint subsets of the right half `R`). Chooses filter width `r = floor(log2(R))` where `R = C(w_L, a) * C(w_R, c)` is the exact representation count, merges `L_{12} = { (u_1, v_2) in L_1 x L_2 : sum == c mod 2^r }` and `L_{34} = { (u_3, v_4) in L_3 x L_4 : sum == (S - c) mod 2^r }` for deterministic pseudo-random `c`, then merges `L_{12}` and `L_{34}` mod `2^b` checking disjoint supports (`(mask12 & mask34) == 0`). Verifies exact `sum a_i x_i == S mod 2^b` and `x_i in {0, 1}`.
  3. **`wagner_4list` (Wagner `4`-list generalized birthday `O(2^{b/3})`):** Generates `4` independent uniform lists `A_1, A_2, A_3, A_4` of size `L = ceil(2.2 * 2^{b/3})` in `Z/2^b Z`, filters `L_{12} = { (u, v) : u + v == 0 mod 2^r }` and `L_{34} = { (w, z) : w + z == 0 mod 2^r }` with `r = floor(b/3)`, and merges `L_{12}` with `L_{34}` to recover an exact `4`-sum `u + v + w + z == 0 mod 2^b`.
- **Metrics:** Exact `100.0%` solution verification, counted arithmetic/merge operations (`ops`), wall time (`ms`), and OLS log-log scaling slopes with `95%` CIs across `16..28b`.

### 2.2 Control 1B — Low-Hamming-Weight `E(F_p)` Split-List `MITM` (`16..32b`, `h in {2, 4}`)
- **Corpus:** `15` deterministic cold prime-order `E(F_p)` curves (`3` per bit-length at `16, 20, 24, 28, 32` bits, $j(E) \notin \{0, 1728\}$, verified prime order $N = \#E(\mathbb{F}_p)$).
- **Targets & Solvers:**
  - On each curve, test:
    1. **`low_hw_h2_mitm` (`h = 2`):** Scalar `k = 2^{i_1} + 2^{i_2}` (`0 <= i_1 < i_2 < b - 1`) solved via `1+1` power-of-2 `MITM` (`O(b)` group ops).
    2. **`low_hw_h4_balanced_mitm` (`h = 4`, balanced `2+2` split across halves `[0..m/2)` and `[m/2..m)`):** Solved via exact split-list `MITM` in `C(floor(m/2), 2) + C(ceil(m/2), 2)` group ops (`~ 120..225` ops at `32b`!).
    3. **`low_hw_h4_unconstrained_mitm` (`h = 4`, unconstrained uniform weight-4 scalar):** Solved with `100.0%` recovery via deterministic balanced-bipartition split-list `MITM` (no knowledge of bit positions).
    4. **`pollard_rho_neg_w16` (matched baseline):** Exact `W = 16` `<-1>`-quotient Markov-escape Pollard $\rho$ on the same `h = 4` target, verifying `[k_rec]G == Q`.
- **Metrics:** `100.0%` `[k_rec]G == Q` verification, counted EC group operations (`gops`), `ops30`, wall time, `32b` speedup over `W = 16` Pollard $\rho$, and OLS scaling slopes.

## 3. Panel 2: Non-Homomorphic Intermediate-Bit Barrier & Hamming/`NAF` Cliff (`12..22b`)

### 3.1 Sub-panel 2A — Intermediate-Bit Filtration Audit (`24` Curves, `14..22b`)
- **Corpus:** `24` prime-order `E(F_p)` curves across `14..22b` (`SEEDS.json`), `2,048` verified `4`-tuples `(P_1, P_2, P_3, P_4)` with `P_1 + P_2 + P_3 + P_4 == Q` per curve (`49,152` verified `4`-tuples total), paired with `49,152` matched `(Z/2^b Z, +)` additive `4`-tuples summing to `S mod 2^b`.
- **Filters & Measurements:** For `A = P_1 + P_2` and `B = P_3 + P_4 = Q - A`, audit `4` coordinate filters (`x_lsb`, `y_lsb`, `x_msb`, `legendre_parity`) at widths `r in {2, 3, 4}` (`2^r in {4, 8, 16}`; `r = 2` for `legendre_parity`):
  - Conditional hit rate `Pr[f(B) == c_target | f(A) == c]` vs null `2^{-r}`,
  - Standardized `Z`-score `(hits - expected) / sqrt(expected * (1 - 2^{-r}))` (per curve and pooled),
  - Bias-corrected (Miller–Madow) mutual information `I(f(A); f(B))` in bits,
  - Direct contrast against the modular additive control (`100.0%` deterministic hit rate, `MI = r` bits, exact `2^r`-fold reduction).

### 3.2 Sub-panel 2B — Hamming-Weight & `NAF`-Weight Cliff Sweep (`14..20b`)
- **Hamming-Weight Cliff:** Across `16` prime-order curves (`b in {14, 16, 18, 20}`, `4` per bit-length) and weight densities `h / b in {0.125, 0.25, 0.333, 0.50}`, execute live verified split-list `MITM` (`100%` `[k_rec]G == Q`), measuring exact group ops, ratio to $2^{b/2}/\sqrt{\pi b/4}$, and OLS scaling slope vs `b` for each density.
- **`NAF` Signed-Digit Bijection Audit:** Exhaustively compute canonical `NAF(k)` for every `k in [0, N)` on prime-order curves at `12, 14, 16, 18` bits (`> 300,000` integers total), verifying:
  - `100.0%` bijection (`|NAF(N)| == N`, `0` collisions, `0` adjacent non-zero digits),
  - Empirical `mean(wt_NAF) / b -> 1/3`,
  - Exact search-space invariance (`0` reduction below $\sqrt{N}$).

## 4. Panel 3: Live `O(N^{1/4})`-RAM Schroeppel–Shamir `4`-List MITM vs `2`-List BSGS & `O(1)`-RAM `W = 16` Pollard $\rho$ (`12..20b`)

- **Corpus:** `18` cold prime-order `E(F_p)` curves across `12..20b` (`2` per bit-length).
- **Four Head-to-Head Verified Solvers (`100.0%` `[k_rec]G == Q` on `E(F_p)` and exact `k_rec == k` on matched `Z/NZ`):**
  1. **`bsgs_2list` (`O(N^{1/2})`-RAM `2`-list BSGS on `E(F_p)`):** Baby table of `m_2 = ceil(sqrt(N))` points; peak RAM `O(N^{1/2})`, group ops `O(N^{1/2})`.
  2. **`ss_4list_ec` (`O(N^{1/4})`-RAM `4`-list Bucket-Sliced Schroeppel–Shamir MITM on `E(F_p)`):** Partitions `[0, N)` into `4` chunks of size `m = ceil(N^{1/4})` (`L_0, L_1, L_2, L_3` in `O(N^{1/4})` RAM) and sweeps `x mod m == c` slices using an `O(m)`-RAM bucket hash table, verifying `[k_rec]G == Q`. Peak RAM `O(N^{1/4})` (`slope ~ 0.25`); exposes the exact non-monotone EC addition penalty (`ops slope ~ 0.75 >= 0.50`).
  3. **`ss_4list_zmod_minheap` (`O(N^{1/4})`-RAM `4`-list Min-Heap Schroeppel–Shamir MITM on matched `(Z/NZ, +)`):** Uses two `BinaryHeap` priority queues of size `m = ceil(N^{1/4})` to stream `L_0 + L_1` and `k - (L_2 + L_3)` in sorted order and merge on the fly in `O(N^{1/4})` RAM (`slope ~ 0.25`) and `O(N^{1/2} log N)` time (`slope >= 0.50`), proving that even with ideal monotone min-heap merging, `4`-list splitting trades RAM only and never breaks `sqrt(N)`.
  4. **`pollard_rho_neg_w16` (`O(1)`-RAM `W = 16` `<-1>`-quotient Pollard $\rho$ on `E(F_p)`):** Primary target plus `4` targets/curve (`72` extra solves, `90` total verified rho solves), constant `O(1)` RAM (`< 2 KiB`, `slope = 0.00`), `ops slope ~ 0.50`.
- **Metrics:** Peak RAM (exact live working-set bytes + OLS slope), total group ops & `ops30` (exact + OLS slope), wall time, and direct win/loss matrix.

## 5. Panel 4 (Formal Verification): Zero-Dependency Core Lean 4 (`v4.34.1`)

- File: `lean/HgjRepresentationSchroeppelShamir.lean` (`>= 65` constructive theorems, `0 sorry`, `0` custom axioms, `lake build < 15 s`).
- Formalizes:
  1. Modular additive congruence preservation (`a + b == c mod 2^r` and `d + e == S - c mod 2^r => a+b+d+e == S mod 2^r`) and Wagner `4`-list reduction,
  2. Exact binomial sum and middle-binomial lower bound (`2^{2k} <= (2k + 1) * C(2k, k)`) plus low-weight `C(n, 2)` quadratic bound,
  3. Canonical `NAF` encoder, non-adjacency, round-trip soundness, canonical uniqueness, and exact bijection cardinality `|NAF(N)| = N`,
  4. Exact `HGJ` cancellation theorem under independent `2^{-r}` intermediate filtering (`(R * T)^2 >= R * N >= N`, strictly zero sub-rho gain),
  5. Schroeppel–Shamir `4`-way product identity (`L_1 * L_2 * L_3 * L_4 >= N => max(L_1 L_2, L_3 L_4) >= sqrt(N)`), AM-GM `2 * sqrt(N)` time lower bound, `O(N^{1/4})` RAM vs `Omega(N^{1/2})` time separation, and non-monotone `O(N^{3/4})` bucket-slice penalty.

## 6. Invalidating & Censoring Conditions

- Any failed verification in Panel 1A (`sum a_i x_i != S mod 2^b` or `x_i not in {0,1}` or Wagner `4`-sum `!= 0 mod 2^b`) or Panel 1B (`[k_rec]G != Q`) invalidates Panel 1.
- Any `4`-tuple failing `P_1 + P_2 + P_3 + P_4 == Q`, any `NAF` collision or adjacent non-zero digit, or any Panel 2B `[k_rec]G != Q` failure invalidates Panel 2.
- Any Panel 3 solver failing `[k_rec]G == Q` (or `k_rec != k` on `Z/NZ`) invalidates Panel 3.
- Any `sorry`, custom axiom, or `native_decide` invalidates the Lean 4 formalization.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
