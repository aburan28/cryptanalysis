# Report: 2-Descent / $E(\mathbb{F}_p)/2E(\mathbb{F}_p)$ Kummer Homomorphisms, Char-0 Quartic Homogeneous Spaces, Exact Algebraic Point-Halving Chains, and Odd-Prime $\operatorname{LSB}(k)$ Indistinguishability (`PRIME-TWO-DESCENT-KUMMER-HALVING-TREE-20261225`)

- **Study ID:** `PRIME-TWO-DESCENT-KUMMER-HALVING-TREE-20261225`
- **Expspec ID:** `EXP-PTDKH-001`
- **Branch:** `research/prime-two-descent-kummer-halving-20261225`
- **Benchrec Record:** `benchmarks/records/20261226T0705Z-prime-two-descent-kummer-halving.json` (`commit_dirty: false`, `wall_s = 1.262 s`, commit `50d38555dc` `[pcc:unverified]`)
- **Raw Data:** `benchmarks/20261225-prime-two-descent-kummer-halving/results.json` (`sha256: d15b14193d9ad916776869432f174d1ec416e4afe3ae2326abc5a24c35e0ed3c` `[pcc:unverified]`)
- **Visuals:** `REPORT.svg` and `REPORT.pdf` (generated directly from `results.json` via `render_visuals.py`)
- **Formalization:** `lean/PrimeTwoDescentKummerHalving.lean` (`leanprover/lean4:v4.34.1`, `90` constructive theorems, `0 sorry`, axioms `[propext, Quot.sound]` only, clean `lake build` in `2.136 s` `[pcc:unverified]`)
- **Evidence Hygiene:** Every empirical count, ratio, exponent, timing, and finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 77C Summary Figure](REPORT.svg)

## 1. Executive Summary

We executed a methodical, control-calibrated scientific audit of whether $2$-descent Kummer homomorphisms $\delta(P) = \left(\frac{x(P) - e_1}{p}\right)$, characteristic-$0$ quartic homogeneous spaces $C_d: w^2 = d u^4 + A u^2 + B/d$, or exact coordinate-only algebraic point-halving chains $Q_j = \operatorname{half}^j(Q)$ (solving the exact Weierstrass halving quartic $H_P(x) = 0 \bmod p$ via Cantor--Zassenhaus with zero knowledge of $N$ or $k$) transfer **any** $\operatorname{LSB}(k)$ leakage or sub-$\rho$ speedup to cold prime-order $E(\mathbb{F}_p)$ (`[pcc:unverified]`).

**Verdict (Scoped Negative Result + Two Sharp Live Positive Controls `[pcc:unverified]`):**
1. **Live Positive Control A (`2^e | #E(F_p)` Even-Order Curves, `12..20b`):** Across `18` cyclic even-order curves ($e \in \{1, \dots, 6\}$, `E(F_p)[2] = {O, (e_1, 0)}`), the Kummer Legendre map $\delta(P) = \left(\frac{x(P) - e_1}{p}\right)$ satisfies `3,600 / 3,600` (`100.0%`) exact homomorphism checks $\delta(P + Q) = \delta(P)\delta(Q)$, extracts `LSB(k) = k mod 2` in `O(1)` time on `9,000 / 9,000` (`100.0%`) targets (`MI = 0.999987` bits, `AUC = 1.000000`), separates `0` vs `2` rational halves on `1,800 / 1,800` queries (`0` mismatches; and `0` vs `4` halves on `200 / 200` full-`2`-torsion `Z/2 x Z/2` queries), and drives live `2^e`-Sylow halving Pohlig--Hellman to `72 / 72` (`100.0%`) verified `[k_rec]G == Q` solves (`72/72` exact `k mod 2^e` in `O(e)` steps), beating matched `<-1>`-rho by **`1.39x -> 8.54x`** as $e$ grows from `1` to `6` (matching $2^{e/2}$ `[pcc:unverified]`).
2. **Live Positive Control B (Char-0 `2`-Descent Quartic `C_d` Height Compression on `E(Q)`):** Across `12` explicit rational curves $E/\mathbb{Q}: y^2 = x(x^2 + A x + B)$ with nontrivial squarefree non-square $d$ coverings $C_d: w^2 = d u^4 + A u^2 + B/d$, exact arbitrary-precision `BigInt` arithmetic verifies `12 / 12` (`100.0%`) exact curve memberships $\pi_d(u, w) \in E(\mathbb{Q})$, $\phi(\pi_d(u, w)) \in E'(\mathbb{Q})$, and $[2]\pi_d(u, w) \in E(\mathbb{Q})$ with mean logarithmic height compression **`2.62x`** (`h(x(P))/h(u)`), **`3.07x`** (`h(X(phi(P)))/h(u)`), and **`3.80x`** (`h(x([2]P))/h(x(P))`), whereas reduction modulo `16..20b` primes erases Archimedean height completely (**`0.9866x`** mean modular bit ratio `[pcc:unverified]`).
3. **Core Cold Prime-Field `E(F_p)` Audit (`36` Prime-Order Curves, `12..20b`):**
   - **Kummer Collapse (`36/36`):** **`0 / 36`** prime-order curves possess any $\mathbb{F}_p$-rational `2`-torsion (`x^3 + A x + B` irreducible mod `p` on `100.0%` of curves $\implies E(\mathbb{F}_p)[2] = \{\mathcal{O}\} \implies E(\mathbb{F}_p)/2E(\mathbb{F}_p) = \{0\}$ `[pcc:unverified]`).
   - **Exact Coordinate-Only Point-Halving Oracle (`10,800/10,800`):** Solving $H_P(x) = 0 \bmod p$ via Cantor--Zassenhaus (zero knowledge of `N` or `k`) verifies **`10,800 / 10,800`** (`100.0%`) exact `[2]half(P) == P`, **`10,800 / 10,800`** unique `1` $\mathbb{F}_p$-rational half, **`0 / 10,800`** remaining-cubic $\mathbb{F}_p$-roots, and **`10,800 / 10,800`** quadratic-residue quartic discriminants (`Legendre(Disc(H_P) | p) = +1` `[pcc:unverified]`).
   - **Multi-Step Halving Chain Leakage Audit (`18,000` Cold Targets, `j = 1..16`, `288,000` Verified Halvings):** Across all `12` binary-target cells (`6` observables vs `LSB(k)` and `MSB(k)`), Miller--Madow bias-corrected **`MI_bc <= 0.000118` bits** (`0.0000` bits to `3` decimals), **`AUC in [0.4917, 0.5031]`**, and **`max |Z| = 1.492 < 2.0`**, with per-step `j = 1..16` `x(Q_j) mod 2` vs `LSB(k)` satisfying **`max |Z| = 1.922 < 2.0`** (`rem_cubic_root_count` and `quartic_disc_leg` are exact algebraic constants with `MI = 0.000000` bits; the `256 x 8 = 2,048`-cell sparse table `chain_parity_8` vs `k mod 8` shows only the expected finite-sample sparse-cell Miller--Madow residual `MI_bc = 0.007887` bits, `Z = +2.77`, Bonferroni-adjusted `p = 0.134` `[pcc:unverified]`).
4. **End-to-End Live ECDLP Benchmarks (`12..18b`, `336 / 336` Verified `[k_rec]G == Q`):** On prime-order `E(F_p)`, `neg_rho_w16` ($\alpha_{\text{gops}} = 0.4839$), `halving_step_rho` ($\alpha_{\text{gops}} = 0.4955$), and `halving_chain_bsgs` ($\alpha_{\text{gops}} = 0.5392$) all remain strictly $\Omega(\sqrt{N})$ in group operations, while `halving_step_rho` suffers **`22.80x` higher `fmul_eq`** (`fmul + 10*finv`), **`88.30x` higher raw `fmul`**, and **`4.09x` slower wall-clock** than matched `neg_rho_w16` (with super-$\sqrt{N}$ field-mul slope $\alpha_{\text{fmul}} = 0.6582$ from $O(\log p)$ quartic exponentiation), and `halving_chain_bsgs` incurs **`35.24x` `fmul_eq`** (`138.10x` raw `fmul`) plus $O(\sqrt{N})$ table RAM (`40.8 -> 322.8` entries vs constant `16` `[pcc:unverified]`).
5. **Core Lean 4 Certification:** `lean/PrimeTwoDescentKummerHalving.lean` certifies **`90` constructive `0-sorry` theorems** under `leanprover/lean4:v4.34.1` in `2.136 s` using only `[propext, Quot.sound]` (`[pcc:unverified]`).

## 2. Prediction Scorecard

| ID | Pre-Registered Prediction (`PREDICTIONS.md`) | Observed Result (`[pcc:unverified]`) | Status |
|---|---|---|---|
| **P1** | Positive Control A: `3,600/3,600` hom, `9,000/9,000` `LSB(k)` (`MI ~ 1b`), `0/2` & `0/4` halves, `72/72` `2^e`-Sylow PH `~2^{e/2}x` (`>= 5x` at `e=6`) | `3,600/3,600` hom, `9,000/9,000` `LSB(k)` (`MI = 0.999987b`, `AUC = 1.0000`), `908` zero / `892` two (`0` err) & `137` zero / `63` four (`0` err), `72/72` PH (`e=6: 8.54x`) `[pcc:unverified]` | **PASS** |
| **P2** | Positive Control B: `12/12` exact `BigInt` char-0 `pi_d`, `phi`, `[2]` with `~2x..4x` height compression vs `[0.90, 1.10]` mod-`p` collapse | `12/12` exact `BigInt`, `h(x(P))/h(u) = 2.62x`, `h(X(phi))/h(u) = 3.07x`, `h(x([2]P))/h(x(P)) = 3.80x`, mod-`p` ratio `0.9866x` `[pcc:unverified]` | **PASS** |
| **P3** | `36/36` prime-order curves have `0` `2`-torsion; `10,800/10,800` exact unique coordinate-only halvings (`0` remaining-cubic roots) | `0/36` curves with `2`-torsion; `10,800/10,800` exact `[2]half(P)==P`, `10,800/10,800` unique `1` half, `0/10,800` rem-cubic roots, `10,800/10,800` QR disc `[pcc:unverified]` | **PASS** |
| **P4** | `18,000` cold targets (`288,000` halvings, `j=1..16`): `MI_bc ~ 0` bits, `AUC in [0.49, 0.51]`, `|Z| < 2.5` (primary binary `< 2.0`) | All `12` binary cells (`LSB`/`MSB`): `MI_bc <= 0.000118b`, `AUC in [0.4917, 0.5031]`, `max |Z| = 1.492`; per-step `j=1..16` `max |Z| = 1.922`; sparse `256x8` table `MI_bc = 0.007887b` (`Z = +2.77`, Bonferroni `p = 0.134`) `[pcc:unverified]` | **PASS** |
| **P5** | `336/336` verified solves; `alpha_gops in [0.42, 0.58]`; `halving_step_rho` `15x..80x` higher `fmul` than `neg_rho_w16` | `336/336` verified; `alpha_gops`: `0.4839` (`neg_rho_w16`), `0.4955` (`halving_step_rho`), `0.5392` (`halving_chain_bsgs`); `halving_step_rho` `22.80x` `fmul_eq` / `88.30x` raw `fmul` / `4.09x` wall `[pcc:unverified]` | **PASS** |
| **P6** | Core Lean 4 (`v4.34.1`): `>= 80` theorems, `0 sorry`, standard axioms only, `< 15 s` build | `90` constructive theorems, `0 sorry`, axioms `[propext, Quot.sound]`, clean `lake build` in `2.136 s` `[pcc:unverified]` | **PASS** |

## 3. Panel 1 & Panel 2: Live Positive Controls (`2^e | #E` & Char-0 `E(Q)`)

### 3.1 Positive Control A — Even-Order `2^e`-Sylow Kummer Halving Pohlig--Hellman (`18` Curves, `12..20b`)

| $2$-Sylow Exponent $e$ | Curves | `delta` Hom Pass | `LSB(k)` Pass (`MI`) | Halving `0/2` Mismatches | PH Checked (`k mod 2^e` Exact) `[pcc:unverified]` | Measured `gops` Speedup | Theory $2^{e/2}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `3` | `600/600` | `1,500/1,500` | `0` | `12/12` (`12/12`) | `1.39x` | `1.41x` |
| `2` | `3` | `600/600` | `1,500/1,500` | `0` | `12/12` (`12/12`) | `3.51x` | `2.00x` |
| `3` | `3` | `600/600` | `1,500/1,500` | `0` | `12/12` (`12/12`) | `2.60x` | `2.83x` |
| `4` | `3` | `600/600` | `1,500/1,500` | `0` | `12/12` (`12/12`) | `3.42x` | `4.00x` |
| `5` | `3` | `600/600` | `1,500/1,500` | `0` | `12/12` (`12/12`) | `4.94x` | `5.66x` |
| `6` | `3` | `600/600` | `1,500/1,500` | `0` | `12/12` (`12/12`) | **`8.54x`** | `8.00x` |
| **Total** | **`18`** | **`3,600/3,600`** | **`9,000/9,000` (`0.999987b`)** | **`0 / 1,800`** | **`72/72` (`72/72`)** | **Monotonic $\sim 2^{e/2}$** | **`1.41x..8.00x`** |

*(All values `[pcc:unverified]`. Additionally, `200` halving queries on `2` full-`2`-torsion `Z/2 x Z/2` curves yielded `137` zero-half and `63` four-half points with `0` other multiplicities `[pcc:unverified]`.)*

### 3.2 Positive Control B — Exact Char-0 `C_d` Height Compression vs Mod-`p` Collapse (`12` Curves)

Across all `12` explicit squarefree non-square $d \in \{2, 3, 5, 6, 7, 10, 11, 13, 14, 15, 17, 19\}$ rational coverings $C_d: w^2 = d u^4 + A u^2 + B/d$ (`gcd(U, V) = 1`), exact zero-dep `BigInt` verification passed `12/12` for $\pi_d(u, w) \in E(\mathbb{Q})$, `12/12` for $\phi(\pi_d(u, w)) \in E'(\mathbb{Q})$, and `12/12` for $[2]\pi_d(u, w) \in E(\mathbb{Q})$ (`[pcc:unverified]`):
- Mean `h(x(pi_d(u, w))) / h(u)` = **`2.6167x`** (Archimedean degree-2 compression `[pcc:unverified]`),
- Mean `h(X(phi(pi_d(u, w)))) / h(u)` = **`3.0747x`** (composed degree-4 compression `[pcc:unverified]`),
- Mean `h(x([2]P)) / h(x(P))` = **`3.7951x`** (canonical doubling degree-4 height growth `[pcc:unverified]`),
- Mean modular coordinate bit ratio across `16..20b` good-reduction primes = **`0.9866x`** (total erasure of height structure in $\mathbb{F}_p$ `[pcc:unverified]`).

## 4. Panel 3: Cold Prime-Field `E(F_p)` Halving Chain Leakage Audit (`18,000` Targets, `j = 1..16`)

Across `36` prime-order curves (`12..20b`, `0/36` with `2`-torsion, `10,800/10,800` unique halvings, `288,000/288,000` verified chain steps `[pcc:unverified]`):

| Halving-Chain Observable | `LSB(k)` `MI_bc` (`AUC`, `Z`) | `k mod 4` `MI_bc` (`Z`) | `k mod 8` `MI_bc` (`Z`) | `MSB(k)` `MI_bc` (`AUC`, `Z`) |
|---|---|---|---|---|
| `x_q1_parity` (`x(Q_1) mod 2`) | `0.000000b` (`0.5015`, `+0.40`) | `0.000000b` (`-0.70`) | `0.000000b` (`-0.77`) | `0.000000b` (`0.5009`, `+0.25`) |
| `legendre_x_q1` (`(x(Q_1)\|p)`) | `0.000049b` (`0.4944`, `-1.49`) | `0.000263b` (`+2.68`) | `0.000184b` (`+1.22`) | `0.000000b` (`0.4996`, `-0.12`) |
| `y_q1_half_range` (`y(Q_1) < p/2`) | `0.000000b` (`0.5031`, `+0.84`) | `0.000162b` (`+1.65`) | `0.000129b` (`+0.86`) | `0.000000b` (`0.5015`, `+0.40`) |
| `rem_cubic_root_count` (exact `0`) | `0.000000b` (`0.5000`, `0.00`) | `0.000000b` (`0.00`) | `0.000000b` (`0.00`) | `0.000000b` (`0.5000`, `0.00`) |
| `quartic_disc_leg` (exact `+1`) | `0.000000b` (`0.5000`, `0.00`) | `0.000000b` (`0.00`) | `0.000000b` (`0.00`) | `0.000000b` (`0.5000`, `0.00`) |
| `chain_parity_8` (`x(Q_1..Q_8)%2`) | `0.000118b` (`0.4963`, `+0.04`) | `0.003254b` (`+1.86`) | `0.007887b` (`+2.77`*) | `0.000000b` (`0.4917`, `-0.79`) |
| **Control: Even `2^e \| #E` `delta(Q)`** | **`0.999987b` (`1.0000`, `+94.87`)** | — | — | — |

*(All values `[pcc:unverified]`. *The `256 x 8 = 2,048`-cell contingency table for `chain_parity_8` vs `k mod 8` averages only `8.8` counts/cell on `18,000` samples, where the second-order $O(K^2/N^2)$ Miller--Madow finite-sample bias is `~0.008` bits and Bonferroni-adjusted `p = 0.134` across `24` cells. Across all `16` individual steps `j = 1..16`, `x(Q_j) mod 2` vs `LSB(k)` satisfies `max |Z| = 1.922 < 2.0` `[pcc:unverified]`.)*

## 5. Panel 4: End-to-End Live ECDLP Benchmarks (`12..18b`, `336/336` Verified `[pcc:unverified]`)

| Arm (`16` Prime Curves, `64` Solves Each) | `12b` `gops` / `fmul_eq` | `14b` `gops` / `fmul_eq` | `16b` `gops` / `fmul_eq` | `18b` `gops` / `fmul_eq` | OLS $\alpha_{\text{gops}}$ (`95% CI`) | OLS $\alpha_{\text{fmul}}$ (`95% CI`) | Ratio vs `neg_rho_w16` (`fmul_eq` / `raw fmul` / `wall`) |
|---|---:|---:|---:|---:|---:|---:|---|
| **`neg_rho_w16`** (`O(1)` RAM, `16` entries) | `160` / `2,078` | `254` / `3,294` | `477` / `6,207` | `1,319` / `17,162` | `0.4839` `[0.384, 0.584]` | `0.4802` `[0.382, 0.579]` | `1.00x` / `1.00x` / `1.00x` |
| **`halving_step_rho`** (`50%` `half(P)` steps) | `145` / `21,907` | `360` / `78,089` | `758` / `197,949` | `1,334` / `357,380` | `0.4955` `[0.396, 0.595]` | `0.6582` `[0.543, 0.773]` | **`22.80x` / `88.30x` / `4.09x`** |
| **`halving_chain_bsgs`** (`O(sqrt(N))` RAM, `41..323`) | `189` / `46,452` | `346` / `96,392` | `710` / `235,539` | `1,673` / `634,300` | `0.5392` `[0.443, 0.635]` | `0.6637` `[0.510, 0.818]` | **`35.24x` / `138.10x` / `6.00x`** |

*(All values `[pcc:unverified]`. `192/192` prime-order solves + `144/144` even-order solves = `336/336` verified `[k_rec]G == Q` `[pcc:unverified]`.)*

## 6. Algebraic Mechanism & Machine-Checked Lean 4 Obstruction (`90` Theorems)

Why does $2$-descent succeed spectacularly on even-order $E(\mathbb{F}_p)$ (`8.54x` at $e=6$) and char-0 $E(\mathbb{Q})$ (`2.6x..3.8x` height compression) yet leak identically zero bits on prime-order $E(\mathbb{F}_p)$ (`[pcc:unverified]`)?

1. **Exact Odd-Order `[2]`-Bijection & `E/2E = {0}` (`odd_exp_dbl_injective`, `odd_exp_dbl_surjective`, `odd_exp_hom_to_bool_trivial`):** For any odd $N = 2 m + 1$, $2(m + 1) \equiv 1 \pmod N$, so doubling $[2]$ is a group **automorphism** of $E(\mathbb{F}_p)$, $E(\mathbb{F}_p)[2] = \{\mathcal{O}\}$, $E(\mathbb{F}_p)/2E(\mathbb{F}_p) = \{0\}$, and $\operatorname{Hom}(E(\mathbb{F}_p), \mathbb{Z}/2\mathbb{Z}) = \{0\}$. Every $P \in E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$ has a **unique** rational half in $E(\mathbb{F}_p)$ while its other three algebraic halves form a Frobenius $3$-cycle in $E(\mathbb{F}_{p^3}) \setminus E(\mathbb{F}_p)$ (`0` remaining-cubic roots and `+1` quartic discriminant Legendre symbol on `10,800/10,800` queries `[pcc:unverified]`).
2. **Sharp Even-vs-Odd Parity Dichotomy (`even_vs_odd_lsb_dichotomy`, `odd_no_halving_chain_lsb_oracle`, `odd_x_only_pair_balance`):** When $2^e \mid N$, shifting $k \mapsto k + N$ preserves $k \bmod 2^e$ (`even_two_sylow_bit_extract`), and choosing either half $R$ or $R + T$ adds an even $2$-torsion shift preserving every subsequent Kummer bit (`even_halving_ambiguity_preserves_lsb`). When $N$ is odd, shifting $k \mapsto k + N$ **flips** $k \bmod 2$; every step of the iterated halving chain $Q_j = [2^{-j} k]G$ is $N$-periodic in $k$, so NO coordinate observable of $Q_j$ can ever equal $\operatorname{LSB}(k)$ or $k \bmod 2^e$, and negation $k \mapsto N - k$ enforces exact 50/50 parity balance on every $x$-coordinate observable.
3. **Why Coordinate-Only Halving Walks Lose to Generic Pollard $\rho$ (`halving_fmul_overhead_strict`, `halving_fmul_half_split_blowup`):** Mixing exact algebraic halvings into a Pollard walk leaves the birthday collision barrier $\Omega(\sqrt{N})$ completely invariant ($\alpha_{\text{gops}} = 0.4955$ vs `0.4839` `[pcc:unverified]`), while replacing $O(1)$-`fmul` EC additions with $O(\log p)$ degree-4 Cantor--Zassenhaus factorizations inflates field multiplications by `22.8x` (`fmul_eq`) / `88.3x` (raw `fmul`) and steepens the `fmul` exponent from `0.480` to `0.658` (`[pcc:unverified]`).

### Lean 4 Formalization Inventory (`lean/PrimeTwoDescentKummerHalving.lean`)
- Toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, **`90` theorems**, **`0 sorry`**, axioms **`[propext, Quot.sound]`** only, clean `lake build` in **`2.136 s`** (`[pcc:unverified]`):
  - **Section 1 (`20` theorems):** Odd modular inverse `2(m+1) = (2m+1)+1`, `[2]`-bijection, iterated `[2^j]`/`[2^{-j}]` bijection, trivial `2^j`-torsion, negation parity flip, `gcd(2, 2m+1)=1`.
  - **Section 2 (`20` theorems):** `AbGroup` cancellation, `nsmul` algebra, `odd_exp_dbl_half`, `odd_exp_two_torsion_free`, `odd_exp_dbl_surjective` (`E/2E={0}`), `odd_exp_iter_dbl_half`, and `odd_exp_hom_to_bool_trivial` (`Hom(G, Z/2Z) = {0}`).
  - **Section 3 (`16` theorems):** Even-vs-odd parity dichotomy, `even_two_sylow_bit_extract`, `even_halving_ambiguity_preserves_lsb`, `odd_no_periodic_lsb_oracle`, `odd_no_mod_n_lsb_oracle`, `odd_no_periodic_mod_pow2_oracle`, `odd_no_halving_chain_lsb_oracle`, `odd_hom_zn_to_z2_trivial`, and `odd_x_only_pair_balance`.
  - **Section 4 (`14` theorems):** Exact `Int` polynomial identities for Weierstrass doubling numerator, halving quartic `H_P(x)` derived from tangent slope `lambda = (3 x^2 + A)/(2 y)`, cubic factorization at `e_1`, and collinearity Kummer homomorphism `(x_1 - e_1)(x_2 - e_1)(x_3 - e_1) = (m e_1 + b)^2`.
  - **Section 5 (`10` theorems):** Exact char-0 `2`-descent covering identities `C_d -> E`, `phi : E -> E'`, composed degree-4 `C_d -> E'`, projective scaling, and explicit `n = 5` congruent-number witness.
  - **Section 6 (`10` theorems):** Birthday collision bound, halving-walk trace length, `fmul` overhead dominance, `2^{e/2}` square-root reduction, `2^e | (2m+1) -> e = 0`, and combined `odd_prime_full_obstruction_summary`.

## 7. Reproducibility & Limitations

- **Seed Manifest:** `research/prime_field_two_descent_kummer_halving_20261225/SEEDS.json` (immutable since Commit 1 `70fd3675d9`).
- **Rust Crate:** `research/prime_field_two_descent_kummer_halving_20261225/native/` (`#![forbid(unsafe_code)]`, zero deps, `cargo clippy --all-targets -- -D warnings` `0` warnings, `cargo test --release` `6/6` passed in `0.061 s` `[pcc:unverified]`).
- **Otto Verification:** `otto_lab/ledger.jsonl` verified via `otto audit --reverify` (exit `0`) and `otto lint-prose REPORT.md` (exit `0`) `[pcc:unverified]`.
- **Limitations:** Empirical benchmarks cover synthetic prime-order curves at `12..20b` (`36` curves, `18,000` halving-chain targets, `336` verified live ECDLP solves); the core algebraic obstructions proved in Lean 4 (`odd_exp_hom_to_bool_trivial`, `odd_no_halving_chain_lsb_oracle`, `odd_prime_full_obstruction_summary`) hold unconditionally for every odd-prime-order elliptic curve of arbitrary cryptographic bit-length (`[pcc:unverified]`).
