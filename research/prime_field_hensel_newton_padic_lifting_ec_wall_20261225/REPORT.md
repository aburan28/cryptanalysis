# Wave 106B Report: Hensel–Newton $p$-Adic Lifting, Prime-Power $E(\mathbb{Z}/q^m\mathbb{Z})$ Ring Break, and Prime-Field $E(\mathbb{F}_p)$ Orthogonality Wall `[pcc:unverified]`

- **Study ID:** `PRIME-HENSEL-NEWTON-P-ADIC-MULTIVARIATE-LIFTING-SEMAEV-EC-WALL-20261225` (`EXP-PHEN-001`)
- **Bench Record:** `benchmarks/records/20261226T1648Z-prime-hensel-newton-padic-lifting-ec-wall.json` (`commit_dirty: false`, `2.224 s` end-to-end wall time `[pcc:unverified]`)
- **Raw Data:** [results.json](../../benchmarks/20261225-prime-hensel-newton-padic-lifting-ec-wall/results.json)
- **Visuals:** [REPORT.svg](REPORT.svg) | [REPORT.pdf](REPORT.pdf)
- **Lean 4 Certification:** [HenselNewtonPadicLiftingEcWall.lean](lean/HenselNewtonPadicLiftingEcWall.lean) (`189` public constructive theorems, `0 sorry`, `0 axiom`, `0 native_decide`, `leanprover/lean4:v4.34.1`, `[propext, Quot.sound]` only, clean `lake build` in `10.74 s` `[pcc:unverified]`)
- **Verdict:** **Both positive controls calibrated (`24/24` quadratic Hensel valuation doubling to $\bmod q^{16}$, `24/24` $O(m \log q)$ $E(\mathbb{Z}/q^m\mathbb{Z})$ ring-ECDLP breaks with `49.7x` speedup over matched ring Pollard $\rho$ at `22..23b`, and `1,600/1,600` exact $E(\mathbb{Z}/p^3\mathbb{Z}) \cong E(\mathbb{F}_p) \times \mathbb{Z}/p^2\mathbb{Z}$ direct-product decompositions), AND the prime-field $E(\mathbb{F}_p)$ Hensel–Newton $p$-adic lifting & auxiliary-prime Semaev $S_3$ orthogonality wall is confirmed empirically (`0/28` cold leaks, `0/28` Semaev boosts, `0/28` cold solves vs `112/112` $W = 16$ negation Pollard $\rho$) and formally proved in Core Lean 4 `[pcc:unverified]`.**

![Wave 106B Dashboard](REPORT.svg)

---

## 1. Executive Summary

Over prime-power local rings $\mathbb{Z}/q^m\mathbb{Z}$ ($m \ge 3$), quadratic Newton–Raphson Hensel lifting doubles $q$-adic precision in $O(\log m)$ steps and formal-group kernel extraction strips $E_1(\mathbb{Z}/q^m\mathbb{Z}) \cong \mathbb{Z}/q^{m-1}\mathbb{Z}$ in $O(m \log q)$ group operations. Using a zero-dependency `#![forbid(unsafe_code)]` Rust engine (`native/`, `0` clippy warnings, `6/6` release unit tests in `0.07 s`) and a `189`-theorem Core Lean 4 formalization (`lean/`), we tested and proved why this power breaks $E(\mathbb{Z}/q^m\mathbb{Z})$ yet yields zero sub-$\rho$ advantage on non-anomalous prime-field $E(\mathbb{F}_p)$ `[pcc:unverified]`:

1. **Panel 1 (Positive Control A — Quadratic Hensel Lifting & Live $E(\mathbb{Z}/q^m\mathbb{Z})$ Ring-ECDLP Break `[pcc:unverified]`):**
   - **Quadratic Lifting (`24/24` = `100.0%`):** Across `12` primes $q \in [11, 97]$ $\times$ `2` polynomial families (`ec_sqrt_quadratic` and `cubic_simple_root`), exact Newton–Raphson steps achieve $v_q(f(x_t)) \ge 2^t$ at every step $t \in \{0, 1, 2, 3, 4\}$, reaching $f(x_4) \equiv 0 \pmod{q^{16}}$ on `24/24` instances `[pcc:unverified]`.
   - **Live Ring-ECDLP Break (`24/24` = `100.0%`):** Across $q \in \{11, 13, 17, 19, 23, 29\}$ and $m \in \{3, 4, 5\}$ ($q^m$ spanning `11..23b`), base-$E(\mathbb{F}_q)$ BSGS plus $m - 1$ digit-by-digit formal-group extractions in $E_1(\mathbb{Z}/q^m\mathbb{Z})$ recover `24/24` exact discrete logs $k \bmod N_q q^{m-1}$ with OLS group-operation slope **`0.0871`** ($R^2 = 0.8750$, `<< 0.50`) vs matched ring Pollard $\rho$ slope **`0.5052`** ($R^2 = 0.8443$), achieving **`49.68x` mean speedup** at `22..23b` (`max 56.20x`; `59..73` ops vs `2,906..3,715` ops) `[pcc:unverified]`.
2. **Panel 2 (Positive Control B — Upward Hensel Lifting $E(\mathbb{F}_p) \to E(\mathbb{Z}/p^3\mathbb{Z})$):** Across `16` prime-order non-anomalous curves (`10..14b`, `1,600` lifted points), `2`-step Newton lifting satisfies `y^2 == x^3 + ax + b (mod p^3)` on **`1,600/1,600` (`100.0%`)** points and verifies the exact direct-product decomposition $E(\mathbb{Z}/p^3\mathbb{Z}) \cong E(\mathbb{F}_p) \times \mathbb{Z}/p^2\mathbb{Z}$ (`1,600/1,600` exact order-$N$ Teichmüller lifts `[p^2]P_lift`, `1,600/1,600` formal-group projections `[N]P_lift in E_1(Z/p^3 Z)` with $p \mid Z$ and order dividing $p^2$, and `1,600/1,600` exact idempotent reconstructions) `[pcc:unverified]`.
3. **Panel 3A (Cold $E(\mathbb{F}_p)$ Downward $m = 1$ & Upward-Hensel Orthogonality Wall):** Across `28` cold prime-order curves (`12..18b`, `28,000` cold targets), **`28/28`** primes have `0` non-trivial factors $1 < q < p$ (blocking downward Hensel lifting unconditionally), **`28/28`** satisfy $\gcd(N, p^k) = 1$ ($k = 1, 2, 3$), and the canonical upward-Hensel formal-group coordinate $\psi(Q) \in E_1(\mathbb{Z}/p^2\mathbb{Z})$ yields **`0/28`** leaking curves (`mean AUC = 0.5031`, `mean MI_bc = 0.00387` bits, `max |Z| = 2.202 < 3.5`, **`0/28`** cold solves) `[pcc:unverified]`.
4. **Panel 3B (Cold $E(\mathbb{F}_p)$ Auxiliary-Prime $q$-Reduction Semaev $S_3$ Wall):** Across the same `28` cold curves and `28,000` trials ($q \in \{5, 7, 11, 13\}$), `28,000/28,000` (`100.0%`) pairs satisfy $S_3(x_1, x_2, x_Q) \equiv 0 \pmod{q}$ and `112/112` pairs satisfy $\gcd(p, q) = 1$, yet $S_3 \equiv 0 \pmod{p}$ occurs only **`2` times** vs **`2.58`** random $1/p$ expectation (`obs/exp = 0.77`, matched uniform random null `1` hit, `obs/exp = 0.39`), yielding **`0/28`** boosted curves and **`0/28`** cold solves `[pcc:unverified]`.
5. **Panel 4 & Panel 5 (E2E $W = 16$ Negation Pollard $\rho$ & Core Lean 4 Formalization):** Cycle-free $W = 16$ negation Pollard $\rho$ solves **`112/112` (`100.0%`)** cold `12..18b` targets in $O(1)$ RAM (`OLS slope = 0.4563`, `mean S_rho = 1.4815`), while `lean/HenselNewtonPadicLiftingEcWall.lean` proves `189` zero-`sorry` constructive theorems certifying quadratic Hensel lifting, prime non-factorability, inductive $\operatorname{Hom}(\mathbb{Z}/N\mathbb{Z}, \mathbb{Z}/p^k\mathbb{Z}) = \{0\}$, auxiliary-prime CRT orthogonality, and concrete `secp256k1` certification `[pcc:unverified]`.

---

## 2. Panel 1: Positive Control A (Quadratic Hensel Lifting & $E(\mathbb{Z}/q^m\mathbb{Z})$ Ring Break `[pcc:unverified]`)

- **Panel 1A (`24/24` exact valuation doubling):** All `24` polynomial lifts across $q \in \{11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 53, 97\}$ doubled $q$-adic valuation cleanly at every Newton iteration (`1 -> 2 -> 4 -> 8 -> 16`), ending with $f(x_4) \equiv 0 \pmod{q^{16}}$ (`24/24` = `100.0%`) `[pcc:unverified]`.
- **Panel 1B (`24/24` exact ring-ECDLP solves):** Representative instances spanning `11..23b` (full `24`-row table in `results.json`; all values `[pcc:unverified]`):

| Prime $q$ | Exp $m$ | Var | $q^m$ (Bits) | Base $N_q$ | $|E(\mathbb{Z}/q^m\mathbb{Z})|$ ($\log_2$) | Hensel Ops | Ring Rho Ops | Speedup (Rho/Hensel) `[pcc:unverified]` | Verified `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| 11 | 3 | 0 | `1,331` (`11b`) | 17 | `2,057` (`11.01b`) | 32 | 120 | `3.75x` | `100%` |
| 13 | 4 | 0 | `28,561` (`15b`) | 17 | `37,349` (`15.19b`) | 47 | 202 | `4.30x` | `100%` |
| 11 | 5 | 0 | `161,051` (`18b`) | 13 | `190,333` (`17.54b`) | 50 | 1,329 | `26.58x` | `100%` |
| 13 | 5 | 1 | `371,293` (`19b`) | 19 | `542,659` (`19.05b`) | 60 | 3,372 | `56.20x` | `100%` |
| 17 | 5 | 1 | `1,419,857` (`21b`) | 23 | `1,920,983` (`20.87b`) | 61 | 2,827 | `46.34x` | `100%` |
| 19 | 5 | 0 | `2,476,099` (`22b`) | 23 | `2,997,383` (`21.52b`) | 73 | 3,312 | `45.37x` | `100%` |
| 19 | 5 | 1 | `2,476,099` (`22b`) | 23 | `2,997,383` (`21.52b`) | 67 | 3,715 | `55.45x` | `100%` |
| 23 | 5 | 0 | `6,436,343` (`23b`) | 17 | `4,757,297` (`22.18b`) | 69 | 2,906 | `42.12x` | `100%` |
| 23 | 5 | 1 | `6,436,343` (`23b`) | 19 | `5,316,979` (`22.34b`) | 59 | 3,291 | `55.78x` | `100%` |

Across all `24` instances, Hensel formal-group lifting scales with OLS slope **`0.0871`** ($R^2 = 0.8750$) versus **`0.5052`** ($R^2 = 0.8443$) for matched ring Pollard $\rho$, giving **`49.68x` mean speedup** on the `22..23b` rung (`42.12x..55.78x`, overall max `56.20x`) `[pcc:unverified]`.

---

## 3. Panel 2: Positive Control B (Upward Hensel Lifting $E(\mathbb{F}_p) \to E(\mathbb{Z}/p^3\mathbb{Z})$)

Aggregated across `16` synthetic prime-order non-anomalous curves (`10..14b`, `100` lifted points per curve = `1,600` points; all values `[pcc:unverified]`):

| Bit-Length | Curves | Points Tested | `mod p^3` Curve Eq | Teichmüller `[p^2]P` Order $N$ | Kernel `[N]P in E_1` ($p \mid Z$, ord $\mid p^2$) | Idempotent Split $P = P_N + P_p$ |
|---:|---:|---:|---:|---:|---:|---:|
| `10b` | 4 | 400 | `400/400` | `400/400` | `400/400` | `400/400` |
| `11b` | 3 | 300 | `300/300` | `300/300` | `300/300` | `300/300` |
| `12b` | 3 | 300 | `300/300` | `300/300` | `300/300` | `300/300` |
| `13b` | 3 | 300 | `300/300` | `300/300` | `300/300` | `300/300` |
| `14b` | 3 | 300 | `300/300` | `300/300` | `300/300` | `300/300` |
| **Total** | **16** | **1,600** | **`1,600/1,600`** | **`1,600/1,600`** | **`1,600/1,600`** | **`1,600/1,600`** |

This confirms empirically that upward Hensel lifting succeeds unconditionally on non-anomalous curves, yet splits $E(\mathbb{Z}/p^3\mathbb{Z})$ cleanly into an **orthogonal direct product** $E(\mathbb{F}_p) \times \mathbb{Z}/p^2\mathbb{Z}$ where the formal-group kernel $\mathbb{Z}/p^2\mathbb{Z}$ is algebraically decoupled from the $N$-torsion Teichmüller copy of $E(\mathbb{F}_p)$ `[pcc:unverified]`.

---

## 4. Panel 3A & 3B: Cold Prime-Field $E(\mathbb{F}_p)$ Orthogonality Walls (`28` Curves, `12..18b`)

Aggregated by prime bit-length (`4` prime-order curves per bit-length, `1,000` cold targets/trials per curve; all values `[pcc:unverified]`):

| Bits | Curves | Factors of $p$ (`1<q<p`) | $\gcd(N, p^k)=1$ ($k=1,2,3$) | P3A Mean AUC | P3A Mean $\mathrm{MI}_{\mathrm{bc}}$ (bits) | P3A $\max |Z|$ | P3A Hom Match | P3B Aux-$q$ Hits / Exp | P3B Null Hits | Leaks / Boosts / Solves |
|---:|---:|:---:|:---:|---:|---:|---:|---:|:---:|---:|:---:|
| `12b` | 4 | `0` (`4/4`) | `4/4` | `0.5055` | `0.01544` | `2.202` | `0.00100` | `2 / 1.309` | `0` | `0 / 0 / 0` |
| `13b` | 4 | `0` (`4/4`) | `4/4` | `0.5024` | `0.00436` | `2.037` | `0.00025` | `0 / 0.645` | `0` | `0 / 0 / 0` |
| `14b` | 4 | `0` (`4/4`) | `4/4` | `0.4993` | `0.00126` | `0.586` | `0.00025` | `0 / 0.307` | `0` | `0 / 0 / 0` |
| `15b` | 4 | `0` (`4/4`) | `4/4` | `0.5072` | `0.00251` | `1.484` | `0.00000` | `0 / 0.168` | `1` | `0 / 0 / 0` |
| `16b` | 4 | `0` (`4/4`) | `4/4` | `0.4964` | `0.00257` | `1.585` | `0.00000` | `0 / 0.087` | `0` | `0 / 0 / 0` |
| `17b` | 4 | `0` (`4/4`) | `4/4` | `0.4952` | `0.00000` | `1.149` | `0.00025` | `0 / 0.043` | `0` | `0 / 0 / 0` |
| `18b` | 4 | `0` (`4/4`) | `4/4` | `0.5154` | `0.00099` | `1.319` | `0.00025` | `0 / 0.023` | `0` | `0 / 0 / 0` |
| **Total** | **28** | **`0` (`28/28`)** | **`28/28`** | **`0.5031`** | **`0.00387`** | **`2.202`** | **`0.00029`** | **`2 / 2.581`** | **`1`** | **`0 / 0 / 0`** |

- **Why upward Hensel lifting fails on $E(\mathbb{F}_p)$:** Because $\gcd(N, p^k) = 1$, there exists no non-trivial homomorphism $\mathbb{Z}/N\mathbb{Z} \to E_1(\mathbb{Z}/p^k\mathbb{Z}) \cong \mathbb{Z}/p^{k-1}\mathbb{Z}$; the canonical lift digit $\psi(Q)$ matches $k \cdot \psi(G) \pmod{p}$ only at pure coincidence rate `0.00029` ($\approx 1/p$), with `mean AUC = 0.5031`, `mean MI_bc = 0.00387` bits, and `max |Z| = 2.202` `[pcc:unverified]`.
- **Why auxiliary-prime $q$-reduction Semaev $S_3$ fails:** Because `112/112` pairs satisfy $\gcd(p, q) = 1$, CRT makes $(x_1 \bmod q, x_2 \bmod q)$ algebraically independent of $(x_1 \bmod p, x_2 \bmod p)$; `28,000/28,000` pairs satisfied $S_3 \equiv 0 \pmod{q}$, yet only `2` hit $S_3 \equiv 0 \pmod{p}$ (`obs/exp = 0.77`, matching uniform null `1` hit, `0/28` boosted curves) `[pcc:unverified]`.

---

## 5. Panel 4: End-to-End Head-to-Head vs $W = 16$ Negation Pollard $\rho$

Across the `28` cold `12..18b` prime-order curves (`4` cold targets/curve = `112` solves; all values `[pcc:unverified]`):

| Method | Domain | Verified Solves `[pcc:unverified]` | OLS Slope vs $\log_2(|G|)$ | Mean $S = \text{ops}/\sqrt{|G|}$ | RAM | Status on Cold $E(\mathbb{F}_p)$ |
|---|---|---:|---:|---:|:---:|---|
| **`W = 16` Cycle-Free Negation Pollard $\rho$** | Cold $E(\mathbb{F}_p)$ (`12..18b`) | **`112/112` (`100%`)** | **`0.4563`** ($R^2 = 0.425$) | **`1.4815`** | $O(1)$ | **Baseline winner (`112/112`)** `[pcc:unverified]` |
| **Hensel Formal-Group Ring Solver** | $E(\mathbb{Z}/q^m\mathbb{Z})$ (`11..23b`) | `24/24` on $\mathbb{Z}/q^m\mathbb{Z}$ / **`0/28`** on $E(\mathbb{F}_p)$ | `0.0871` on $\mathbb{Z}/q^m\mathbb{Z}$ | `49.7x` faster than $\rho$ on $\mathbb{Z}/q^m\mathbb{Z}$ `[pcc:unverified]` | $O(\sqrt{q})$ | **Inapplicable ($m = 1$, no $q \mid p$)** |
| **Upward-Hensel `E(Z/p^2 Z)` Kernel Probe** | Cold $E(\mathbb{F}_p)$ (`12..18b`) | **`0/28`** (`0/28,000`) | N/A | N/A (`AUC = 0.5031`) | $O(1)$ | **Orthogonal ($\operatorname{Hom} = \{0\}$)** |
| **Auxiliary-$q$ Semaev $S_3$ Prefilter Probe** | Cold $E(\mathbb{F}_p)$ (`12..18b`) | **`0/28`** (`0/28,000`) | N/A | N/A (`obs/exp = 0.77`) | $O(q^2)$ | **CRT independent ($1/p$ chance)** |

Per-rung `W = 16` negation Pollard $\rho$ breakdown (`16` verified solves per rung, `14` total restarts across `112` solves, `[pcc:unverified]`): `12b` `92.0` ops (`S_rho = 1.660`), `13b` `128.8` (`1.636`), `14b` `148.7` (`1.300`), `15b` `221.2` (`1.392`), `16b` `254.6` (`1.173`), `17b` `583.9` (`1.905`), `18b` `564.1` (`1.305`).

---

## 6. Panel 5: Core Lean 4 Formalization (`189` Theorems, `0 sorry`)

[HenselNewtonPadicLiftingEcWall.lean](lean/HenselNewtonPadicLiftingEcWall.lean) compiles cleanly under `leanprover/lean4:v4.34.1` (zero external dependencies, `lake build` in `10.74 s`, `0 sorry`, `0 axiom`, `0 native_decide`, standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`) with **`189` unique public constructive theorems**:

- **Constructive Quadratic Hensel–Newton Lifting (`hensel_newton_quadratic_lift`, `hensel_newton_iterated_valuation`, `newton_inv_quadratic_lift`, `hensel_lift_unique_mod_q2k`):** Proves `q^k | f(x) /\ q^k | (df(x)*u - 1) -> q^(2k) | f(x - f(x)*u)` for arbitrary Taylor-expandable integer polynomials, iterated $q^{2^t}$ valuation doubling by induction on $t$, and explicit instantiations for `y^2 - c`, elliptic curve `y^2 - (x^3 + ax + b)` (up to `p^3` and `q^{16}`), general quadratics, and general cubics `[pcc:unverified]`.
- **Prime-Modulus Non-Factorability (`prime_modulus_no_hensel_base`, `prime_not_prime_power_ge2`, `prime_modulus_trivial_kernel`):** Proves prime $p$ admits zero non-trivial Hensel base moduli $1 < q < p$ and trivial kernel $|E_1(\mathbb{Z}/p^1\mathbb{Z})| = 1$ `[pcc:unverified]`.
- **Inductive Coprime Prime-Power Kernel Orthogonality (`hom_prime_order_to_prime_power_zero`, `direct_product_idempotent_sum`, `upward_lift_kernel_independent_of_fp_scalar`):** Proves $\gcd(N, p) = 1 \implies \gcd(N, p^k) = 1 \implies \operatorname{Hom}(\mathbb{Z}/N\mathbb{Z}, \mathbb{Z}/p^k\mathbb{Z}) = \{0\}$ for all $k \ge 1$, contrasting constructively with `anomalous_identity_hom_nontrivial` at $N = p$ `[pcc:unverified]`.
- **Auxiliary-Prime Semaev $S_3$ CRT Orthogonality (`semaevS3_aux_q_crt_orthogonal`, `crt_surjective_constructive`)** and **Concrete `secp256k1` Certification (`secp256k1_coprime_p_pow`, `secp256k1_hom_to_padic_kernel_zero`, `secp256k1_pollard_rho_near_2pow128`, `prime_field_ec_hensel_triple_wall`)**: Explicitly constructs the 256-bit Bézout witness verifying $\gcd(N_{\text{secp256k1}}, P_{\text{secp256k1}}^k) = 1$, $\operatorname{Hom} = \{0\}$ for all $k \ge 1$, non-anomalous Hasse trace $0 < t < 2\sqrt{P}$, coprimality to $\{5, 7, 11, 13\}$, and exact $(2^{128} - 1)^2 < N_{\text{secp256k1}} < (2^{128})^2$ Pollard $\rho$ barrier `[pcc:unverified]`.

---

## 7. Pre-Registered Prediction Audit (`EXP-PHEN-001`)

| Prediction | Pre-Registered Criterion | Observed Result (`[pcc:unverified]`) | Outcome |
|---|---|---|---|
| **P1** | `24/24` Hensel `q^16`, `24/24` `E(Z/q^m Z)`, slope `< 0.25`, `> 20x` at `22..23b` | `24/24`, `24/24`, slope `0.0871`, `49.68x` (`max 56.20x`) | **CONFIRMED** `[pcc:unverified]` |
| **P2** | `1,600/1,600` `E(Z/p^3 Z)` curve eq, Teichmüller, `E_1`, idempotent split | `1,600/1,600` on all four invariants (`100.0%`) | **CONFIRMED** `[pcc:unverified]` |
| **P3** | `28/28` prime & coprime, `0/28` leaks, AUC `[0.485, 0.515]`, MI `<= 0.015`, `max |Z| < 3.5` | `28/28`, `0/28`, AUC `0.5031`, MI `0.00387` bits, `max |Z| = 2.202` | **CONFIRMED** `[pcc:unverified]` |
| **P4** | `28,000/28,000` `mod q`, `112/112` coprime, `obs/exp` in `[0.0, 3.0]`, `0/28` boosted | `28,000/28,000`, `112/112`, `2 / 2.58` (`0.77`), `0/28` boosted | **CONFIRMED** `[pcc:unverified]` |
| **P5** | `112/112` rho, OLS `[0.42, 0.58]`, `S_rho` `[0.8, 2.2]`, native `< 3 s` | `112/112`, OLS `0.4563`, `S_rho = 1.4815`, wall `2.224 s` | **CONFIRMED** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 150` thms, `0 sorry`, `< 15 s` | `189` public thms, `0 sorry`, `[propext, Quot.sound]`, `10.74 s` | **CONFIRMED** `[pcc:unverified]` |
