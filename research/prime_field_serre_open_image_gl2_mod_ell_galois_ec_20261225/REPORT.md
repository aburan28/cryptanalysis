# Wave 103B Report: Serre's Open Image Theorem, `GL_2(F_ell)` Frobenius Conjugacy Classes, Schoof–CRT Trace Reconstruction, and the `E[N]` Eigenspace Isolation Wall on Cold Prime-Order $E(\mathbb{F}_p)$

- **Study ID:** `PRIME-SERRE-OPEN-IMAGE-GL2-MOD-ELL-GALOIS-REP-EC-WALL-20261225`
- **Expspec ID:** `EXP-PGAL-001`
- **Branch:** `research/prime-serre-open-image-gl2-mod-ell-galois-ec-20261225`
- **Benchrec Record:** [`20261226T1530Z-prime-serre-open-image-gl2-mod-ell-galois-ec.json`](../../benchmarks/records/20261226T1530Z-prime-serre-open-image-gl2-mod-ell-galois-ec.json) (`commit_dirty: false`, `wall_s: 0.781 s` `[pcc:unverified]`)
- **Raw Evidence:** [`results.json`](../../benchmarks/20261225-prime-serre-open-image-gl2-mod-ell-galois-ec/results.json) (SHA-256 `053657800b8e8d5c1c04d3c2231eb469b0a297f70deea33e76cb2f5f585bacdb` `[pcc:unverified]`)
- **Visuals:** [`REPORT.svg`](REPORT.svg), [`REPORT.pdf`](REPORT.pdf)
- **Lean 4 Formalization:** [`SerreOpenImageGl2ModEllGaloisEcWall.lean`](lean/SerreOpenImageGl2ModEllGaloisEcWall.lean) (`267` public constructive theorems, `0 sorry`, `[propext, Quot.sound]` only, `2.36 s` single-thread verify `[pcc:unverified]`)
- **Verdict:** **CLOSED_OBSTRUCTION (Scoped Negative on Cold Prime-Order $E(\mathbb{F}_p)$)** — all `GL_2(F_ell)` positive controls succeed at `100.0%` (`24/24` exact Schoof–CRT `#E(F_p)` recoveries with `168/168` traces and `OLS = 0.0949`; `128/128` exact Borel parity and `800/800` EC Pohlig–Hellman solves across `16` `19`-smooth curves at `OLS = 0.1089`; `1,600/1,600` `G_1` and `1,600/1,600` `G_2` Frobenius checks plus `16/16` verified Tate pairing solves on `k = 2` supersingular curves), whereas across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12..18b`, `28,000` cold targets) **`196/196` (`100.0%`)** curve-prime pairs satisfy $\det(I - M_{\pi,\ell}) \equiv N \not\equiv 0 \pmod{\ell}$ (**`0/196` Borel `1`-eigenvalues**), `28/28` curves isolate $G_1 = E(\mathbb{F}_p)$ from the exponentially distant $p$-eigenspace $G_2$ (`0/28` $\mathbb{F}_p$-rational $p$-eigenvectors, `min k = 247`, `median k/N = 0.4166`, $G_2$ bit-width `OLS = 1.0622`), and `GL_2(F_ell)` conjugacy classes plus point-level $\psi_\ell(x(Q))$ Legendre residues ($\ell \in \{3, 5, 7\}$) leak **`0/28` curves** (`mean AUC = 0.5005`, `mean MI_bc = 0.000450` bits, `max |Z| = 2.573 < 3.5`), leaving `W = 16` negation Pollard $\rho$ (`112/112` verified, `OLS = 0.5203`, `720 B` `O(1)` RAM) unchallenged `[pcc:unverified]`.

---

## 1. Executive Summary & Decision-Rule Audit

| Panel | Target Regime | Method | Exact Checks / Solves | Scaling / Information Metric | Outcome |
|---|---|---|---:|---|---|
| **Panel 1A (Control A1)** | `24` curves (`12..18b`, $\ell \in \{2..17\}$) | Live Schoof `GL_2(F_ell)` + CRT (`M = 510,510`) | `24/24` curves, `168/168` traces (`100.0%`) `[pcc:unverified]` | `fmul OLS = 0.0949 << 0.50` `[pcc:unverified]` | **PASS (Order only)** `[pcc:unverified]` |
| **Panel 1B (Control A2)** | `16` `19`-smooth curves (`14..22b`, `800` targets) | Borel parity + EC Pohlig–Hellman | `128/128` Borel parity, `800/800` PH (`100.0%`) `[pcc:unverified]` | `op OLS = 0.1089 < 0.15 << 0.50` `[pcc:unverified]` | **PASS (Smooth PH)** `[pcc:unverified]` |
| **Panel 2 (Control B)** | `16` `k = 2` supersingular curves (`12..20b`) | `diag(1, p mod N)` eigenspaces + Tate pairing | `1,600/1,600` $G_1$, `1,600/1,600` $G_2$, `16/16` Tate `[pcc:unverified]` | `16/16` $G_1 \cap G_2 = \{\mathcal{O}\}$, non-deg $e_N$ `[pcc:unverified]` | **PASS (`k = 2` split)** `[pcc:unverified]` |
| **Panel 3A (Cold Wall A)** | `28` cold prime-order $E(\mathbb{F}_p)$ (`12..18b`) | `GL_2(F_ell)` classes & $\ell = N$ `G_2` isolation | `196/196` $\det(I - M) \ne 0$, **`0/196` Borel**, `28/28` $p \ne 1 \bmod N$ `[pcc:unverified]` | `min k = 247`, `med k/N = 0.4166`, `0/28` $\mathbb{F}_p$ $p$-eigs `[pcc:unverified]` | **WALL CONFIRMED** `[pcc:unverified]` |
| **Panel 3B (Cold Wall B)** | `28` cold curves (`28,000` cold targets) | `GL_2` invariance + $\left(\frac{\psi_\ell(x(Q))}{p}\right)$ ($\ell \in \{3,5,7\}$) | `0/84,000` $\psi_\ell$ zeros, **`0/28` curves leaked**, `0/28` solves `[pcc:unverified]` | `AUC = 0.5005`, `MI_bc = 0.000450` b, `max \|Z\| = 2.573` `[pcc:unverified]` | **ZERO LEAKAGE** `[pcc:unverified]` |
| **Panel 4 (E2E Cold)** | `28` cold curves (`12..18b`, `112` targets) | `W = 16` negation Pollard $\rho$ vs $G_2$ floor | `112/112` verified (`100.0%`, `25` restarts) `[pcc:unverified]` | Rho `OLS = 0.5203` (`S = 1.961`, `720 B`) vs $G_2$ `OLS = 1.0622` `[pcc:unverified]` | **GENERIC $\Omega(\sqrt{N})$ FLOOR** `[pcc:unverified]` |
| **Panel 5 (Lean 4)** | Core Lean 4 `v4.34.1` (zero external deps) | Constructive formal proofs | `267` theorems (`>= 150` target), `0 sorry` `[pcc:unverified]` | `[propext, Quot.sound]` only, `2.36 s` `-j1` verify `[pcc:unverified]` | **CERTIFIED** `[pcc:unverified]` |

All six pre-registered predictions (`P1`–`P6`) and all three decision rules (`R1`–`R3`) passed with zero invalidations `[pcc:unverified]`.

---

## 2. Panel 1 & Panel 2: `GL_2(F_ell)` Schoof–CRT, Borel Smooth-Order PH, & `k = 2` Eigenspace Positive Controls

- **Panel 1A (Live Schoof–CRT `#E(F_p)` Recovery):** Across `24` curves (`12..18b`) and $\ell \in \{2, 3, 5, 7, 11, 13, 17\}$ ($\prod \ell = 510{,}510 > 4\sqrt{2^{24}} = 16{,}384$), working directly in $\mathbb{F}_p[x]/(\psi_\ell(x))$ recovers **`168/168` (`100.0%`)** exact trace residues $t \bmod \ell$ and **`24/24` (`100.0%`)** exact curve orders `#E(F_p) = p + 1 - t` at field-mul `OLS = 0.0949 << 0.50` `[pcc:unverified]`.
- **Panel 1B (Borel-Reducible Smooth-Order PH):** Across `16` cyclic `19`-smooth curves (`14..22b`), exact Borel parity $\det(I - M_{\pi,\ell}) \equiv 0 \pmod{\ell} \iff \ell \mid \#E(\mathbb{F}_p)$ holds on **`128/128` (`100.0%`)** pairs ($\ell \in \{2..19\}$), and live EC Pohlig–Hellman solves **`16/16` curves (`800/800` exact targets)** at group-op `OLS = 0.1089 < 0.15 << 0.50` (`363.8 ms` combined across Panels 1A and 1B) `[pcc:unverified]`.
- **Panel 2 (`k = 2` Supersingular Eigenspace Splitting):** Across `16` supersingular curves $y^2 = x^3 + x$ ($p \equiv 3 \pmod 4$, $p \equiv -1 \pmod N$, `12..20b`), Frobenius fixes `1,600/1,600` (`100.0%`) points in $G_1 = E(\mathbb{F}_p)[N]$ and acts as $\pi(Q) = -Q = [p]Q$ on `1,600/1,600` (`100.0%`) points in $G_2 = \phi(G_1) \subset E[N](\mathbb{F}_{p^2})$, with `16/16` $G_1 \cap G_2 = \{\mathcal{O}\}$ and `16/16` (`100.0%`) verified non-degenerate reduced Tate pairing solves $e_N(G_1, G_2)$ (`8.8 ms`) `[pcc:unverified]`.

| Bit-length $b$ | P1A Schoof–CRT (`mean fmuls`) | P1B Smooth PH (`Borel par`, `mean ops`) | P2 `k = 2` $G_1$ / $G_2$ Frobenius | P2 Tate Solves |
|---:|---:|---:|---:|---:|
| `12b` | `3/3` (`5.53M`) | — | `200/200` & `200/200` | `2/2` |
| `13b` | `3/3` (`5.19M`) | — | `200/200` & `200/200` | `2/2` |
| `14b` | `3/3` (`5.59M`) | `100/100` (`16/16`, `205.0`) | `200/200` & `200/200` | `2/2` |
| `15b` | `3/3` (`5.87M`) | `100/100` (`16/16`, `211.8`) | `200/200` & `200/200` | `2/2` |
| `16b` | `4/4` (`6.45M`) | `100/100` (`16/16`, `298.7`) | `200/200` & `200/200` | `2/2` |
| `17b` | `4/4` (`7.36M`) | `100/100` (`16/16`, `302.9`) | `200/200` & `200/200` | `2/2` |
| `18b` | `4/4` (`7.62M`) | `100/100` (`16/16`, `278.3`) | `200/200` & `200/200` | `2/2` |
| `19b / 20b / 22b` | — | `100/100` ea (`325.2 / 241.8 / 457.2`) | `200/200` & `200/200` (`20b`) | `2/2` (`20b`) |

*(All table values `[pcc:unverified]`.)*

---

## 3. Panel 3A & Panel 3B: Cold Prime-Order $E(\mathbb{F}_p)$ Zero-Borel, `G_2` Isolation, & Division-Orbit Wall

Across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`4` each at `12..18b`, prime $N = \#E(\mathbb{F}_p) > 19$, `28,000` cold targets):

1. **Panel 3A (Zero-Borel-Eigenvalue & Conditioned Chebotarev Law):**
   - **`196/196` (`100.0%`)** curve-prime pairs ($\ell \in \{2, 3, 5, 7, 11, 13, 17\}$) satisfy $\det(I - M_{\pi,\ell}) \equiv N \not\equiv 0 \pmod{\ell}$ (`196/196` Schoof parity) — **`0/196` Borel `1`-eigenvalues** and zero Pohlig–Hellman factors `[pcc:unverified]`.
   - At $\ell = 2$, `28/28` (`100.0%`) are non-split Cartan ($X^2 + X + 1$ irreducible). At $\ell = 3$, **`0/28` (`0.0%`) are split Cartan** (`16` non-split, `12` unipotent) because excluding eigenvalue `1` leaves only `F_3^* \ {1} = {2}` (proved formally in Lean 4!). Across all odd primes $\ell \in \{3, 5, 7, 11, 13, 17\}$, empirical split-vs-non-split Cartan fraction is **`53 / (53 + 92) = 0.3655`** (`36.6%`), matching the exact Borel-excluded Chebotarev law `0.3424` (rising from `0%` at $\ell = 3$ to `36.0% / 45.8% / 46.2% / 44.4% / 33.3%` at $\ell = 5, 7, 11, 13, 17$) `[pcc:unverified]`.
   - At $\ell = N$: `28/28` curves satisfy $p \not\equiv 1 \pmod N$ ($\gcd(p - 1, N) = 1$, distinct eigenvalues $\{1, p \bmod N\}$), `0/28` admit any $\mathbb{F}_p$-rational $p$-eigenvector ($G_2 \cap E(\mathbb{F}_p) = \{\mathcal{O}\}$), and embedding degree $k = \operatorname{ord}_N(p)$ is exponential (`min k = 247 >> 12`, `median k/N = 0.4166`, mean `G_2` bit-width `2.41M` bits at `18b`, `OLS = 1.0622 >> 0.50`) `[pcc:unverified]`.
2. **Panel 3B (`GL_2` Curve-Invariance & Division-Orbit Scalar Independence):**
   - `GL_2(F_ell)` Frobenius conjugacy classes depend strictly on $(E, p, \ell)$ (`100.0%` target-independent, `MI = 0.000000` bits across `28,000` cold targets) `[pcc:unverified]`.
   - Point-level Legendre residues $r_\ell(Q) = \left(\frac{\psi_\ell(x(Q))}{p}\right)$ ($\ell \in \{3, 5, 7\}$, `0/84,000` zeros) show zero scalar leakage: `mean AUC = 0.5005` (pooled `0.5004 / 0.5043 / 0.4966`), `mean MI_bc = 0.000450` bits (pooled `0.000000 / 0.000028 / 0.000007` bits; 3-bit tuple `0.001107` bits), `max |Z| = 2.573 < 3.5` (pooled `|Z| = 0.128 / 1.446 / 1.122`), **`0/28` curves leaked**, `0/28` cold solves (`45.8 ms`) `[pcc:unverified]`.

| Bit-length $b$ | P3A `min k` (`med k/N`) | P3A Mean $G_2$ Bits | P3B Mean `AUC` | P3B Mean `MI_bc` (b) | P3B `max \|Z\|` | P4 Rho Solved | P4 Mean Rho Ops (`S`) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `2,268` (`0.9997`) | `34,259` | `0.4984` | `0.00024` | `1.620` | `16/16` | `73.8` (`1.539`) |
| `13b` | `769` (`0.2499`) | `32,624` | `0.4951` | `0.00067` | `2.573` | `16/16` | `124.3` (`1.775`) |
| `14b` | `247` (`0.2647`) | `41,448` | `0.5052` | `0.00038` | `1.748` | `16/16` | `197.3` (`2.067`) |
| `15b` | `4,206` (`0.2917`) | `95,866` | `0.4953` | `0.00050` | `2.347` | `16/16` | `358.7` (`2.755`) |
| `16b` | `2,920` (`0.1548`) | `178,197` | `0.4969` | `0.00005` | `1.263` | `16/16` | `423.6` (`2.176`) |
| `17b` | `6,756` (`0.2381`) | `410,480` | `0.5093` | `0.00058` | `2.087` | `16/16` | `458.9` (`1.712`) |
| `18b` | `95,358` (`1.0000`) | `2,414,736` | `0.5034` | `0.00074` | `2.547` | `16/16` | `602.9` (`1.705`) |

*(All table values `[pcc:unverified]`.)*

---

## 4. Panel 4 & Panel 5: E2E Head-to-Head Benchmarks & Core Lean 4 Formalization

- **Panel 4 (E2E Benchmarks):** Cycle-free `W = 16` negation Pollard $\rho$ (Teske `16`-adding negation walk with memoryless 2-cycle doubling escape and Brent detection) verifies **`112/112` (`100.0%`)** exact cold solves in `9.2 ms` with `OLS = 0.5203`, `mean S_rho = 1.9611`, `25` restarts, and constant `720 B` (`O(1)`) RAM — strictly unchallenged by Borel-PH (`16/16` smooth `OLS = 0.1089` vs `0/28` cold), Schoof–CRT (`24/24` curve order vs `0/28` cold ECDLP), and the `E[N]` $G_2$-eigenspace bit-width floor `ord_N(p) * log2(p)` (`OLS = 1.0622 >> 0.50`) `[pcc:unverified]`.
- **Panel 5 (Core Lean 4 Formalization):** [`lean/SerreOpenImageGl2ModEllGaloisEcWall.lean`](lean/SerreOpenImageGl2ModEllGaloisEcWall.lean) compiles cleanly under `leanprover/lean4:v4.34.1` (`2.36 s` single-thread verify, `0` warnings) with **`267` public constructive theorems**, `0 sorry`, zero external dependencies, and standard axioms **`[propext, Quot.sound]` only** `[pcc:unverified]`. Key certified theorems:
  1. **`frob_det_one_minus_eq_order` & `mat2_mod_conj_det_one_minus`:** Exact $2 \times 2$ identity $\det(I - M) = 1 - \operatorname{Tr}(M) + \det(M) = p + 1 - t = \#E(\mathbb{F}_p)$ (conjugation-invariant mod $\ell$), proving `1` is a mod-$\ell$ eigenvalue of $M_{\pi,\ell}$ iff $\ell \mid \#E(\mathbb{F}_p)$ `[pcc:unverified]`;
  2. **`prime_order_no_small_borel_eigenvalue`, `odd_prime_order_ell2_no_root`, `prime_order_ell3_no_split_cartan_disc`:** Prime $N = \#E(\mathbb{F}_p)$ and $1 < \ell < N \implies \det(I - M_{\pi,\ell}) \not\equiv 0 \pmod{\ell}$ unconditionally, with forced non-split Cartan at $\ell = 2$ and zero split Cartan at $\ell = 3$ `[pcc:unverified]`;
  3. **`frob_eigenspaces_disjoint`, `g2_rational_iff_ord_divides`, `k2_supersingular_is_mult_order`:** Whenever $\gcd(p - 1, N) = 1$ ($p \not\equiv 1 \pmod N$), $G_1 \cap G_2 = \{\mathcal{O}\}$, and $G_2 \subset E(\mathbb{F}_{p^d}) \iff \operatorname{ord}_N(p) \mid d$ (with exact $k = 2$ split when $p \equiv -1 \pmod N$) `[pcc:unverified]`;
  4. **`schoof_crt_unique_order` & `gl2_observable_target_invariant`:** Unique CRT trace reconstruction from $\ell \in \{2..17\}$ (`M = 510,510`) and zero distinguishing advantage for target-invariant `GL_2(F_ell)` observables `[pcc:unverified]`;
  5. **`secp256k1_no_borel_all_ten_primes`, `secp256k1_eigenspaces_disjoint`, `secp256k1_mov_immune_d1..d12`, `wave103b_secp256k1_unified_gl2_wall`:** Certifies $\det(I - M_{\pi,\ell}) = \text{secp256k1\_N} \not\equiv 0 \pmod{\ell}$ for all $\ell \in \{2, 3, 5, 7, 11, 13, 17, 19, 23, 29\}$, exact Bézout `rfl` witness for $\gcd(P - 1, N) = 1$ ($G_1 \cap G_2 = \{\mathcal{O}\}$), MOV immunity for $d \in \{1..12\}$, and the `2^{128}` Pollard $\rho$ barrier `[pcc:unverified]`.
