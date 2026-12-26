# Report: Smooth Quadratic-Twist $E^d(\mathbb{F}_p)$ Coupling & Shared-$x$-Only ($S_m, L_2, \psi_\ell$) Orthogonality Audit on Prime-Order $E(\mathbb{F}_p)$ (`PRIME-SMOOTH-TWIST-COUPLING-20261225`)

- **Study ID:** `PRIME-SMOOTH-TWIST-COUPLING-20261225`
- **Expspec ID:** `EXP-PSTC-001`
- **Branch:** `research/prime-smooth-twist-coupling-20261225` (based on `90d8b167a9`)
- **Benchrec Record:** `benchmarks/records/20261225T1956Z-prime-smooth-twist-coupling.json` (`commit_dirty: false`, `wall_s = 8.959 s`, commit `3537b61685` `[pcc:unverified]`)
- **Raw Data:** `benchmarks/20261225-prime-smooth-twist-coupling/results.json` (`sha256: 2805a00e7e3224d4ad7beb9fd89de85aeacad65dc1bceba45421c3b87313395b` `[pcc:unverified]`)
- **Visuals:** `REPORT.svg` and `REPORT.pdf` (generated directly from `results.json` via `render_visuals.py`)
- **Formalization:** `lean/SmoothTwistCoupling.lean` (`leanprover/lean4:v4.34.1`, `76` theorems, `0 sorry`, standard axioms only, `lake build` in `1.67 s` `[pcc:unverified]`)
- **Evidence Hygiene:** All empirical counts, ratios, timings, and findings below are tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 54A Summary Figure](REPORT.svg)

## 1. Executive Summary

We audited whether a **completely broken $101$-smooth quadratic twist $E^d(\mathbb{F}_p)$** (`largest_prime_factor(#E^d) <= 101`, `100.0%` solved by live Pohlig--Hellman + BSGS in `< 0.05 ms` `[pcc:unverified]`) can leak **any** sub-$\rho$ advantage into cold coordinate-only ECDLP on prime-order $E(\mathbb{F}_p)$ (`#E(F_p) = N` prime), despite both curves sharing the **exact same** $x$-only Semaev summation polynomials $S_m$, doubling Lattès map $L_2(x)$, and division polynomials $\psi_\ell(x)$ over $\mathbb{F}_p$.

**Verdict (Scoped Negative Result + Sharp Positive Control `[pcc:unverified]`):**
1. **Shared-$x$ identity and Frobenius orthogonality hold at `100.0%`:** Across `32` synthetic prime-order curves (`14..22b`), `22,400 / 22,400` $S_3$ triples, `22,400 / 22,400` $L_2$ doublings, and `89,600 / 89,600` $\psi_\ell$ evaluations ($\ell \in \{2, 3, 5, 7\}$) hold identically on both $E(\mathbb{F}_p)$ and $E^d(\mathbb{F}_p)$, while Frobenius $\pi$ in $E(\mathbb{F}_{p^2})$ splits `11,200 / 11,200` mixed sums cleanly into $E^+ \oplus E^-$ with `gcd(N, #E^d) = 1` on `32 / 32` curves (`[pcc:unverified]`).
2. **Active Twist-Fault Positive Control (`2A`) recovers `32/32` (`100.0%`) full secret keys in `< 0.06 ms`:** Feeding $x(R_d) \in x(E^d(\mathbb{F}_p))$ into an unguarded $x$-only differential ladder oracle $x([k]R_d)$ recovers `32/32` exact $k \bmod M$ (`99.981%` mean bit fraction) and `32/32` exact full secrets $k \in [1, N-1]$ verified by $[k_{\text{rec}}]G == Q$ (`mean = 0.032 ms`, `max = 0.053 ms` `[pcc:unverified]`).
3. **All three cold channels (`2B`) leak identically zero advantage:**
   - **Cold Shared-$S_3$ (`2B(i)`):** **`0 / 102,400`** $\mathbb{F}_p$-roots of $S_3(x_Q, x_t, u) = 0$ with $x_t \in x(E^d(\mathbb{F}_p))$; `102,400 / 102,400` (`100.0%`) satisfy the exact algebraic QNR discriminant identity $\Delta_u(S_3) \equiv 16 f(x_Q) f(x_t) \pmod p$ (`[pcc:unverified]`).
   - **Mixed $E(\mathbb{F}_{p^2})$ Relations & MI (`2B(ii)`):** `6,400 / 6,400` (`100.0%`) genuine mixed relations split via $\pi$-symmetrization into independent $E(\mathbb{F}_p)$ and $E^d(\mathbb{F}_p)$ relations; exact subgroup mutual information across `32,768` product-grid mixed points is **`0.000000` bits**; `32,000` harvested twist-only relations induce **`0 / 32,000`** $E(\mathbb{F}_p)$ relations (vs `0.693` random $1/N$ chance expectation; mean Miller--Madow empirical MI = `0.003513` bits `[pcc:unverified]`).
   - **`msolve 0.11.0` F4 / `S_3` & Matched $W = 16$ Pollard $\rho$ (`2B(iii)`):** Across `16` smooth-twist vs `16` bit-length-matched twist-secure prime-order controls (`14..22b`), all `64` `msolve 0.11.0` F4 solves (`curve_s3_triangle` and `twist_injected_s3_triangle`) exhibit exact **`1.000000x` parity** (`d_F4 = 7.0` vs `7.0`, `peak_cells = 1320` (`33 x 40`) vs `1320`); and all `128 / 128` (`100.0%`) verified $W = 16$ Pollard $\rho$ solves exhibit statistical parity (`S_rho = 2.360` smooth-twist vs `2.121` twist-secure, ratio `1.1127x`, Welch `Z = +1.048`, `|Z| < 2.0` `[pcc:unverified]`).
4. **Machine-Checked Obstruction (`Panel 3`):** Zero-dependency core Lean 4 (`v4.34.1`, `0 sorry`) certifies `76` theorems proving Frobenius $\pm 1$ eigenspace splitting, mixed-sum exclusion, the polynomial identity $\Delta_u(S_3) = 16 f(x_1) f(x_2)$ and QNR root impossibility over $\mathbb{F}_p$, `List` linear-relation decoupling, $\gcd(N, \#E^d) = 1$, and $\operatorname{Hom}(E^d, E) = \{0\}$ (`[pcc:unverified]`).

## 2. Prediction Scorecard

| ID | Pre-Registered Prediction (`PREDICTIONS.md`) | Observed Result (`[pcc:unverified]`) | Status |
|---|---|---|---|
| **P1** | `32` smooth-twist curves (`14..22b`), `lpf <= 101`, `gcd(N,M)=1`, `32/32` PH `< 1 ms`, `100%` $S_3, L_2, \psi_\ell$ & Frobenius split | `32/32` curves, `max lpf = 101`, `32/32` `gcd=1`, `32/32` PH `max 0.047 ms`, `22,400/22,400` $S_3$ & $L_2$, `89,600/89,600` $\psi_\ell$, `11,200/11,200` Frobenius split `[pcc:unverified]` | **PASS** |
| **P2** | Active twist-fault oracle (`2A`): `32/32` (`100.0%`) exact `k mod M` & full `k` in `< 1 ms` | `32/32` `mod M`, `32/32` full `k` verified, `mean 0.032 ms`, `max 0.053 ms`, `99.981%` bit fraction `[pcc:unverified]` | **PASS** |
| **P3** | Cold mixed $S_3(x_Q, x_t, u) = 0$: `0 / 102,400` $\mathbb{F}_p$-roots, `100%` QNR discriminant | `0 / 102,400` $\mathbb{F}_p$-roots, `102,400 / 102,400` (`100.0%`) QNR discriminant verified `[pcc:unverified]` | **PASS** |
| **P4** | `6,400/6,400` mixed rels split, `0.000000` bits exact MI (`32,768` grid pts), `0` algebraic $E$ rels from `32,000` twist rels | `6,400 / 6,400` split ok, `max_exact_grid_mi = 0.000000` bits, `0 / 32,000` induced hits (chance exp `0.693`), mean MM-MI `0.003513` bits `[pcc:unverified]` | **PASS** |
| **P5** | `16` smooth vs `16` twist-secure: `msolve` `1.00x` parity (`[0.98, 1.02]`), `128/128` rho solves, ratio `[0.85, 1.15]`, `|Z| < 2.0` | `msolve`: exact `1.000000x` on `d_F4` (`7.0/7.0`) & `peak_cells` (`1320/1320`); rho: `128/128` verified, ratio `1.1127x`, `Z = +1.048` `[pcc:unverified]` | **PASS** |
| **P6** | Core Lean 4 (`v4.34.1`): `>= 35` theorems, `0 sorry`, standard axioms only, `< 5 s` build | `76` theorems, `0 sorry`, standard axioms only, clean `lake build` in `1.67 s` `[pcc:unverified]` | **PASS** |

## 3. Per-Bit-Length Breakdown (`14..22b`)

All values below are direct summaries of `benchmarks/20261225-prime-smooth-twist-coupling/results.json` (`[pcc:unverified]`):

| Bits | Smooth Curves | Max $\operatorname{lpf}(\#E^d)$ | Mean PH (ms) | Mean 2A Oracle (ms) | `msolve` Smooth `d_F4 / cells` | `msolve` Secure `d_F4 / cells` | Mean $S_\rho$ Smooth | Mean $S_\rho$ Secure |
|---:|---:|---:|---:|---:|:---:|:---:|---:|---:|
| `14b` | `4` | `79` | `0.0151` | `0.0189` | `7 / 1320` | `7 / 1320` | `1.861` | `2.498` |
| `15b` | `4` | `53` | `0.0189` | `0.0238` | `7 / 1320` | `7 / 1320` | `3.074` | `2.007` |
| `16b` | `4` | `89` | `0.0214` | `0.0258` | `7 / 1320` | `7 / 1320` | `2.397` | `2.372` |
| `17b` | `4` | `101` | `0.0278` | `0.0336` | `7 / 1320` | `7 / 1320` | `2.663` | `2.191` |
| `18b` | `4` | `79` | `0.0278` | `0.0331` | `7 / 1320` | `7 / 1320` | `2.034` | `1.430` |
| `19b` | `4` | `83` | `0.0284` | `0.0345` | `7 / 1320` | `7 / 1320` | `3.043` | `2.304` |
| `20b` | `4` | `97` | `0.0336` | `0.0408` | `7 / 1320` | `7 / 1320` | `2.028` | `2.297` |
| `21b` | `2` | `101` | `0.0368` | `0.0459` | `7 / 1320` | `7 / 1320` | `1.656` | `1.421` |
| `22b` | `2` | `97` | `0.0444` | `0.0511` | `7 / 1320` | `7 / 1320` | `1.908` | `2.321` |
| **Total / Mean** | **`32`** | **`101`** | **`0.0268`** | **`0.0324`** | **`7.0 / 1320`** | **`7.0 / 1320`** | **`2.360`** | **`2.121`** |

## 4. Algebraic Mechanism: Why Shared $x$-Polynomials Cannot Bridge $E^d(\mathbb{F}_p)$ to $E(\mathbb{F}_p)$

1. **Exact Polynomial Discriminant Obstruction (`s3_discriminant_identity`, `s3_mixed_no_fp_root`):**
   Writing $S_3(x_1, x_2, u) = c_2 u^2 + c_1 u + c_0$ as a quadratic in $u$, the exact $\mathbb{Z}$-polynomial identity
   $$c_1^2 - 4 c_2 c_0 = 16 (x_1^3 + A x_1 + B)(x_2^3 + A x_2 + B) = 16 f(x_1) f(x_2)$$
   forces $\left(\frac{\Delta_u}{p}\right) = (+1)(-1) = -1$ whenever $x_1 \in x(E(\mathbb{F}_p))$ and $x_2 \in x(E^d(\mathbb{F}_p))$. Therefore $S_3(x_Q, x_t, u) \in \mathbb{F}_p[u]$ is **irreducible over $\mathbb{F}_p$** for every single mixed pair: its roots $x(Q \pm R_t)$ lie strictly in $\mathbb{F}_{p^2} \setminus \mathbb{F}_p$, with $\sqrt{d}$-component $-2 y_Q y'_t / (x_t - x_Q)^2 \not\equiv 0 \pmod p$ (`102,400 / 102,400` verified empirically and formally proved in Lean 4 `[pcc:unverified]`).
2. **Exact Frobenius $\pm 1$ Eigenspace Orthogonality (`doubling_eigenspace_split`, `mixed_relation_iff_independent`):**
   Because $N = \#E(\mathbb{F}_p)$ is an odd prime, $M = \#E^d(\mathbb{F}_p) = 2p + 2 - N$ is also odd, so $E(\mathbb{F}_{p^2})$ has odd order $N M$ (2-torsion-free) and decomposes as the exact internal direct sum $E(\mathbb{F}_{p^2}) = E^+ \oplus E^-$ of Frobenius $+1$ and $-1$ eigenspaces. Any linear relation $\sum c_i (P_i + R_i) = \mathcal{O}$ decouples identically into $\sum c_i P_i = \mathcal{O}$ and $\sum c_i R_i = \mathcal{O}$ independently, yielding zero cross-subgroup mutual information (`0.000000` bits `[pcc:unverified]`).
3. **Zero Homomorphism Barrier (`prime_order_twist_coprime`, `hom_trivial_of_coprime_exponents`):**
   For prime $N > 2$ and $0 < M < 2N$, $M \ne N$, $\gcd(N, M) = 1$ forces $\operatorname{Hom}(E^d(\mathbb{F}_p), E(\mathbb{F}_p)) = \{0\}$ and $\operatorname{Hom}(E(\mathbb{F}_p), E^d(\mathbb{F}_p)) = \{0\}$: no group homomorphism can transfer a solved discrete log from $E^d(\mathbb{F}_p)$ to $E(\mathbb{F}_p)$.
4. **Why Active Twist-Fault Oracles Succeed While Cold Attacks Fail:**
   An active fault oracle (Panel `2A`) breaks the boundary *externally* by coercing the victim's secret scalar $k$ to act on a twist point $R_d \in E^d(\mathbb{F}_p)$ via an unguarded $x$-only ladder—creating an explicit cross-subgroup coupling through the *same integer* $k$ (`32/32` recovered in `< 0.06 ms` `[pcc:unverified]`). In cold coordinate-only ECDLP, the attacker holds only $G, Q \in E(\mathbb{F}_p)$ and has zero access to $[k]R_d$; all coordinate-level polynomial systems (`msolve 0.11.0` F4 on $S_3$ triangles) and group walks ($W = 16$ Pollard $\rho$) remain strictly invariant (`1.00x`) regardless of whether $\#E^d(\mathbb{F}_p)$ is $101$-smooth or prime (`[pcc:unverified]`).

## 5. Lean 4 Formalization Inventory (`lean/SmoothTwistCoupling.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`), **`76` theorems**, **`0 sorry`**, standard axioms only (`propext`, `Classical.choice`, `Quot.sound`; core eigenspace & exclusion theorems use `0` axioms), clean `lake build` in **`1.67 s`** (`[pcc:unverified]`):

- **Section 1 (`AbGroup`, `20` theorems):** Abelian group cancellation, `nsmul`/`zsmul` linearity, and `odd_exponent_two_torsion_free` proving odd-order groups have no nonzero 2-torsion.
- **Section 2 (`AbInvGroup`, `19` theorems):** Frobenius involution $\pi$, subgroup closures of $E^+$ and $E^-$, `doubling_eigenspace_split` ($[2]x = (x+\pi x) + (x-\pi x)$), `mixed_sum_plus_proj` ($\pi(S)+S = [2]P$), `mixed_sum_minus_proj` ($S-\pi(S) = [2]R$), `eigenspace_inter_trivial` ($E^+ \cap E^- = \{0\}$), `direct_sum_unique`, and mixed-sum exclusions `mixed_sum_not_in_plus`, `mixed_sum_not_in_minus`, `mixed_sum_not_in_union`.
- **Section 3 (`List` relations, `6` theorems):** `pi_linComb`, `linComb_zipAdd`, `linComb_mem_plus`, `linComb_mem_minus`, `mixed_relation_iff_independent`, and `twist_relation_imposes_zero_curve_constraint`.
- **Section 4 (`QuadExt`, `7` theorems):** Conjugation automorphism of $\mathbb{F}_p[\sqrt{d}]$, `fixed_by_conj_iff_im_zero`, `mixed_slope_sq_im`, and `mixed_slope_sq_im_not_dvd`.
- **Section 5 (Shared $S_3$, `5` theorems):** `s3_discriminant_identity` ($\Delta_u(S_3) = 16 f(x_1) f(x_2)$), `s3_complete_square`, `s3_root_implies_disc_is_square_mod`, `mul_qr_qnr_is_qnr`, and `s3_mixed_no_fp_root`.
- **Section 6 (Shared $L_2$, `1` theorem):** `lattes_l2_twist_invariance`.
- **Section 7 (Coprimality & `Hom = {0}`, `18` theorems):** `prime_coprime_of_not_dvd`, `prime_order_twist_coprime`, `twist_order_odd`, `fp2_order_odd`, `gcd_bezout_nat`, `hom_trivial_of_coprime_exponents` ($\operatorname{Hom}(E^d, E) = \{0\}$), `hom_reverse_trivial_of_coprime_exponents`, and `coprime_order_direct_sum_trivial`.

## 6. Reproducibility & Verification Provenance

- **Seed Manifest:** `research/prime_field_smooth_twist_coupling_20261225/SEEDS.json` (unchanged since Commit 1 `7a65bcd17d`).
- **Rust Crate:** `research/prime_field_smooth_twist_coupling_20261225/native/` (`#![forbid(unsafe_code)]`, zero deps, `cargo clippy --all-targets -- -D warnings` `0` warnings, `cargo test --release` `5/5` passed in `0.01 s` `[pcc:unverified]`).
- **Otto Certificate Ledger:** `research/prime_field_smooth_twist_coupling_20261225/otto_lab/ledger.jsonl` verified via `otto audit --reverify` (exit `0`) and `otto lint-prose` (`[pcc:unverified]`).
- **Limitations:** Tested on synthetic prime-order curves of bit-length `14..22b` (`32` smooth-twist curves, `16` twist-secure controls, `64` `msolve` 3-variable $S_3$ triangle systems, `128` Pollard $\rho$ solves); the algebraic obstructions (`s3_mixed_no_fp_root`, `mixed_relation_iff_independent`, `hom_trivial_of_coprime_exponents`) proved in Lean 4 hold unconditionally for every odd prime-order elliptic curve $E(\mathbb{F}_p)$ of arbitrary cryptographic bit-length (`[pcc:unverified]`).
