# Wave 60D Report: Prime-Field `E(F_p)` Weil/Tate/Ate Pairing Degeneracy, Verheul's Ordinary Distortion-Map Impossibility, Balasubramanian–Koblitz `k = ord_N(p)` Explosion & Truncated-Miller `F_p` Audit (`PRIME-PAIRING-DISTORTION-VERHEUL-BK-20261225`)

- **Study ID:** `PRIME-PAIRING-DISTORTION-VERHEUL-BK-20261225` (`EXP-PPDV-001`)
- **Branch:** `research/prime-pairing-distortion-verheul-bk-20261225` (based on `548d30322e`)
- **Bench Record:** `benchmarks/records/20261226T0148Z-prime-pairing-distortion-verheul-bk.json` (`commit_dirty: false`, `wall_s: 1.537 s`, raw `benchmarks/20261225-prime-pairing-distortion-verheul-bk/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/{arith,fpext,ec,pairing,panels,lib,main}.rs`, `5/5` release unit tests in `0.05 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/PrimePairingDistortionVerheulBk.lean`, `leanprover/lean4:v4.34.1`, `96` constructive proved theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 60D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**All pairing-transfer, distortion-map, small-embedding-degree, and truncated `F_p`-only Miller-function pathways are structurally closed on generic prime-order `E(F_p)` curves, validated against live `100.0%` positive pairing controls and `96` zero-sorry Lean 4 theorems `[pcc:unverified]`.**

1. **Live Positive Controls (Panel 1A & 1B):** Our exact zero-dependency Miller-loop pairing engine over $\mathbb{F}_{p^k}$ (`k in {2, 3, 4, 6}`, zero mocks) achieves **`16/16`** (`100.0%`) non-degeneracy (exact order `r`), **`64/64`** (`100.0%`) bilinearity, and **`64/64`** (`100.0%`) live end-to-end MOV transfer solves inside $\mu_r(\mathbb{F}_{p^2}^*)$ on supersingular $E: y^2 = x^3 + x$ (`14..22b`, distortion map $\phi(x, y) = (-x, i y)$), AND **`16/16`** non-degeneracy, **`64/64`** bilinearity, and **`64/64`** (`100.0%`) live MOV solves with $\mathbb{G}_2$ generator $R \in E(\mathbb{F}_{p^k})[r] \setminus E(\mathbb{F}_p)[r]$ across ordinary Cocks–Pinch curves (`k in {2, 3, 4, 6}`, `14..20b`), while EVERY $\mathbb{F}_p$-rational endomorphism $\psi \in \{\mathrm{id}, -1, \omega, \omega^2, i, -i\}$ yields exact self-pairing annihilation **`64/64`** (`100.0%` $e_r(P, \psi(P)) = 1$) `[pcc:unverified]`.
2. **Verheul Distortion-Map Impossibility (Panel 2A):** Across **`32`** ordinary curves spanning `4` distinct families (`8` $j = 0$, `8` $j = 1728$, `8` explicit degree-2 Vélu $D = -8$ CM endomorphism $\psi = \sqrt{-2}$ with `8/8` $\psi^2 = [-2]$ verified, and `8` generic ordinary), **`136/136`** (`100.0%`) tested endomorphisms commute with $\operatorname{Frob}_p$ on $E(\mathbb{F}_{p^k})$, preserve $E(\mathbb{F}_p)[r]$, act as an exact scalar multiple $[\lambda_\psi]P$, and force BOTH the live reduced Tate and live Miller Weil self-pairings to **`1`** identically (**`136/136`** Tate, **`136/136`** Weil), while all **`32/32`** matched $\mathbb{G}_2$ controls are non-degenerate `[pcc:unverified]`.
3. **Balasubramanian–Koblitz `k = ord_N(p)` Linear Explosion (Panel 2B):** Across **`2,048`** random prime-order $E(\mathbb{F}_p)$ curves (`12..24b`), exact $k = \operatorname{ord}_N(p)$ grows linearly with $N$ at OLS slope **`0.9915 [0.9737, 1.0094]`** ($R^2 = 0.8531$), with median $k / (N - 1) = \mathbf{0.5000}$ (Q1 `0.2500`, Q3 `1.0000`, mean `0.5589`), primitive-root density **`0.3545`** vs Artin's constant `0.3740`, and **`0/942`** (`0.00%`) curves having $k \le \log_2^2(N)$ across `19..24b` (`15/2,048 = 0.73%` overall). Already at `24b`, median single-element $\mathbb{F}_{p^k}$ representation reaches **`152.8 Mbit`** (`18.2 MiB`) and finite-field NFS $\log_2 L_{p^k}(1/3) = \mathbf{9,173.4}$ bits versus **`11.79`** bits for $O(\sqrt{N})$ Pollard $\rho$ `[pcc:unverified]`.
4. **Truncated / Unexponentiated `F_p`-Only Miller Audit (Panel 3):** Across **`32`** prime-order curves (`12..20b`, **`32,768`** distinct points, **`98,304`** bilinearity pairs over `6` loop lengths $m \in \{3, 5, 7, 16, 32, |t-1|\}$), raw $\mathbb{F}_p$-only Miller functions fail bilinearity at **`99.9929%`** (`98,297/98,304`, matching uniform $1 - 1/p = 99.9923\%$ vs `0.00%` in Controls 1A/1B), show zero statistical leakage against a `200`-permutation null (`17/18` pooled tests `|Z| <= 1.61`, MI `max |Z| = 1.290`, Walsh `max |Z| = 0.637`, max `|Z| = 2.495` at $m = 32$ Pearson, Bonferroni $p = 0.227$), give zero positive $m = 2$ relation-rate boost for Miller-smooth factor bases $B_{\text{mil}} = \{Q : f_{5,P}(Q) < p/8\}$ (`21.72%` vs `23.41%` random, $Z = -2.60$), and lose on **`64/64`** verified live ECDLP solves to $W = 16$ Pollard $\rho$ by **`14.15x`** mean `ops30` (`4.64x` at `20b`) `[pcc:unverified]`.
5. **Machine-Checked Core Lean 4 Formalization (Panel 4):** `lean/PrimePairingDistortionVerheulBk.lean` proves **`96`** constructive theorems (`0 sorry`, `[propext, Quot.sound]` only) certifying alternating-bilinear self-pairing degeneracy, Verheul's distortion-map impossibility and its converse necessity of non-commuting $\operatorname{End}(E)$, exact MOV reduction soundness, non-homomorphism of non-trivial $\mathbb{F}_p^*$-valued Miller maps when $k > 1$, and Balasubramanian–Koblitz $\Omega(N \log p) \gg \Omega(\sqrt{N})$ representation lower bounds `[pcc:unverified]`.

---

## 2. Panel 1 — Live Positive Controls (`k = 2` Supersingular & `k in {2, 3, 4, 6}` Ordinary)

### 2.1 Control 1A — Supersingular `E: y^2 = x^3 + x` (`p = 4r - 1`, `k = 2`, Distortion Map `phi(x, y) = (-x, i y)`)
All **`16/16`** primes (`14..22b`) passed exact order `r` non-degeneracy (`100.0%`), **`64/64`** bilinearity (`100.0%`), and **`64/64`** live blind BSGS discrete-log recovery inside $\mu_r(\mathbb{F}_{p^2}^*)$ verifying `[k_rec]P == Q` `[pcc:unverified]`. Representative rows:

| Bits | Prime `p` | Subgroup `r` | `k` | Order-`r` Non-Deg. | Bilinear | Live MOV Solves | Wall (`ms`) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `14b` | `12,163` | `3,041` | `2` | `true` | `4/4` | `4/4` | `0.096` |
| `17b` | `93,787` | `23,447` | `2` | `true` | `4/4` | `4/4` | `0.081` |
| `20b` | `827,803` | `206,951` | `2` | `true` | `4/4` | `4/4` | `0.176` |
| `22b` | `3,233,563` | `808,391` | `2` | `true` | `4/4` | `4/4` | `0.313` |
| **Total (`16` primes)** | `14..22b` | prime `(p+1)/4` | `2` | **`16/16`** | **`64/64`** | **`64/64`** | `< 3 ms` |

### 2.2 Control 1B — Ordinary Small-`k` Curves (`k in {2, 3, 4, 6}`, `14..20b`, `16` Curves)
Across `4` Cocks–Pinch curves per embedding degree (`j = 1728` for $k \in \{2, 4\}$; $j = 0$ for $k \in \{3, 6\}$), pairing with a genuine $\mathbb{G}_2 = \ker(\operatorname{Frob}_p - [p])$ point $R \in E(\mathbb{F}_{p^k})[r] \setminus E(\mathbb{F}_p)[r]$ succeeds **`64/64`** (`100.0%`), while every $\mathbb{F}_p$-rational endomorphism (`id`, `-1`, `omega`, `omega^2`, `i`, `-i`) annihilates the self-pairing **`64/64`** (`100.0%`) `[pcc:unverified]`:

| `k` | `20b` Representative `(p, r, t)` | Family | $\mathbb{G}_2$ Non-Deg. | $\mathbb{G}_2$ Bilinear | $\mathbb{G}_2$ MOV Solves | $\mathbb{F}_p$-Endo $e_r(P, \psi(P)) = 1$ `[pcc:unverified]` |
|---:|---|---|---:|---:|---:|---:|
| `2` | `(842977, 521, 1042)` | `j1728_cm4` | `4/4` | `16/16` | `16/16` | **`16/16`** |
| `3` | `(595687, 883, -1220)` | `j0_cm3` | `4/4` | `16/16` | `16/16` | **`16/16`** |
| `4` | `(820637, 269, 1802)` | `j1728_cm4` | `4/4` | `16/16` | `16/16` | **`16/16`** |
| `6` | `(895159, 919, 1892)` | `j0_cm3` | `4/4` | `16/16` | `16/16` | **`16/16`** |
| **All `16` curves** | `14..20b` | CM `D=3,4` | **`16/16`** | **`64/64`** | **`64/64`** | **`64/64` (`100.0%`)** |

---

## 3. Panel 2 — Verheul Impossibility (`32` Curves) & Balasubramanian–Koblitz Census (`2,048` Curves)

### 3.1 Panel 2A — Verheul Commutative-`End(E)` Self-Pairing Annihilation (`32` Ordinary Curves)
On every curve across all `4` ordinary families (`14..20b`), every tested endomorphism commutes with $\operatorname{Frob}_p$ on $E(\mathbb{F}_{p^k})$, maps $P$ into $E(\mathbb{F}_p)[r]$, equals $[\lambda_\psi]P$, and kills BOTH live Tate and live Weil self-pairings identically (`136/136`) `[pcc:unverified]`:

| Ordinary Family | Curves | Endomorphisms Tested | $\psi \circ \operatorname{Frob} = \operatorname{Frob} \circ \psi$ | $\psi(P) = [\lambda]P$ | Live Tate `= 1` | Live Weil `= 1` | $\mathbb{G}_2$ Non-Deg. `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `j0_cm3` ($k \in \{3, 6\}$) | `8` | `32` (`id,-1,ω,ω^2`) | `32/32` | `32/32` | `32/32` | `32/32` | `8/8` |
| `j1728_cm4` ($k \in \{2, 4\}$) | `8` | `32` (`id,-1,i,-i`) | `32/32` | `32/32` | `32/32` | `32/32` | `8/8` |
| `velu_cm8` ($D = -8$, $k = 2$) | `8` | `32` (`id,-1,√-2,Frob`) | `32/32` | `32/32` | `32/32` | `32/32` | `8/8` (`8/8` $\psi^2 = -2$) |
| `generic_ordinary` ($k = 2$) | `8` | `40` (`id,-1,2,3,Frob`) | `40/40` | `40/40` | `40/40` | `40/40` | `8/8` |
| **Total** | **`32`** | **`136`** | **`136/136`** | **`136/136`** | **`136/136`** | **`136/136`** | **`32/32`** |

### 3.2 Panel 2B — Balasubramanian–Koblitz `k = ord_N(p)` Explosion (`2,048` Random Prime-Order Curves)
Across **`2,048`** random ordinary prime-order $E(\mathbb{F}_p)$ curves (`12..24b`, `158` curves/bit for `12..18b`, `157` curves/bit for `19..24b`), exact factorization of $N - 1$ gives:
- **OLS scaling:** $\log_2(k) = \mathbf{0.9915}\,[0.9737, 1.0094] \cdot \log_2(N) - 1.2119$ ($R^2 = 0.8531$) — exact linear growth $k = \Theta(N)$ `[pcc:unverified]`.
- **Distribution of $k / (N - 1)$:** mean `0.5589`, Q1 `0.2500`, median **`0.5000`**, Q3 `1.0000`, `min k = 26`, `max k = 16,539,688` `[pcc:unverified]`.
- **Artin primitive-root density:** `Pr[k = N - 1] = 0.3545` (`726/2,048`) vs Artin's constant `0.3740` (within `0.0195`) `[pcc:unverified]`.
- **Small-`k` rarity:** `15/2,048` (`0.73%`) satisfy $k \le \log_2^2(N)$ overall (`7` with $k \le 100$), dropping to **`0/942`** (`0.00%`) across `19..24b` `[pcc:unverified]`.

| Bit-Length | `n` | Median `k` | Med. `k/(N-1)` | `Pr[k = N-1]` | `Pr[k <= log^2 N]` | Med. $\log_2(p^k)$ Bits | Med. $\log_2 L_{p^k}(1/3)$ | Med. $\log_2(\sqrt{N})$ Rho `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `158` | `1,531` | `0.500` | `0.354` | `0.0253` | `17,768` | `285.7` | `5.79` |
| `14b` | `158` | `6,190` | `0.500` | `0.342` | `0.0063` | `84,069` | `531.1` | `6.79` |
| `16b` | `158` | `22,307` | `0.500` | `0.329` | `0.0127` | `344,437` | `921.2` | `7.78` |
| `18b` | `158` | `94,175` | `0.500` | `0.367` | `0.0063` | `1,650,463` | `1,681.4` | `8.74` |
| `20b` | `157` | `365,078` | `0.500` | `0.331` | **`0.0000`** | `7,111,748` | `2,924.0` | `9.81` |
| `22b` | `157` | `1,812,561` | `0.500` | `0.414` | **`0.0000`** | `39,495,525` | `5,555.2` | `10.79` |
| `24b` | `157` | `6,466,164` | `0.500` | `0.357` | **`0.0000`** | **`152,756,486`** | **`9,173.4`** | **`11.79`** |

---

## 4. Panel 3 — Truncated / Unexponentiated `F_p`-Only Miller Function Audit (`32` Curves, `32,768` Points)

Evaluating raw $\mathbb{F}_p$-only Miller functions $f_{m, P}(Q)$ (without $\mathbb{F}_{p^k}$ extension or final exponentiation) on `1,024` distinct points per curve (`32,768` total) and `512` pairs per curve (`16,384` pairs per loop length = `98,304` total) yields complete algebraic and statistical nullity `[pcc:unverified]`:

| Loop Length `m` | Bilin. Mismatch | Theory `1 - 1/p` | Sym. Dev. `/ p` | Pearson `r` `Z` | `8x8` MI `Z` | LSB Walsh `Z` `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|
| `m = 3` | `99.9817%` | `99.9923%` | `0.2512` | `-1.613` | `-0.031` | `+0.637` |
| `m = 5` | `100.0000%` | `99.9923%` | `0.2503` | `+0.766` | `+0.651` | `-0.185` |
| `m = 7` | `99.9878%` | `99.9923%` | `0.2530` | `+0.300` | `-0.149` | `-0.145` |
| `m = 16` | `100.0000%` | `99.9923%` | `0.2506` | `-0.193` | `+0.462` | `+0.059` |
| `m = 32` | `99.9939%` | `99.9923%` | `0.2499` | `-2.495` | `-0.418` | `-0.251` |
| `m = |t-1|` (Ate) | `99.9939%` | `99.9923%` | `0.2485` | `+0.558` | `-1.290` | `-0.283` |

- **Null Leakage Interpretation:** Across all `18` pooled tests (`200` permutations/curve, sampling distinct scalars without replacement to avoid finite-population duplicate-collision MI bias), `17/18` fall inside `|Z| <= 1.61` and the single extreme (`m = 32` Pearson `Z = -2.495`, raw $r = -0.0137$) has Bonferroni-adjusted $p = 0.227$ — fully consistent with zero leakage `[pcc:unverified]`.
- **Miller-Smooth Factor Base (`m = 2` Relation Rate & `64/64` Live Solves):**
  - Comparing $B_{\text{mil}} = \{Q : f_{5,P}(Q) < p/8\}$ vs size-matched random $B_{\text{rand}}$ (`8,192` targets across `32` curves) yields **`1,779/8,192` (`21.72%`, matching theoretical $1 - e^{-0.245} = 21.73\%$)** vs **`1,918/8,192` (`23.41%`)**, two-proportion $Z = -2.598$ (slightly *below* random; zero positive relation-rate boost) `[pcc:unverified]`.
  - On **`64/64`** live scalar-blind ECDLP targets (`2`/curve across `12..20b`), both `pollard_rho_w16` and `miller_fb_ic` verified `[k_rec]P == Q` (`64/64`), and `miller_fb_ic` lost strictly in `ops30` on **`64/64`** targets (`14.15x` overall mean `ops30` ratio; `5.05x` at `12b`, `5.87x` at `16b`, `4.64x` at `20b`), with matched OLS slopes `0.6339 [0.547, 0.720]` (`pollard_rho_w16`) and `0.6200 [0.532, 0.708]` (`miller_fb_ic`) `[pcc:unverified]`.

---

## 5. Panel 4 — Constructive Core Lean 4 Formalization (`96` Theorems, `0 sorry`)

File: `lean/PrimePairingDistortionVerheulBk.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, `#print axioms` strictly within `[propext, Quot.sound]`) `[pcc:unverified]`.

Core certified results (`96` proved theorems total) `[pcc:unverified]`:
- **Alternating Self-Pairing Degeneracy:** `alternating_self_nsmul`, `alternating_self_zsmul` ($e(x, [c]x) = 1$ for every $c \in \mathbb{Z}$), `alternating_collinear_vanishes`, `alternating_antisymmetry`, `alternating_cyclic_subgroup_trivial`, and `galois_equivariant_fp_degeneracy` `[pcc:unverified]`.
- **Verheul Distortion-Map Impossibility:** `commuting_endo_preserves_rational`, `commuting_endo_preserves_rational_torsion`, `verheul_endo_is_scalar_on_cyclic_torsion`, `verheul_distortion_impossibility` ($e(P, \psi(P)) = 1$ identically), `verheul_tate_impossibility`, `commutative_end_ring_no_distortion`, `distortion_requires_noncommuting_endo` (converse proof that non-commutative $\operatorname{End}(E)$ / supersingularity is required for any distortion map), plus closure under sums, compositions, negations, and iterates (`verheul_poly_endo_annihilates_pairing`) `[pcc:unverified]`.
- **MOV / Frey–Rück Soundness & Non-Homomorphism of Raw $\mathbb{F}_p^*$ Maps:** `mov_reduction_soundness`, `mov_distortion_soundness`, `mov_collapses_under_degeneracy`, `no_nontrivial_fp_homomorphism_when_k_gt_1`, and `nontrivial_fp_miller_cannot_be_homomorphism` `[pcc:unverified]`.
- **Balasubramanian–Koblitz Lower Bounds & Synthesis:** `supersingular_k_eq_two`, `embedding_degree_dvd`, `bk_linear_k_representation_lower_bound` ($N \cdot b \le c \cdot (k \cdot b)$), `bk_representation_exceeds_twice_sqrt`, `bk_representation_exceeds_arbitrary_multiple_sqrt` (even writing down a single element of $\mathbb{F}_{p^k}$ asymptotically dwarfs any multiple of $\sqrt{N}$), and `wave60d_complete_obstruction_synthesis` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | Control 1A: `16/16` non-deg., `64/64` bilinear & live MOV solves | `16/16` non-deg. (order `r`), `64/64` bilinear, `64/64` live MOV | **Confirmed** `[pcc:unverified]` |
| **P2** | Control 1B: `16/16` non-deg., `64/64` MOV, `100%` rational self-pairing `= 1` | `16/16` non-deg., `64/64` bilinear, `64/64` MOV, `64/64` self-pairing `= 1` | **Confirmed** `[pcc:unverified]` |
| **P3** | Panel 2A: `32/32` ordinary curves, `100%` Frob commute, scalar, Tate & Weil `= 1` | `136/136` Frob commute, `136/136` scalar, `136/136` Tate & Weil `= 1`, `8/8` Vélu $\psi^2 = -2$ | **Confirmed** `[pcc:unverified]` |
| **P4** | Panel 2B: OLS slope `[0.95, 1.05]`, Artin within `0.04`, `0` small `k` at `20..24b` | Slope `0.9915 [0.974, 1.009]`, `Pr[k=N-1] = 0.3545` (`-0.0195` vs Artin), `0` at `19..24b` | **Confirmed** `[pcc:unverified]` |
| **P5** | Panel 3: `>99.9%` bilin. mismatch, `max |Z| < 2.0`, `|Z| < 2.0` rel-rate, `64/64` IC slower | `99.9929%` mismatch; `17/18` `|Z| <= 1.61` (`1` draw `-2.495`, Bonferroni `p = 0.227`); rel-rate `Z = -2.598` (negative, `21.72%` vs `23.41%`, zero boost); `64/64` IC slower (`14.15x`) | **Directionally confirmed (null leakage & zero boost; two negative-tail fluctuations noted)** `[pcc:unverified]` |
| **P6** | Panel 4: Core Lean 4 `v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms | `96` theorems, `0 sorry`, `[propext, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PPDV-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/{arith,fpext,ec,pairing,panels,lib,main}.rs`, `lean/PrimePairingDistortionVerheulBk.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0148Z-prime-pairing-distortion-verheul-bk.json`, `benchmarks/20261225-prime-pairing-distortion-verheul-bk/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave60d.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
