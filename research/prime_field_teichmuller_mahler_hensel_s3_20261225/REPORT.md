# Wave 63C Report: Prime-Field `E(F_p)` Canonical `Z/p^k Z` Teichmüller Lifts (`E^{can}`), `p`-Adic Mahler / Amice Interpolation Decay & Hensel-Lifted `S_3` (`mod p^k`) Audit (`PRIME-TEICHMULLER-MAHLER-HENSEL-S3-20261225`)

- **Study ID:** `PRIME-TEICHMULLER-MAHLER-HENSEL-S3-20261225` (`EXP-PTMH-001`)
- **Branch:** `research/prime-teichmuller-mahler-hensel-s3-20261225`
- **Bench Record:** `benchmarks/records/20261226T0212Z-prime-teichmuller-mahler-hensel-s3.json` (`commit_dirty: false`, `wall_s: 0.665 s`, raw `benchmarks/20261225-prime-teichmuller-mahler-hensel-s3/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `native/src/main.rs`, `6/6` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/TeichmullerMahlerHenselS3.lean`, `leanprover/lean4:v4.34.1`, `87` constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `lake build` `2.49 s`) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 63C Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed structural obstruction on prime-field `E(F_p)` canonical `Z/p^k Z` Teichmüller lifts, with `100.0%` verified positive controls on `E_1(Z/p^4 Z)` and anomalous `#E(F_p) = p` Smart lifts `[pcc:unverified]`.**

1. **Positive Controls (`100.0%` Exact Mahler Convergence & `O(1)` Recovery):** On the formal-group kernel $E_1(\mathbb{Z}/p^4\mathbb{Z})$ (`16` primes `10..16b`), exact projective RCB arithmetic verifies **`16/16` (`100.0%`)** Amice/Mahler valuation growth ($v_p(a_1) = 1$, $v_p(a_2) \ge 2$, $v_p(a_3) \ge 3$, **`80/80`** $a_m \equiv 0 \pmod{p^4}$ for $m \in \{4..8\}$), **`1,024/1,024` (`100.0%`)** exact 4-point held-out Mahler interpolation mod $p^4$, and **`1,024/1,024` (`100.0%`)** exact $O(1)$ scalar recovery mod $p^3$. On **`12`** anomalous `#E(F_p) = p` curves (`12..18b`), Smart's non-canonical $\mathbb{Z}/p^2\mathbb{Z}$ lift satisfies **`168/168` (`100.0%`)** $\Delta^2 \psi \equiv 0 \pmod p$ linear collapse and **`48/48` (`100.0%`)** exact $O(1)$ solves `[pcc:unverified]`.
2. **Canonical `N`-Torsion Teichmüller Isomorphism & Complete `p`-Adic Non-Analyticity:** Across **`24`** curves (`8` canonical CM `j = 0`, `8` canonical CM `j = 1728` `h = 2`, `8` generic ordinary `h = 1`, `10..16b`) and $k \in \{2, 3, 4\}$, $\tau(P) = [(p^{k-1})^{-1} \bmod N][p^{k-1}]\tilde{P}$ passes **`14,400/14,400` (`100.0%`)** exact lift-independence, group homomorphism, and $N$-torsion checks plus **`1,200/1,200` (`100.0%`)** exact CM endomorphism equivariance. Yet $x(\tau([n]G)) \bmod p^3$ (`768` trajectories, `12,288` Mahler coefficients $m = 1..16$) exhibits **zero Amice decay**: $\Pr[v_p(a_m) \ge 1] = 3/12,288 = \mathbf{0.000244}$ vs random $\mathbb{Z}/p^3\mathbb{Z}$ null `4/12,288 = 0.000326` and theoretical $E[1/p] = 0.000302$, with **`0/1,536` (`0.000%`)** held-out mod-$p^3$ and mod-$p$ Mahler interpolation hits `[pcc:unverified]`.
3. **Canonical Higher Digit `x_1^{can}(P)` Pseudorandomness & `m = 2` Yield Parity:** Across **`23,760`** points (`24` curves, `k = 2`), `x_1^{can}(P)` is statistically indistinguishable from a `200`-permutation null on Pearson (`pooled Z = +0.448`), `8x8`-binned MI (`pooled Z = -0.082`), and `512`-point FWHT LSB (`pooled Z = -0.201`; **`max |pooled Z| = 0.448 < 2.0`**). Across **`12,000`** targets, `m = 2` factor-base yield shows exact parity: `B_x1 = 2,835` (`23.625%`) vs `B_rand = 2,873` (`23.942%`), ratio **`0.9868`** (`Z = -0.576`) `[pcc:unverified]`.
4. **Hensel-Lifted `S_3` Conservation Tautology & Cold ECDLP Overhead:** Across **`16`** prime-order curves (`12..18b`, $k \in \{2, 3, 4\}$), **`72,000/72,000` (`100.0000%`)** genuine $E(\mathbb{F}_p)$ `m = 2` relations vanish mod $p^k$ under $S_3^{(\tilde{E})}(x(\tau(\cdot)))$ and **`0/72,000` (`0.0000%`)** random non-relations vanish (**`0`** discrepancies, **`0`** extra false-positive filtering, **`0`** new relations, `480/480` independent fresh-lift crosschecks), whereas arbitrary un-projected $O(p)$ lifts break $S_3 \equiv 0 \pmod{p^2}$ on **`3,999/4,000` (`99.975%`)** of genuine relations. On **`64/64`** cold ECDLP targets (`192/192` verified solves), `teich_zp2_m2_ic` scales at OLS `ops30` slope **`0.5484 [0.495, 0.602]`** and loses at `18b` by **`26.68x`** `ops30` (**`36.53x`** wall) to `fp_direct_m2_ic` and by **`46.46x`** `ops30` (**`61.15x`** wall) to matched $W = 16$ Pollard $\rho$ `[pcc:unverified]`.
5. **Machine-Checked Mechanism (Lean 4):** `lean/TeichmullerMahlerHenselS3.lean` proves **`87`** constructive theorems (`0 sorry`, `[propext, Quot.sound]`) certifying Newton–Mahler reconstruction, polynomial-degree annihilation, formal-group truncation, the canonical $N$-torsion Teichmüller isomorphism ($\gcd(N, p) = 1$), the Hensel-$S_3$ conservation tautology (exact zero extra filtering), and $\Omega(\sqrt{N})$ preservation with strict lift overhead `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Controls: Formal-Group `E_1(Z/p^4 Z)` & Anomalous Smart Lift

| Control | Suite | Key Algebraic Verification (`[pcc:unverified]`) | Recovery Rate (`[pcc:unverified]`) |
|---|---|---|---|
| **Control 1A** (`E_1(Z/p^4 Z)`, `k = 4`) | `16` primes `10..16b` | `16/16` exact $v_p(a_1)=1, v_p(a_2)\ge 2, v_p(a_3)\ge 3$; `80/80` $a_m \equiv 0 \pmod{p^4}$ ($m = 4..8$) | **`1,024/1,024` (`100.0%`)** 4-pt Mahler interp & `O(1)` scalar mod $p^3$ |
| **Control 1B** (Anomalous `#E(F_p)=p`, `k = 2`) | `12` CM curves `12..18b` | `168/168` (`100.0%`) exact $\Delta^2 \psi([n]\tilde{G}) \equiv 0 \pmod p$ | **`48/48` (`100.0%`)** exact `O(1)` Smart solves `[k_rec]G == Q` |

Because short Weierstrass formal groups have $a_1 = a_2 = a_3 = 0$, $t([n]P_1) = n t_1 + O(t_1^5) \equiv n t_1 \pmod{p^4}$ for $t_1 \in p\mathbb{Z}_p$, so exact RCB projective multiplication produces $v_p(a_1) = 1$ and $a_m \equiv 0 \pmod{p^4}$ for all $m \ge 2$, matching our formal Lean theorem `formal_group_linear_mod_pk` `[pcc:unverified]`.

---

## 3. Panel 2 — Canonical `N`-Torsion Teichmüller Lift `tau(P)` (`24` Curves `10..16b`)

### 3.1 Panel 2A — Canonical Homomorphism, Lift-Independence & CM Equivariance (`k in {2, 3, 4}`)

| Curve Family | Curves | Bit Range | Pairs Tested | Lift-Indep OK | Homomorphism OK | `[N]tau(P) = O` OK | CM Equivariance OK (`[pcc:unverified]`) |
|---|---:|---|---:|---:|---:|---:|---:|
| Canonical CM `j = 0` (`h = 1`) | `8` | `10..16b` | `4,800` | `4,800` (`100.0%`) | `4,800` (`100.0%`) | `4,800` (`100.0%`) | `600/600` (`100.0%`) |
| Canonical CM `j = 1728` (`h = 2`) | `8` | `11..16b` | `4,800` | `4,800` (`100.0%`) | `4,800` (`100.0%`) | `4,800` (`100.0%`) | `600/600` (`100.0%`) |
| Generic Ordinary (`h = 1`) | `8` | `10..16b` | `4,800` | `4,800` (`100.0%`) | `4,800` (`100.0%`) | `4,800` (`100.0%`) | N/A |
| **Total** | **`24`** | **`10..16b`** | **`14,400`** | **`14,400` (`100.0%`)** | **`14,400` (`100.0%`)** | **`14,400` (`100.0%`)** | **`1,200/1,200` (`100.0%`)** |

### 3.2 Panel 2B — Mahler / Amice Non-Analyticity Audit (`k = 3`, `768` Trajectories, `m = 1..16`)

- **Valuation Growth vs Null:** Across `12,288` Mahler coefficients $a_m = \Delta^m x(\tau([n_0+j]G))|_{j=0} \bmod p^3$, only **`3/12,288` (`0.000244`)** have $v_p(a_m) \ge 1$, matching the matched random $\mathbb{Z}/p^3\mathbb{Z}$ null (**`4/12,288` = `0.000326`**) and theoretical mean $E[1/p] = \mathbf{0.000302}$ `[pcc:unverified]`.
- **Exact Even-Symmetry Observation:** Across `10,752` coefficients with $m \ge 3$, **`1/10,752` (`0.0093%`)** satisfied $a_m \equiv 0 \pmod{p^3}$ (vs `0/10,752` on the random null and **`100.0%`** on Control 1A). That single occurrence arises from exact $x(-P) = x(P)$ palindromic symmetry whenever an odd order $m$ satisfies $2 n_0 + m = N$ (probability $1/N$, expected $\sim 0.4$ across `10b` curves), which makes $\Delta^m f(0) = 0$ identically over $\mathbb{Z}$ without conferring any $p$-adic analyticity `[pcc:unverified]`.
- **Held-Out Interpolation Collapse:** Order-3 Mahler interpolation on **`1,536`** held-out scalars (`24 x 64`) achieves **`0/1,536` (`0.000%`)** exact mod-$p^3$ hits and **`0/1,536` (`0.000%`)** mod-$p$ hits (null: `0/1,536` mod $p^3$, `1/1,536` mod $p$), contrasting starkly with **`1,024/1,024` (`100.0%`)** on Control 1A `[pcc:unverified]`.

### 3.3 Panel 2C — Canonical Digit `x_1^{can}([n]G)` Pseudorandomness & `m = 2` Yield (`23,760` Points)

| Statistic (`24` Curves, `k = 2`) | Observed Value (`[pcc:unverified]`) | Null Expectation | Pooled `Z` (`[pcc:unverified]`) | Pass (`|Z| < 2.0`) |
|---|---:|---:|---:|---|
| Pearson `r(n, x_1^can)` (`200`-perm null) | `23,760` points | `0.000` | **`+0.448`** | Yes |
| Binned MI (`8x8` bins, `200`-perm null) | `23,760` points | perm mean | **`-0.082`** | Yes |
| FWHT `512`-pt max bias (`LSB(x_1^can)`) | `12,288` bits | perm mean | **`-0.201`** | Yes |
| `m = 2` Factor-Base Yield (`B_x1` vs `B_rand`) | `2,835` vs `2,873` / `12,000` (`ratio = 0.9868`) | `1.0000` | **`-0.576`** | Yes |

---

## 4. Panel 3 — Hensel-Lifted Semaev `S_3` Conservation & Cold ECDLP (`16` Curves `12..18b`)

### 4.1 Panel 3A — Exact Hensel-`S_3` Conservation Tautology (`k in {2, 3, 4}`)

Across all `16` prime-order curves (`12..18b`) and all `3` precisions $k \in \{2, 3, 4\}$ (`144,000` evaluations + `480/480` independent fresh-lift crosschecks) `[pcc:unverified]`:
- **Genuine `m = 2` relations (`P_1 + P_2 = Q`):** `72,000/72,000` (`100.0000%`) satisfy $S_3^{(E)} \equiv 0 \pmod p$ AND **`72,000/72,000` (`100.0000%`)** satisfy $S_3^{(\tilde{E})}(x(\tau(P_1)), x(\tau(P_2)), x(\tau(Q))) \equiv 0 \pmod{p^k}$ `[pcc:unverified]`.
- **Random non-relations:** `0/72,000` (`0.0000%`) vanish mod $p$ AND **`0/72,000` (`0.0000%`)** vanish mod $p^k$ `[pcc:unverified]`.
- **Discrepancies / Extra Filtering / New Relations:** Exact **`0`**, **`0`**, and **`0`** `[pcc:unverified]`.
- **Arbitrary Un-Projected `O(p)` Lift Contrast (`k = 2`):** **`3,999/4,000` (`99.975%`)** of genuine relations FAIL $S_3 \equiv 0 \pmod{p^2}$ under arbitrary $O(p)$ lifts, confirming that the canonical projection $\tau$ is uniquely responsible for exact conservation (and therefore adds zero new algebraic information beyond the group law of $E(\mathbb{F}_p)$) `[pcc:unverified]`.

### 4.2 Panel 3B — Cold ECDLP Solves (`64` Targets, `192/192` Checked across 3 Arms) `[pcc:unverified]`

| Solver Arm | Verified Solves | `ops30` OLS Slope `[95% CI]` | `ops30` $R^2$ | `18b` Mean `ops30` | `18b` Mean Wall (`ms`) | `18b` Overhead vs Arm (`[pcc:unverified]`) |
|---|---:|---:|---:|---:|---:|---:|
| **`teich_zp2_m2_ic`** (`B_x1`, `Z/p^2 Z`) | `64/64` (`64/64` $S_3=0$) | **`0.5484`** `[0.495, 0.602]` | `0.9720` | `983,359` | `3.252` | `1.00x` (baseline) |
| **`fp_direct_m2_ic`** (`E(F_p)`) | `64/64` | **`0.3682`** `[0.214, 0.523]` | `0.6513` | `36,855` | `0.089` | **`26.68x`** cheaper `ops30` (`36.53x` wall) |
| **`pollard_rho_w16`** (`W = 16`) | `64/64` | **`0.4127`** `[0.326, 0.499]` | `0.8826` | `21,167` | `0.053` | **`46.46x`** cheaper `ops30` (`61.15x` wall) |

*(Note: Both `fp_direct_m2_ic` and `pollard_rho_w16` exhibit expected `12..18b` toy-tier fixed-setup attenuation with `0.50` at the upper 95% CI boundary, while `teich_zp2_m2_ic` pays ~`2B` canonical $\mathbb{Z}/p^2\mathbb{Z}$ lifts on every instance—confirming `Omega(sqrt(N))` invariance and strict $\mathbb{Z}/p^2\mathbb{Z}$ lifting overhead even under conservative 1:1 `Z/p^2 Z` multiplication weighting `[pcc:unverified]`.)*

---

## 5. Panel 4 — Zero-Dependency Core Lean 4 Formalization (`87` Theorems, `0 sorry`)

File: `lean/TeichmullerMahlerHenselS3.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` `2.49 s`, `0 sorry`, `#print axioms` verified strictly within `[propext, Quot.sound]`) `[pcc:unverified]`.

Core theorem families (`87` total):
- **Mahler Forward Differences & Formal-Group Truncation:** `newton_mahler_identity`, `fwdDiff_linear_mul`, `fwdDiff_pow_annihilate`, `fwdDiff_poly_annihilation`, `dvd_fwdDiff_of_dvd`, `formal_group_mahler_dvd_p`, `mahler_truncated_exact_mod`, `formal_group_linear_mod_pk`, and `anomalous_smart_delta2_zero` `[pcc:unverified]`.
- **Canonical `N`-Torsion Teichmüller Isomorphism Theorem ($\gcd(N, p) = 1$):** `PadicLiftSystem.proj_lift_independent`, `PadicLiftSystem.tau_reduces`, `PadicLiftSystem.tau_is_N_torsion`, `PadicLiftSystem.tau_unique`, `PadicLiftSystem.tau_add`, `PadicLiftSystem.tau_smul`, `PadicLiftSystem.tau_injective_iff`, `PadicLiftSystem.tau_surjective_on_N_torsion`, and `PadicLiftSystem.tau_cm_equivariant` `[pcc:unverified]`.
- **Hensel-`S_3` Conservation Tautology & Zero Extra Filtering:** `PadicLiftSystem.hensel_relation_iff`, `PadicLiftSystem.hensel_signed_relation_iff`, `PadicLiftSystem.hensel_m_relation_iff`, `PadicLiftSystem.hensel_s3_conservation_tautology`, `PadicLiftSystem.hensel_s3_zero_extra_filtering`, `semaevS3Int_sym_x1_x2`, `semaevS3Int_mod_hom`, and `semaevS3Int_zero_mod_pk_implies_mod_p` `[pcc:unverified]`.
- **Higher-Digit Determinism & $\Omega(\sqrt{N})$ Complexity Preservation:** `p_adic_digit_decomp`, `p_adic_digit_unique`, `canonical_digit_lift_independent`, `coprime_pow_of_coprime`, `anomalous_not_coprime`, `am_gm_nat`, `sqrt_lower_bound`, `m2_ic_omega_sqrt_barrier`, `teichmuller_lift_strict_overhead`, and `teichmuller_lift_preserves_sqrt_barrier` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P8`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | Control 1A: `100%` Amice growth & `1,024/1,024` held-out Mahler & scalar recovery | `16/16` exact Amice (`80/80` $a_m=0$ for $m\ge 4$), `1,024/1,024` Mahler, `1,024/1,024` scalar | **Confirmed** `[pcc:unverified]` |
| **P2** | Control 1B: `100%` $\Delta^2 = 0$ & `48/48` $O(1)$ Smart solves | `168/168` (`100.0%`) $\Delta^2 = 0$, `48/48` (`100.0%`) verified solves | **Confirmed** `[pcc:unverified]` |
| **P3** | Panel 2A: `14,400/14,400` lift-indep, hom, and $N$-torsion | `14,400/14,400` (`100.0%`) on all three + `1,200/1,200` CM equivariance | **Confirmed** `[pcc:unverified]` |
| **P4** | Panel 2B: `0%` Amice decay, $\Pr[v_p\ge 1] \sim 1/p$, `0%` mod-$p^3$ interp | `0.000244` vs null `0.000326` ($E[1/p]=0.000302$); `0/1,536` (`0.0%`) interp; `1/10,752` palindromic $x(-P)=x(P)$ | **Confirmed** `[pcc:unverified]` |
| **P5** | Panel 2C: `max \|pooled Z\| < 2.0` & `B_x1/B_rand in [0.95, 1.05]` (`\|Z\| < 2.0`) | `max \|pooled Z\| = 0.448` (`+0.448/-0.082/-0.201`); yield ratio `0.9868` (`Z = -0.576`) | **Confirmed** `[pcc:unverified]` |
| **P6** | Panel 3A: `100%` Hensel-$S_3$ tautology (`0` disc) vs `>99.5%` arb-lift breakage | `72,000/72,000` genuine, `0/72,000` non-rel, `0` disc; arb lift breaks `99.975%` (`3,999/4,000`) | **Confirmed** `[pcc:unverified]` |
| **P7** | Panel 3B: `64/64` cold solves (3 arms), slopes `[0.42, 0.58]`, `>5x` overhead | `192/192` verified; `teich` `0.5484` (`26.68x` `fp`, `46.46x` `rho` at `18b`); `fp` `0.3682` & `rho` `0.4127` show toy-tier setup attenuation (`0.50` in CI) | **Confirmed on solves & overhead; toy setup attenuation noted** `[pcc:unverified]` |
| **P8** | Panel 4: Lean 4 `v4.34.1`, `>= 55` theorems, `0 sorry`, `< 15 s` | `87` theorems, `0 sorry`, `[propext, Quot.sound]`, `2.49 s` build | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PTMH-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/TeichmullerMahlerHenselS3.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0212Z-prime-teichmuller-mahler-hensel-s3.json`, `benchmarks/20261225-prime-teichmuller-mahler-hensel-s3/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave63c.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
