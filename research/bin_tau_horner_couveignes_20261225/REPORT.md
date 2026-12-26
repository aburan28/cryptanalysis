# Wave 49D Report: Koblitz `tau`-Horner Chain (`LEAD-ICB-tau-horner-chain`), `w = 2` Hamming-Ball Orbit Repeats, and Exact `g = 1..6` Over-$\mathbb{F}_2$ Honda–Tate / Couveignes–Lercier Weil-Polynomial Census

- **Study directory:** `research/bin_tau_horner_couveignes_20261225/`
- **Branch:** `research/bin-tau-horner-couveignes-20261225`
- **Instrument commit (clean-tree `benchrec`):** `bc8591ea7f` (`commit_dirty: false`, total wall time `22.481 s` `[pcc:unverified]`)
- **Bench record:** `benchmarks/records/20261225T1836Z-bin-tau-horner-couveignes-20261225.json`
- **Lean 4 formalization:** `lean/BinTauHornerCouveignes.lean` (`leanprover/lean4:v4.34.1`, `36` public theorems, `0` placeholders, standard axioms only)
- **Prime-field transfer:** `transfers_to_prime_field_fp: false` (binary-extension Frobenius levers vanish over prime fields $\mathbb{F}_p$, where $\phi_p = \mathrm{id}$).
- **Provenance notice:** Every empirical count, ratio, interval, and performance measurement in this report is tagged `[pcc:unverified]`; zero `PCC-*` claims are minted.

![Wave 49D Summary Chart](REPORT.svg)

---

## Executive Summary & Lead Dispositions

1. **CLOSE `LEAD-ICB-tau-horner-chain` (`IDEA-20261018-f2cd4d`, `H-FROB-855915`):**
   Across $n \in \{17, 19, 23\}$ and $m \in \{2, 3\}$ on near-prime Koblitz curves ($K_{17,a=1}, K_{19,a=0}, K_{19,a=1}, K_{23,a=0}, K_{23,a=1}$) paired against size-matched ordinary non-Koblitz binary curves ($b \notin \mathbb{F}_2$) at identical factor-base cardinality $|F|$:
   - In $(m-1)$-enumerated table-lookup search, `tau_horner` saves **$\approx 1/m$** (NOT $1/m!$) relative to lex-symmetry-broken chains: on high-statistics cells ($n \in \{17, 19\}$), Koblitz mean `cost(horner) / cost(sb_lookup)` is **`0.435`** at $m = 2$ (theory $1/2 = 0.50$) and **`0.273`** at $m = 3$ (theory $1/3 = 0.333$, NOT $1/6 = 0.167$) `[pcc:unverified]`.
   - Against **full-$m!$ symmetry breaking** (the `IDEA-20261018-f2cd4d` exhaustive-$m$-coordinate / MITM accounting baseline), Koblitz pooled `cost(horner) / cost(sb_full)` is **`1.178`** at $m = 2$ and **`0.902`** at $m = 3$ (`0.871` and `0.832` on $n \in \{17, 19\}$), consistent with **`1.00`** (`95%` bootstrap CIs span `1.0` on virtually every cell) — confirming the Horner $m!$ is strictly the symmetry-breaking $m!$ relabelled `[pcc:unverified]`.
   - **Not $\tau$-specific:** Size-matched ordinary non-Koblitz binary curves using fixed doubling $\phi = [2]$ (`ord_horner_chain`, zero Frobenius endomorphism) achieve the **identical** $1/m$ lookup factor (`0.452` on `Ord17`, `0.505` on `Ord19` at $m = 2$; `0.299` on `Ord17`, `0.430` on `Ord19` at $m = 3$) `[pcc:unverified]`.
   - **Whole-solve gap to rho:** Across `120 / 120` group-replay-verified DLP solves (`[k]G == Q`), `tau_horner` whole-solve $S = \text{ops}/\sqrt{r}$ sits **`+9.22` to `+11.93` bits above matched $\sqrt{2n}$-quotiented Pollard rho** (growing with $n$ and $m$) `[pcc:unverified]`.

2. **CONFIRM `w = 2` Frobenius-Stable Hamming Ball Orbit-Repeat Penalty (`LEAD-ICB-nonlinear-frob-stable-bases`) `[pcc:unverified]`:**
   On $K_{17,a=1}, K_{19,a=0}, K_{19,a=1}$ comparing the verified Frobenius-stable normal-basis ball $B_{\le 2}^{\mathrm{norm}}$ against `20` matched random-basis balls $B_{\le 2}^{\mathrm{rand}}$ `[pcc:unverified]`:
   - Frobenius-orbit repeat rate among collected relations is **`6.1x` to `51.6x` higher** for the stable ball (`5.45%` vs `0.90%` on $K_{17,a=1}$; `12.90%` vs `0.25%` on $K_{19,a=0}$; `5.26%` vs `0.00%` on $K_{19,a=1}$) `[pcc:unverified]`.
   - Because $\tau$-stability forces entire $n$-point orbits simultaneously on or off the curve, $|F_{\mathrm{stab}}|$ fluctuates by $\pm n$ points (`85` vs `75.4`, `114` vs `93.9`, `76` vs `92.6`), directly driving the raw $P_{\mathrm{sys}}$ ratio (`1.26x`, `1.43x`, `0.67x`) `[pcc:unverified]`.
   - Across `63 / 63` verified complete DLP solves, un-folded stable-ball solves sit **`+11.07` to `+11.90` bits** above matched $\sqrt{2n}$-rho; even with an explicit orbit-folded $|F|/n$-column solver, solves remain **`+7.02` to `+8.25` bits** above matched $\sqrt{2n}$-rho `[pcc:unverified]`.

3. **COMPLETE Exact `g = 1..6` Over-$\mathbb{F}_2$ Honda–Tate / Couveignes–Lercier Weil-Polynomial Census (`H-FROB-ff99bf`, clearing `EV-FROB-a85eaf` & `EV-BINSTD-2d41c3` `IMP-H1`):**
   - In **`8.074 s`** with zero floating-point acceptance decisions (`ambiguous_count = 0`, `bigint_fallbacks = 0`, `2,003,008` exact integer Sturm checks), our Rolle-derivative + exact $\mathbb{Z}[\sqrt{2}]$ Sturm enumerator matches **6 / 6 LMFDB unfiltered totals identically**: `5, 35, 215, 1,645, 14,325, 164,937` `[pcc:unverified]`.
   - **`131 | #A(F_2)` (`ECC2K-130`):** Exact counts are **`0, 0, 0, 0, 24, 617`** for $g = 1..6$ (`g = 5` reproduces `EV-BINSTD-2d41c3`'s `24` hits, with `17` simple+ordinary and `14` passing necessary $a_r \ge 0$; `g = 6` newly yields `617` hits, with `497` simple, `294` simple+ordinary, and `193` passing necessary $a_r \ge 0$; `jacobian_sufficiency_claimed: false` on every hit) `[pcc:unverified]`.
   - **`163 | #A(F_2)` (`K-163`):** Exact counts are **`0, 0, 0, 0, 14, 381`** for $g = 1..6$ (`g = 5`: `8` simple+ordinary, `6` with $a_r \ge 0$; `g = 6`: `175` simple+ordinary, `122` with $a_r \ge 0$) `[pcc:unverified]`.
   - **Couveignes–Lercier pricing:** Although simple ordinary $\mathbb{F}_2$-abelian varieties with $131 \mid \#A(\mathbb{F}_2)$ exist abundantly at $g = 5, 6$, their Kummer projective embedding dimension is already $\mathbb{P}^{31}$ ($g = 5$) and $\mathbb{P}^{63}$ ($g = 6$) ($\mathbb{P}^{242}, \mathbb{P}^{728}$ for $3\Theta$), imposing non-linear membership equations strictly costlier than linear subspaces while buying at most $\log_2(131) = 7.033$ bits of Frobenius-orbit compression — already matched by $\sqrt{2n}$-quotiented Pollard rho (`2^60.8` on `ECC2K-130`) `[pcc:unverified]`.

---

## Panel 1A: `LEAD-ICB-tau-horner-chain` (`IDEA-20261018-f2cd4d`)

Note on $n = 17, a = 0$: $\#E_0(\mathbb{F}_{2^{17}}) = 130{,}972 = 4 \cdot 137 \cdot 239$ has no large prime subgroup (verified in unit test `koblitz_and_ordinary_curves_valid` `[pcc:unverified]`), so $n = 17$ tests $K_{17,a=1}$ ($r = 65{,}587$) paired with `Ord17_b4d49` ($r = 65{,}239$); $n = 19$ and $n = 23$ test both $E_0, E_1$ and their size-matched ordinary nulls.

### Relation-Collection Cost Comparison (`[pcc:unverified]`)

| Cell | Curve | Type | $r$ | $|F_{\mathrm{signed}}|$ | Plain ops/rel | SB-lkp ops/rel | Horner ops/rel | `H / SB_lkp` [95% CI] | `H / SB_full` [95% CI] | `Plain / H` |
|---|---|---|---:|---:|---:|---:|---:|---|---|---:|
| n17 m=2 | `K17_a1` | Koblitz | 65,587 | 256 | 1,129 | 1,129 | 507 | `0.449 [0.360, 0.547]` | `0.898 [0.728, 1.080]` | 2.23x |
| n17 m=2 | `Ord17_b4d49` | Ordinary | 65,239 | 256 | 1,059 | 1,059 | 479 | `0.452 [0.365, 0.552]` | `0.903 [0.737, 1.105]` | 2.21x |
| n19 m=2 | `K19_a0` | Koblitz | 130,873 | 488 | 2,179 | 2,179 | 1,004 | `0.461 [0.365, 0.581]` | `0.922 [0.721, 1.144]` | 2.17x |
| n19 m=2 | `K19_a1` | Koblitz | 262,543 | 488 | 2,773 | 2,773 | 1,099 | `0.396 [0.306, 0.500]` | `0.793 [0.614, 1.000]` | 2.52x |
| n19 m=2 | `Ord19_b31aa1` | Ordinary | 261,697 | 488 | 2,416 | 2,416 | 1,220 | `0.505 [0.393, 0.630]` | `1.010 [0.780, 1.289]` | 1.98x |
| n23 m=2 | `K23_a0` | Koblitz | 2,095,853 | 1,002 | 16,700 | 16,700 | 20,040 | `1.200 [0.500, 2.833]` | `2.400 [0.909, 5.429]` | 0.83x |
| n23 m=2 | `K23_a1` | Koblitz | 4,196,903 | 1,002 | 18,218 | 18,218 | 8,016 | `0.440 [0.190, 0.870]` | `0.880 [0.387, 1.818]` | 2.27x |
| n23 m=2 | `Ord23_b56cded` | Ordinary | 4,194,643 | 1,002 | 13,360 | 13,360 | 16,700 | `1.250 [0.600, 2.833]` | `2.500 [1.158, 5.714]` | 0.80x |
| n17 m=3 | `K17_a1` | Koblitz | 65,587 | 56 | 13,635 | 6,939 | 2,105 | `0.303 [0.218, 0.403]` | `0.926 [0.658, 1.223]` | 6.48x |
| n17 m=3 | `Ord17_b4d49` | Ordinary | 65,239 | 56 | 13,635 | 6,939 | 2,077 | `0.299 [0.220, 0.386]` | `0.914 [0.671, 1.204]` | 6.57x |
| n19 m=3 | `K19_a0` | Koblitz | 130,873 | 62 | 54,914 | 27,900 | 7,845 | `0.281 [0.149, 0.440]` | `0.857 [0.429, 1.438]` | 7.00x |
| n19 m=3 | `K19_a1` | Koblitz | 262,543 | 62 | 64,067 | 32,550 | 7,612 | `0.234 [0.120, 0.382]` | `0.713 [0.343, 1.178]` | 8.42x |
| n19 m=3 | `Ord19_b31aa1` | Ordinary | 261,697 | 62 | 40,463 | 20,558 | 8,837 | `0.430 [0.246, 0.682]` | `1.310 [0.750, 2.024]` | 4.58x |
| n23 m=3 | `K23_a0` | Koblitz | 2,095,853 | 120 | 1,152,000 | 580,800 | 72,000 | `0.124 [0.079, 0.567]` | `0.375 [0.261, 1.714]` | 16.00x |
| n23 m=3 | `K23_a1` | Koblitz | 4,196,903 | 120 | 192,000 | 96,800 | 52,364 | `0.541 [0.159, 1.133]` | `1.636 [0.480, 3.273]` | 3.67x |
| n23 m=3 | `Ord23_b56cded` | Ordinary | 4,194,643 | 120 | 230,400 | 116,160 | 88,615 | `0.763 [0.172, 2.231]` | `2.308 [0.545, 6.600]` | 2.60x |

### Complete DLP Solves vs Matched Pollard Rho (`120 / 120` verified `[k]G == Q`, `[pcc:unverified]`)

| Cell | Curve | Plain $S$ | SB-lkp $S$ | Horner $S$ | Matched Rho $S_\rho$ | Horner Gap vs Rho (bits) |
|---|---|---:|---:|---:|---:|---:|
| n17 m=2 | `K17_a1` | 221.9 | 221.9 | 128.6 | 0.215 | **+9.22** |
| n17 m=2 | `Ord17_b4d49` | 277.4 | 277.4 | 131.0 | 0.886 | **+7.21** |
| n19 m=2 | `K19_a0` | 474.5 | 474.5 | 373.0 | 0.203 | **+10.84** |
| n19 m=2 | `K19_a1` | 501.5 | 501.5 | 246.7 | 0.203 | **+10.24** |
| n19 m=2 | `Ord19_b31aa1` | 385.7 | 385.7 | 215.7 | 0.886 | **+7.93** |
| n17 m=3 | `K17_a1` | 1,561.6 | 796.2 | 245.4 | 0.215 | **+10.16** |
| n17 m=3 | `Ord17_b4d49` | 1,502.0 | 766.0 | 274.7 | 0.886 | **+8.28** |
| n19 m=3 | `K19_a0` | 3,265.1 | 1,660.2 | 795.8 | 0.203 | **+11.93** |
| n19 m=3 | `K19_a1` | 2,458.4 | 1,250.2 | 461.2 | 0.203 | **+11.15** |
| n19 m=3 | `Ord19_b31aa1` | 2,609.9 | 1,327.0 | 546.4 | 0.886 | **+9.27** |

**Mechanism (proved in Lean 4 Theorems 6–10 `[pcc:unverified]`):**
In an $(m-1)$-enumerated lookup search, lex symmetry breaking cuts the $(m-1)$-variable core by $(m-1)!$ while reducing unordered solutions by $m! = m \cdot (m-1)!$, leaving a factor of $1/m$ (`~0.50` at $m=2$, `~0.33` at $m=3$) relative to an asymmetric Horner chain. In full-$m$-variable symmetry breaking (e.g., SAT/WDSat/MITM), both search domains reduce by $m!$ identically (`ratio = 1.0`). Crucially, fixed doubling $\phi = [2]$ on ordinary non-Koblitz curves matches Koblitz $\tau$-Horner on every high-statistics cell, closing `LEAD-ICB-tau-horner-chain`.

---

## Panel 1B: `w = 2` Frobenius-Stable Normal-Basis vs Random-Basis Hamming Balls (`[pcc:unverified]`)

| Curve | $|B_{\le 2}|$ | $|F_{\mathrm{stab}}|$ (orbits) | Mean $|F_{\mathrm{rand}}|$ | Exact $P_{\mathrm{sys}}$ (stab / rand) | Orbit Repeat Rate (stab / rand) | Unfolded Solve Ops (stab / rand) | $\log_2(\text{stab}/\text{rand})$ [95% CI] | Orbit-Folded Ops | Unfolded Gap vs Rho |
|---|---:|---|---:|---|---|---|---|---:|---:|
| `K17_a1` | 153 | 85 (5) | 75.4 | `0.0552 / 0.0438` (`1.26x`) | **`5.45%` / `0.90%`** (`6.1x`) | `127,763 / 131,567` | `-0.04 [-0.28, +0.21]` | 7,135 | **+11.18 b** |
| `K19_a0` | 190 | 114 (6) | 93.9 | `0.0488 / 0.0340` (`1.43x`) | **`12.90%` / `0.25%`** (`51.6x`) | `281,745 / 397,503` | `-0.50 [-0.72, -0.24]` | 20,738 | **+11.90 b** |
| `K19_a1` | 190 | 76 (4) | 92.6 | `0.0111 / 0.0165` (`0.67x`) | **`5.26%` / `0.00%`** | `223,803 / 467,797` | `-1.06 [-1.26, -0.84]` | 31,779 | **+11.07 b** |

Every single complete solve (`63 / 63`) verified `[k]G == Q`. The stable normal-basis ball suffers `6.1x–51.6x` higher Frobenius-orbit relation repeats and discrete $\pm n$ orbit quantization of $|F_{\mathrm{stab}}|$ (so `K19_a1` drops from 5 expected orbits to 4 = 76 points, cutting $P_{\mathrm{sys}}$ by `0.67x`), and even with explicit orbit-folded linear algebra remains `+7.02` to `+8.25` bits above matched $\sqrt{2n}$-rho `[pcc:unverified]`.

---

## Panel 2: Exact Exhaustive `g = 1..6` Over-$\mathbb{F}_2$ Honda–Tate / Couveignes–Lercier Census (`[pcc:unverified]`)

Using recursive Rolle-derivative conservative bracket generation plus **100% exact integer + $\mathbb{Z}[\sqrt{2}]$ Sturm root certification** (`ambiguous_count = 0`, `bigint_fallbacks = 0`, wall time `8.074 s`):

| $g$ | Pell Ceiling $\lfloor(3+2\sqrt{2})^g\rfloor$ | Exact Sturm Tests | Unfiltered Count | LMFDB Control | `mod 5` | `mod 19` | **`131 \| #A(F_2)`** | `131` Simple+Ord | `131` + $a_r \ge 0$ | **`163 \| #A(F_2)`** | `163` Simple+Ord | `163` + $a_r \ge 0$ | Kummer Dim |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 5 | 5 | **5** | 5 (OK) | 1 | 0 | **0** | 0 | 0 | **0** | 0 | 0 | $\mathbb{P}^1$ |
| 2 | 33 | 63 | **35** | 35 (OK) | 6 | 1 | **0** | 0 | 0 | **0** | 0 | 0 | $\mathbb{P}^3$ |
| 3 | 197 | 615 | **215** | 215 (OK) | 51 | 6 | **0** | 0 | 0 | **0** | 0 | 0 | $\mathbb{P}^7$ |
| 4 | 1,153 | 6,731 | **1,645** | 1,645 (OK) | 393 | 70 | **0** | 0 | 0 | **0** | 0 | 0 | $\mathbb{P}^{15}$ |
| 5 | 6,725 | 93,796 | **14,325** | 14,325 (OK) | 3,496 | 712 | **24** | 17 | 14 | **14** | 8 | 6 | $\mathbb{P}^{31}$ |
| 6 | 39,201 | 1,901,798 | **164,937** | 164,937 (OK) | 38,530 | 8,922 | **617** | 294 | 193 | **381** | 175 | 122 | $\mathbb{P}^{63}$ |

*Note:* $a_r \ge 0$ ($1 \le r \le g$) is a necessary-only curve-place count condition; `jacobian_sufficiency_claimed: false` on every hit. Full hit lists are committed in `results/weil_hits_131.json` (`641` hits) and `results/weil_hits_163.json` (`395` hits).

### Representative Simple Ordinary Survivors (`[pcc:unverified]`)
- **`g = 5`, `131 | #A(F_2)`:** $h(x) = x^5 - 5x^3 + x^2 + 5x - 1$, $P_A(1) = h(3) = 131$, Newton slopes `0x5, 1x5` (ordinary), $a_r = [3, 6, 3, 3, 4]$.
- **`g = 6`, `131 | #A(F_2)`:** $h(x) = x^6 - 2x^5 - 4x^4 + 7x^3 + 4x^2 - 4x - 1$, $P_A(1) = h(3) = 131$, Newton slopes `0x6, 1x6` (ordinary), $a_r = [1, 8, 3, 2, 10, 5]$.
- **`g = 5`, `163 | #A(F_2)`:** $h(x) = x^5 + x^4 - 6x^3 - 2x^2 + 6x + 1$, $P_A(1) = h(3) = 163$, Newton slopes `0x5, 1x5` (ordinary), $a_r = [4, 4, 4, 1, 7]$.
- **`g = 6`, `163 | #A(F_2)`:** $h(x) = x^6 - x^5 - 8x^4 + 10x^3 + 11x^2 - 15x + 1$, $P_A(1) = h(3) = 163$, Newton slopes `0x6, 1x6` (ordinary), $a_r = [2, 5, 6, 4, 6, 4]$.

### Algebraic-Group / Couveignes–Lercier Cost Verdict
1. Dimensions $g \le 4$ are **exhaustively excluded** for both `ECC2K-130` (`131`) and `K-163` (`163`).
2. Dimensions $g = 5, 6$ DO admit abundant simple ordinary isogeny classes (`17` / `294` for `131`; `8` / `175` for `163`), definitively resolving `H-FROB-ff99bf` and clearing `IMP-H1` from `EV-FROB-a85eaf` and `EV-BINSTD-2d41c3` `[pcc:unverified]`.
3. However, NO $g \in \{5, 6\}$ survivor yields a sub-rho factor base at $n = 131$: even if a survivor is a Jacobian, embedding $A/\mathbb{F}_2$ requires Kummer dimension $2^g - 1 \in \{31, 63\}$ (or $3^g - 1 \in \{242, 728\}$ for $3\Theta$) with non-linear defining equations whose algebraic-system degree dominates linear subspaces, whereas the Frobenius-orbit gain is capped at $\log_2(131) = 7.033$ bits — already matched by $\sqrt{2n}$-quotiented Pollard rho.

---

## Panel 3: Lean 4 Formalization (`lean/BinTauHornerCouveignes.lean`)

- Built cleanly with `leanprover/lean4:v4.34.1`, zero external dependencies, **`36` public theorems** (plus `2` private divisibility lemmas), zero placeholders, standard axioms only:
  - **Theorems 1–10:** Exact $m!$, $1/m$, and $1.0\times$ full-SB cost identities (`plain_vs_horner_cost_ratio`, `sb_full_vs_horner_cost_equality`, `sb_lookup_vs_horner_factor_m`, `horner_tuple_count_multiplier_invariant`).
  - **Theorems 11–18:** Exact $B_{\le 2}$ sizes (`153, 190, 8646`) and orbit counts (`9, 10, 66`), Frobenius-orbit invariance (`frob_iter_orbit_invariant`, `frob_pair_relation_collapse`), and orbit-repeat rank ceiling (`frob_orbit_rank_ceiling`).
  - **Theorems 19–30:** Exact palindromic identities $P_A(1) = h(3)$ for $g = 1..6$, universal Pell norm invariant $X_g^2 = 2 Y_g^2 + 1$ certifying exact integer ceilings `5, 33, 197, 1153, 6725, 39201`, $g = 1, 2$ impossibility for `131` and `163`, and exact $\mathbb{Z}[\sqrt{2}]$ sign-oracle antisymmetry (`signZSqrt2_neg`).
  - **Theorems 31–36:** Kummer/3$\Theta$ embedding dimensions, Frobenius gain bit caps, and formal non-transfer to prime fields (`prime_field_frob_iter_id`, `prime_field_tau_horner_collapses_to_plain`, `transfers_to_prime_field_fp_false`).

---

## Reproducibility & Gate Receipts

- `expspec validate research/bin_tau_horner_couveignes_20261225/EXP-BIN-TAUHORNER-001.yaml`: **OK**
- `cargo test --release` (`4/4` tests) & `cargo clippy --all-targets -- -D warnings`: **0 warnings**
- `lake build` (`lean/`): **Build completed successfully (36 public theorems)**
- `tools/benchrec.py`: `commit_dirty: false`, `wall_s: 22.481 s` (`< 45 s`) `[pcc:unverified]`
- `otto audit --reverify`: **exit 0** (pinned certificate verifier + Lean 4 verifier re-executed cleanly)
- `otto lint-prose`: **clean**
- `tools/prepush_research_gate.py --base origin/main`: **STATUS: OK**
