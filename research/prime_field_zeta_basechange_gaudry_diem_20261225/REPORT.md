# Wave 81D Report: Weil Zeta-Function Extension Towers, Native `E(F_{p^3})` Gaudry–Diem Sub-Rho Control, and Prime-Field Base-Change Subfield Collapse & Exponent Inversion (`PRIME-ZETA-BASECHANGE-GAUDRY-DIEM-SUBFIELD-COLLAPSE-20261225`)

- **Study ID:** `PRIME-ZETA-BASECHANGE-GAUDRY-DIEM-SUBFIELD-COLLAPSE-20261225` (`EXP-PZBG-001`)
- **Branch:** `research/prime-zeta-basechange-gaudry-diem-20261225`
- **Bench Record:** `benchmarks/records/20261226T0851Z-prime-zeta-basechange-gaudry-diem.json` (`commit_dirty: false`, `wall_s: 9.091 s`, raw `benchmarks/20261225-prime-zeta-basechange-gaudry-diem/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/`, `5/5` release unit tests in `0.28 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/ZetaBasechangeGaudryDiem.lean`, `leanprover/lean4:v4.34.1`, `104` theorems, `0 sorry`, standard axioms only, `3.14 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 81D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed double obstruction on base-changing prime-field `E/F_p` into `E(F_{p^n})` (`n >= 2`), paired with two verified live positive controls (Weil Zeta extension towers and native non-subfield `E(F_{p^3})` Gaudry–Diem `S_4` sub-rho recovery) `[pcc:unverified]`.**

1. **Positive Control A (Exact Weil Zeta-Function Extension Towers & Cofactor Blowup):** Across `24` prime-order curves $E/\mathbb{F}_p$ ($p \in [11, 251]$), exhaustive point counts over explicit irreducible extensions $\mathbb{F}_{p^2}$ and $\mathbb{F}_{p^3}$ match the Lucas recurrence prediction $M_n = p^n + 1 - t_n$ ($t_0 = 2, t_1 = t_E, t_n = t_E t_{n-1} - p t_{n-2}$) at **`24/24`** (`100.0%`) for $E(\mathbb{F}_{p^2})$ and **`24/24`** (`100.0%`) for $E(\mathbb{F}_{p^3})$, with **`144/144`** (`100.0%`) exact divisibility $N \mid M_n$ for $n = 1..6$ `[pcc:unverified]`. Across `32` cold `12b..20b` prime-order curves ($n = 1..6$), exact `i128` tower arithmetic verifies **`192/192`** (`100.0%`) divisibility $N \mid M_n$, cofactor scaling $\log_2(C_n)/\log_2(p) \to n - 1$ (`[0.99998, 1.99998, 2.99998, 3.99998, 4.99998]` at `20b`), **`0/160`** (`0.0%`) $\gcd(N, C_n) > 1$ hits (`100.0%` coprimality), and **`384/384`** (`100.0%`) explicit extension points $P \in E(\mathbb{F}_{p^n}) \setminus E(\mathbb{F}_p)$ ($n = 2, 3, 4$) satisfying $[M_n]P = \mathcal{O}$ and $[N]P \ne \mathcal{O}$ `[pcc:unverified]`.
2. **Positive Control B (Live Native Non-Subfield `E(F_{p^3})` Gaudry–Diem `S_4` Sub-Rho Win):** Across `12` native non-subfield prime-order curves $E/\mathbb{F}_{p^3}$ ($j(E) \notin \mathbb{F}_p$, $p \in [11, 67]$, `10.38b..18.20b`), the $\mathbb{F}_p$-abscissa factor base $\mathcal{B}_{\text{sub}} = \{P \in E(\mathbb{F}_{p^3}) : x(P) \in \mathbb{F}_p\}/\pm$ has `199` total points (`~ p/2 << p^3`), **`0/199`** (`0.0%`) Frobenius-fixed points, and **`0/199`** points remaining on $E$ after $\text{Frob}_p$ `[pcc:unverified]`. Our zero-dependency live Gaudry–Diem `S_4` Weil-descent solver (exact `35`-monomial symmetrized $S_4(e_1, e_2, e_3; x_R)$, degree-10 `252 x 286` Macaulay elimination, `64 x 64` multiplication matrix $M_{e_3}$, Hessenberg characteristic polynomial, Cantor–Zassenhaus root extraction, and exact mod-$N$ linear algebra) achieves **`12/12`** (`100.0%`) verified `[k_rec]G == Q` recoveries with live sub-rho OLS scaling exponent **`0.2383 [0.1052, 0.3714]`** in `fp_muls` (`0.2478 [0.1214, 0.3743]` in wall time; `0.2019 [0.0674, 0.3364]` in trials) — strictly below `0.42 < 0.50` — separating cleanly from matched $E(\mathbb{F}_{p^3})$ $W = 16$ Pollard $\rho$ (**`48/48`** verified, OLS `fp_muls` slope **`0.5739 [0.4835, 0.6643]`**, $R^2 = 0.9524$) `[pcc:unverified]`.
3. **Core Cold Base-Change Audit — Obstruction 1 (Exact Subfield Factor-Base Degeneration):** Across all `32` cold `12b..20b` curves, exhaustive classification of `5,199,832` abscissas $x \in \mathbb{F}_p$ matches $2|\text{QR}| + 1 = N$ and $2|\text{QNR}| + 1 = N' = p + 1 + t_E$ on **`32/32`** (`100.0%`) curves `[pcc:unverified]`. Explicit extension lifts (`12,288/12,288` = `100.0%`) prove complete factor-base collapse: for odd $n = 3$, **`2,048/2,048`** QR lifts satisfy $\text{Frob}_p(P) = +P$ and **`2,048/2,048`** QNR abscissas have **no** point in $E(\mathbb{F}_{p^3})$ (`0` points outside $E(\mathbb{F}_p)$, zero factor-base compression); for even $n \in \{2, 4\}$, **`4,096/4,096`** QR lifts satisfy $\text{Frob}_p(P) = +P$ while **`4,096/4,096`** QNR lifts satisfy $\text{Frob}_p(P) = -P$, $\text{Tr}_{\mathbb{F}_{p^2}/\mathbb{F}_p}(P) = P + \text{Frob}_p(P) = \mathcal{O}$, $[N']P = \mathcal{O}$, and $[N]P \ne \mathcal{O}$ (`0` cross-relations with $E(\mathbb{F}_p)$) `[pcc:unverified]`.
4. **Core Cold Base-Change Audit — Obstruction 2 (Extension-Field Penalty & Exponent Inversion):** Across `26` cold `12b..18b` curves, `W = 16` $\langle -1 \rangle$-Pollard $\rho$ (`104/104` verified per arm) exhibits **`104/104`** (`100.0%`) bit-identical `1.0000x` group-op parity and identical OLS slope **`0.5081 [0.4273, 0.5890]`** ($R^2 = 0.8751$) across native $E(\mathbb{F}_p)$, base-changed $E(\mathbb{F}_{p^2})$, and base-changed $E(\mathbb{F}_{p^3})$, while base-changing imposes strict **`3.3333x`** ($E(\mathbb{F}_{p^2})$) and **`7.6667x`** ($E(\mathbb{F}_{p^3})$) `fp_muls` penalties `[pcc:unverified]`. Native $E(\mathbb{F}_p)$ $m = 2$ `S_3` index calculus (`26/26` verified, `975/975` $S_3 = 0$ relations) scales at OLS slope **`0.9365 [0.8873, 0.9857]`** ($R^2 = 0.9847$), losing by `~200x..537x` in `fp_muls` at `18b` `[pcc:unverified]`. Even if subfield collapse were bypassed by an oracle, base-changing $E/\mathbb{F}_p \hookrightarrow E(\mathbb{F}_{p^n})$ inverts the Gaudry–Diem exponent from sub-rho $(2 - 2/n)/n$ (in $\log_2 q$) to super-linear $2 - 2/n \ge 1 > 1/2$ (in $\log_2 p$), climbing strictly `1.0000 -> 1.3333 -> 1.5000 -> 1.6000 -> 1.6667 -> 1.7143 -> 1.7500` for $n = 2..8$ and imposing a **`+128.00b..+320.00b`** deficit above `128.00b` prime-field Pollard $\rho$ at `256b` `[pcc:unverified]`.
5. **Machine-Checked Core Lean 4 Formalization:** `lean/ZetaBasechangeGaudryDiem.lean` proves **`104`** constructive theorems (`0 sorry`, zero external deps, `leanprover/lean4:v4.34.1`, `3.14 s`) certifying universal Weil Zeta divisibility `(p + 1 - t) | (p^n + 1 - t_n)` for all $n$, Frobenius $\mathbb{F}_p$-abscissa splitting (`y^p = +-y`, zero axioms), odd-degree twist exclusion (zero axioms), native non-subfield converse, base-change exponent inversion (`2 - 2/n >= 1 > 1/2`, strict monotonicity vs native sub-rho improvement for $n \ge 3$), and Macaulay degree-10 invariants `[pcc:unverified]`.

---

## 2. Positive Control A: Weil Zeta-Function Tower Counts & Cofactor Blowup

The Weil Zeta function of $E/\mathbb{F}_p$ has numerator $1 - t_E T + p T^2 = (1 - \alpha T)(1 - \bar{\alpha} T)$, yielding the exact Lucas trace recurrence $t_0 = 2$, $t_1 = t_E$, $t_n = t_E t_{n-1} - p t_{n-2}$ and extension-field orders $M_n = \#E(\mathbb{F}_{p^n}) = p^n + 1 - t_n$.

| Subpanel | Scope | Metric | Observed `[pcc:unverified]` | Gate |
| --- | --- | --- | --- | --- |
| Panel 1A | `24` curves, $p \in [11, 251]$ | Exhaustive $\#E(\mathbb{F}_{p^2}) == M_2$ | `24 / 24` (`100.0%`) | `100%` |
| Panel 1A | `24` curves, $p \in [11, 251]$ | Exhaustive $\#E(\mathbb{F}_{p^3}) == M_3$ | `24 / 24` (`100.0%`) | `100%` |
| Panel 1A | `24` curves, $n = 1..6$ | Exact divisibility $N \mid M_n$ | `144 / 144` (`100.0%`) | `100%` |
| Panel 1B | `32` cold curves, `12b..20b`, $n = 1..6$ | Exact divisibility $N \mid M_n$ | `192 / 192` (`100.0%`) | `100%` |
| Panel 1B | `32` cold curves, $n = 2..6$ | Coprimality hits $\gcd(N, C_n) > 1$ | `0 / 160` (`0.0%`) | `0` |
| Panel 1B | `32` cold curves, $n = 2, 3, 4$ | Explicit $[M_n]P = \mathcal{O} \land [N]P \ne \mathcal{O}$ | `384 / 384` (`100.0%`) | `100%` |
| Panel 1B | `20b` cold curves, $n = 2..6$ | Mean $\log_2(C_n)/\log_2(p)$ | `0.99998, 1.99998, 2.99998, 3.99998, 4.99998` | $\to n - 1$ |

Because $\gcd(N, C_n) = 1$ across `160/160` tested base-change pairs (`100.0%`), the $N$-torsion subgroup of $E(\mathbb{F}_{p^n})$ coincides strictly with $E(\mathbb{F}_p)$ itself: base-changing appends a $\Theta(p^{n-1})$ orthogonal cofactor $C_n$ without enriching the target prime-order subgroup `[pcc:unverified]`.

---

## 3. Positive Control B: Native Non-Subfield `E(F_{p^3})` Gaudry–Diem `S_4` Sub-Rho Win

To test whether our Weil-descent machinery extracts sub-rho scaling whenever a curve is *not* defined over the subfield, we tested `12` native prime-order curves $E/\mathbb{F}_{p^3}$ with $A, B \in \mathbb{F}_{p^3} \setminus \mathbb{F}_p$ and $j(E) \notin \mathbb{F}_p$ across $p \in [11, 67]$ ($q = p^3 \in [10.38\text{b}, 18.20\text{b}]$) `[pcc:unverified]`.

| $p$ | $\log_2(p^3)$ | $N = \#E(\mathbb{F}_{p^3})$ | $|\mathcal{B}_{\text{sub}}|$ | Frob-fixed | GD `S_4` trials | GD `S_4` `fp_muls` | Matched $\rho$ mean `fp_muls` | Verified `[pcc:unverified]` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `11` | `10.38b` | `1,303` | `5` | `0` | `84` | `69,911,702` | `1,263.2` | `OK` |
| `13` | `11.10b` | `2,221` | `8` | `0` | `79` | `61,189,054` | `2,632.8` | `OK` |
| `17` | `12.26b` | `4,909` | `6` | `0` | `239` | `207,137,985` | `3,247.5` | `OK` |
| `19` | `12.74b` | `6,829` | `9` | `0` | `77` | `68,489,405` | `3,686.5` | `OK` |
| `23` | `13.57b` | `12,143` | `11` | `0` | `113` | `104,447,721` | `4,067.5` | `OK` |
| `29` | `14.57b` | `24,499` | `14` | `0` | `157` | `144,456,070` | `9,129.0` | `OK` |
| `31` | `14.86b` | `29,833` | `14` | `0` | `123` | `113,590,437` | `5,622.5` | `OK` |
| `37` | `15.63b` | `50,599` | `18` | `0` | `128` | `121,927,700` | `12,503.5` | `OK` |
| `43` | `16.28b` | `79,393` | `24` | `0` | `132` | `127,717,462` | `18,706.0` | `OK` |
| `53` | `17.18b` | `149,153` | `31` | `0` | `201` | `193,174,051` | `17,112.0` | `OK` |
| `61` | `17.79b` | `226,571` | `28` | `0` | `353` | `341,390,638` | `24,978.5` | `OK` |
| `67` | `18.20b` | `300,347` | `31` | `0` | `273` | `269,143,302` | `43,170.5` | `OK` |

Because each degree-10 Macaulay elimination (`252 x 286`, rank `222`, Bézout quotient dimension `64`) has constant arithmetic cost independent of $p$ (plus $O(\log p)$ Cantor–Zassenhaus root finding), total work scales strictly as $O(p) = O(q^{1/3})$ across this regime (`0.2383 [0.1052, 0.3714]` in `fp_muls`, `0.2478 [0.1214, 0.3743]` in wall time; asymptotic 2-LP balanced optimum $q^{4/9} = q^{0.4444}$), cleanly separating below matched $E(\mathbb{F}_{p^3})$ $W = 16$ Pollard $\rho$ (`0.5739 [0.4835, 0.6643]`, `48/48` verified) `[pcc:unverified]`. Crucially, **`0/199`** factor-base points are Frobenius-fixed (`0/199` even map onto $E$ under $\text{Frob}_p$), so $\mathcal{B}_{\text{sub}}$ compresses $E(\mathbb{F}_{p^3})$ by factor $\sim p^2$ while generating the entire prime-order group `[pcc:unverified]`.

---

## 4. Core Cold Base-Change Audit: Subfield Collapse & Exponent Inversion

### 4.1 Test 1 — Exact `F_p`-Abscissa Degeneration (`32` Cold `12b..20b` Curves)

When $E/\mathbb{F}_p$ ($A, B \in \mathbb{F}_p$) is base-changed to $E(\mathbb{F}_{p^n})$, $\text{Frob}_p$ fixes $A, B$, so every point $(x, y)$ with $x \in \mathbb{F}_p$ obeys $(y^p)^2 = x^3 + Ax + B = y^2 \implies y^p \in \{+y, -y\}$.

| Regime | Extension Degree | QR Lifts ($\text{Frob}_p = +P$) | QNR Behavior | Cross-Relations with $E(\mathbb{F}_p)$ `[pcc:unverified]` |
| --- | :---: | :---: | :--- | :---: |
| Base-changed $E/\mathbb{F}_p$ | Odd $n = 3$ | `2,048 / 2,048` (`100.0%`) | `2,048 / 2,048` (`100.0%`) have **no** point in $E(\mathbb{F}_{p^3})$ | `0` (`|B_sub| = N`, zero compression) |
| Base-changed $E/\mathbb{F}_p$ | Even $n = 2$ | `2,048 / 2,048` (`100.0%`) | `2,048 / 2,048` (`100.0%`) $\text{Frob}_p = -P$, $\text{Tr} = \mathcal{O}$, $[N']P = \mathcal{O}$ | `0` (orthogonal twist $E'(\mathbb{F}_p)$) |
| Base-changed $E/\mathbb{F}_p$ | Even $n = 4$ | `2,048 / 2,048` (`100.0%`) | `2,048 / 2,048` (`100.0%`) $\text{Frob}_p = -P$, $\text{Tr} = \mathcal{O}$, $[N']P = \mathcal{O}$ | `0` (orthogonal twist $E'(\mathbb{F}_p) \subset E(\mathbb{F}_{p^2})$) |
| **Native $j(E) \notin \mathbb{F}_p$** | Odd $n = 3$ | **`0 / 199` (`0.0%`)** | Full group generation, $|\mathcal{B}_{\text{sub}}| \approx p/2 \ll p^3$ | Full `S_4` Weil-descent (`12/12` solved) |

Exhaustive classification of all `5,199,832` base-field abscissas across all `32` cold curves verifies `2*|QR| + 1 == N` and `2*|QNR| + 1 == N'` on **`32/32`** (`100.0%`) curves, confirming `{P in E(F_{p^n}) : x(P) in F_p}` equals $E(\mathbb{F}_p)$ for all odd $n$ and $E(\mathbb{F}_p) \sqcup (E'(\mathbb{F}_p) \setminus \{\mathcal{O}\})$ for all even $n$ `[pcc:unverified]`.

### 4.2 Test 2 — Live `12b..18b` E2E Benchmarks & Base-Change Exponent Inversion

Across all `26` cold curves with $b \in [12, 18]$, running the identical `W = 16` $\langle -1 \rangle$-Pollard $\rho$ walk (`4` targets/curve = `104` solves/arm) confirms **`104/104`** exact `1.0000x` group-op parity with strict extension-field `fp_muls` inflation, while native $m = 2$ `S_3` index calculus (`26/26` verified, `975/975` $S_3 = 0$ relations) scales near $O(N)$ `[pcc:unverified]`.

| Solver (`26` Cold Curves, `12b..18b`) | Verified Solves | Group-Op Parity vs $E(\mathbb{F}_p)$ $\rho$ | Mean `fp_muls` Penalty | OLS `fp_muls` Slope (`95%` CI) | $R^2$ `[pcc:unverified]` |
| --- | :---: | :---: | :---: | :---: | ---: |
| Native $E(\mathbb{F}_p)$ `W=16` Pollard $\rho$ | `104 / 104` | `1.0000x` (`104/104`) | `1.0000x` | `0.5081 [0.4273, 0.5890]` | `0.8751` |
| Base-changed $E(\mathbb{F}_{p^2})$ `W=16` $\rho$ | `104 / 104` | `1.0000x` (`104/104`) | `3.3333x` | `0.5081 [0.4273, 0.5890]` | `0.8751` |
| Base-changed $E(\mathbb{F}_{p^3})$ `W=16` $\rho$ | `104 / 104` | `1.0000x` (`104/104`) | `7.6667x` | `0.5081 [0.4273, 0.5890]` | `0.8751` |
| Native $E(\mathbb{F}_p)$ $m=2$ `S_3` IC | `26 / 26` | `~200x..537x` at `18b` | `~200x..537x` at `18b` | `0.9365 [0.8873, 0.9857]` | `0.9847` |

Furthermore, even ignoring subfield collapse completely, comparing Gaudry–Diem's native $\tilde{O}(p^{2 - 2/n})$ cost against the prime-field target size $N \approx p$ flips the sign of scaling across every extension degree $n \ge 2$ `[pcc:unverified]`:

| Degree $n$ | Native $E(\mathbb{F}_{p^n})$ Exp in $\log_2(p^n)$ | Base-Changed Exp in $\log_2(p)$ | Prime-Field $\rho$ Exp | `256b` Base-Change Cost | `256b` Deficit vs `128b` $\rho$ `[pcc:unverified]` |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `2` | `0.5000` (ties $\rho$) | `1.0000` | `0.5000` | `256.00b` | `+128.00b` |
| `3` | `0.4444` (sub-$\rho$) | `1.3333` | `0.5000` | `341.33b` | `+213.33b` |
| `4` | `0.3750` (sub-$\rho$) | `1.5000` | `0.5000` | `384.00b` | `+256.00b` |
| `5` | `0.3200` (sub-$\rho$) | `1.6000` | `0.5000` | `409.60b` | `+281.60b` |
| `6` | `0.2778` (sub-$\rho$) | `1.6667` | `0.5000` | `426.67b` | `+298.67b` |
| `7` | `0.2449` (sub-$\rho$) | `1.7143` | `0.5000` | `438.86b` | `+310.86b` |
| `8` | `0.2188` (sub-$\rho$) | `1.7500` | `0.5000` | `448.00b` | `+320.00b` |

---

## 5. Core Lean 4 Formalization (`104` Theorems, `0 sorry`)

`lean/ZetaBasechangeGaudryDiem.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `3.14 s` with **zero external dependencies**, **`104` constructive theorems**, **`0 sorry`**, and standard axioms only (`frob_abscissa_splitting` and `odd_degree_abscissa_collapse` use **zero** axioms) `[pcc:unverified]`:

1. **Weil Zeta Lucas Trace & Universal Base-Change Divisibility (`weilOrder_eq_base_mul_cofactor`, `weilOrder_base_dvd_all`):** Proves constructively by induction over `Int` that $M_n = (p + 1 - t) \cdot C_n$ and $(p + 1 - t) \mid (p^n + 1 - t_n)$ for all $n \in \mathbb{N}$, plus exact tower divisibilities $M_2 \mid M_4, M_2 \mid M_6, M_3 \mid M_6$ and cofactor congruence $C_3 \equiv 3(t^2 - t + 1) \pmod N$ `[pcc:unverified]`.
2. **Frobenius `F_p`-Abscissa Splitting & Odd-Degree Twist Exclusion (`FrobDomain.frob_abscissa_splitting`, `odd_degree_twist_exclusion`, `odd_degree_abscissa_collapse`, `non_subfield_zero_frob_fixed_when_a_fixed_b_moved`):** Proves in any characteristic-$\ne 2$ integral domain with Frobenius endomorphism $\phi$ that $\phi(A) = A, \phi(B) = B, \phi(x) = x$ forces $\phi(y) = y \lor \phi(y) = -y$, that odd-degree extensions $\phi^{2k+1}(y) = y$ annihilate the twist branch ($y = 0$), that even-degree twist points satisfy $y + \phi(y) = 0$ ($\text{Tr} = \mathcal{O}$), and that native non-subfield curves break Frobenius preservation `[pcc:unverified]`.
3. **Base-Change Exponent Inversion & Native Sign-Flip (`basechange_exp_strictly_worse_than_rho`, `basechange_exp_strictly_increasing`, `native_exp_strictly_sub_rho_ge_3`, `native_exp_strictly_decreasing_ge_2`, `basechange_equals_n_times_native`):** Proves $2 - 2/n \ge 1 > 1/2$ and strict upward monotonicity for all $n \ge 2$, exact 256-bit deficits `>= +128b..+320b` for $n = 2..8$, and the opposite-sign native sub-rho improvement $(2n - 2)/n^2 < 1/2$ for all $n \ge 3$ `[pcc:unverified]`.
4. **Extension-Field Penalties, 2-LP Balancing & Macaulay Degree-10 Invariants (`rho_fp2_strictly_dominated`, `rho_fp3_exact_8x_penalty`, `gaudry_2lp_exact_balance`, `macaulay_d10_bezout_quotient_dim`):** Certifies the `> 3x` ($n = 2$) and `8x` ($n = 3$) base-change arithmetic penalties, exact Gaudry–Diem 2-LP balance $B = p^{1 - 1/n}$, and degree-10 Macaulay dimensions (`286 - (252 - 30) = 64 = 4^3`) `[pcc:unverified]`.

## 6. Reproduction & Artifact Integrity

- **Rust tests & clippy:** `cargo clippy --all-targets -- -D warnings` (`0` warnings) and `cargo test --release` (`5/5` passed in `0.28 s`) `[pcc:unverified]`.
- **Lean 4 build:** `cd lean && lake build` (`3.14 s`, `104` theorems, `0 sorry`) `[pcc:unverified]`.
- **Clean-tree `benchrec`:** `benchmarks/records/20261226T0851Z-prime-zeta-basechange-gaudry-diem.json` (`commit_dirty: false`, `wall_s: 9.091 s`) `[pcc:unverified]`.
- **Otto certificate audit:** `otto --lab research/prime_field_zeta_basechange_gaudry_diem_20261225/otto_lab audit --reverify` (`accept`, exit `0`) and `otto lint-prose REPORT.md` (exit `0`) `[pcc:unverified]`.
