# Same-Field Higher-Genus Bielliptic & Prym Cover Embeddings Over $\mathbb{F}_p$ vs Composite-Field GHS Weil Descent Wall (`EXP-PGHS-001`)

- **Campaign Slug:** `PRIME-WEIL-DESCENT-GHS-COVER-GENUS-GROWTH-EC-WALL-20261225`
- **Experiment ID:** `EXP-PGHS-001`
- **Branch:** `research/prime-same-field-higher-genus-prym-ghs-ec-20261225`
- **Implementation Commit:** `98f03f6ca0a4a6e409937f00e0987cbae84f6415`
- **Clean-Tree Benchmark Record:** `benchmarks/records/20261226T1517Z-prime-same-field-higher-genus-prym-ghs-ec.json` (`commit_dirty: false`, `wall_s: 3.579 s`) `[pcc:unverified]`
- **Verdict:** **SAME-FIELD COMPLEXITY-INVERSION WALL CONFIRMED** (`transfers_to_prime_field_fp = false`, `falsifier_triggered = false`) `[pcc:unverified]`

> **Epistemic Hygiene Note:** Every empirical metric, ratio, slope, count, and timing claim in this report is tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

![Summary Dashboard](REPORT.svg)

---

## 1. Executive Summary

Over composite finite fields $\mathbb{F}_{q^n}$ ($n \ge 3$), Gaudry–Hess–Smart (GHS) Weil descent embeds $E(\mathbb{F}_{q^n})$ into $\mathrm{Jac}(C_g)(\mathbb{F}_q)$ over the strictly smaller base field $\mathbb{F}_q$ ($q \approx N^{1/n}$), where Gaudry–Thériault index calculus runs in $\tilde{O}(q^{2 - 2/g}) = \tilde{O}(N^{(2 - 2/g)/n})$ and beats $O(N^{1/2})$ Pollard $\rho$ whenever $4(g - 1) < n g$.

This five-panel study directly tests whether **same-field higher-genus / Prym-type cover embeddings over a prime field $\mathbb{F}_p$ ($n = 1$)** can achieve sub-$\sqrt{p}$ smoothness or sub-$\rho$ index calculus:

1. **Panel 1 (Positive Control A — Live Exact Bielliptic Genus-2 Pullback):** Exact zero-dependency `#![forbid(unsafe_code)]` Rust monic degree-$6$ balanced Cantor arithmetic on $C_2 : Y^2 = X^6 + a X^2 + b$ achieves **`2,400/2,400` (`100.0%`)** exact injective homomorphism $\pi_1^*([k]G) == [k]\pi_1^*(G)$ and **`2,400/2,400` (`100.0%`)** exact Cantor group-law associativity across `24` prime-order curves (`12..18b`) in `90.78 ms` `[pcc:unverified]`.
2. **Panel 2 (Positive Control B — Live Small-$q$ $\mathrm{Jac}(C_3)(\mathbb{F}_q)$ Gaudry–Thériault Control):** Across `12` odd-degree genus-$3$ hyperelliptic curves over $q \in [13, 67]$ (`#Jac` spanning `11.2..18.0b`), live Gaudry–Thériault $O(q^{4/3})$ index calculus (reduced factor base + $1$-LP graph merging + exact sparse mod-$N$ Gaussian elimination) recovers **`12/12` (`100.0%`)** verified DLPs with strictly sub-$\sqrt{\#\mathrm{Jac}}$ OLS slope **`0.3290 [0.2306, 0.4274]`** (`<< 0.44 << 0.50`), beating matched `Jac(C_3)` Pollard $\rho$ (`12/12` curves, `48/48` target solves, OLS `0.5289 [0.3994, 0.6583]`) on **`12/12` curves (`5/5` upper rungs)** by up to **`3.86x`** at `q = 59` (`2.74x` at `q = 67`) `[pcc:unverified]`.
3. **Panel 3A (Same-Field $\mathbb{F}_p$ Pullback Smoothness & 1-DOF Wall):** Across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12..18b`, `28,000` cold pullback divisors + `28,000` generic $\mathrm{Jac}(C_2)$ divisors), $u(X) = X^2 - x_0$ splits over $\mathbb{F}_p$ at rate **`0.4993`** (null `0.5000`), symmetric factor-base hits match the exact 1-DOF uniform null `2B/(N-1)` with obs/exp **`1.0657`** ($B = \lceil \sqrt{p} \rceil$) and **`1.0410`** ($B = \lceil p^{1/3} \rceil$), generic $\mathrm{Jac}(C_2)$ divisors split at **`0.4983`**, and **`0/28` curves** show anomalous smoothness `[pcc:unverified]`.
4. **Panel 3B & 4 (Prime-Field $n = 1$ Complexity-Inversion Wall & E2E Head-to-Head):** `28/28` cold curves are certified prime extension degree `n = 1` (`0` proper subfields $\mathbb{F}_q \subsetneq \mathbb{F}_p$). Live same-field $\mathrm{Jac}(C_2)(\mathbb{F}_p)$ index calculus verifies **`28/28`** exact solves at OLS **`0.9935 [0.9393, 1.0476]`** (`R^2 = 0.982`), losing on **`28/28` curves** by **`127.4x` in ops (`868.3x` in field muls, `504.5x` in wall time)** at `18b` to native $E(\mathbb{F}_p)$ $W = 16$ negation Pollard $\rho$ (**`112/112`** verified, OLS `0.5817`, `18b` `S_rho = 1.747`, `608 B` RAM). Live pullback $\mathrm{Jac}(C_2)(\mathbb{F}_p)$ Pollard $\rho$ verifies **`112/112`** solves at the exact same **`OLS = 0.4976 [0.4222, 0.5731]`** exponent while paying **`6.20x` more field multiplications (`9.62x` slower wall time)** per solve at `18b` due to Cantor arithmetic overhead `[pcc:unverified]`.
5. **Panel 5 (Core Lean 4 Formalization):** `lean/SameFieldHigherGenusPrymGhsEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` (zero Mathlib, `4.23 s`) with **`266` public constructive theorems**, `0 sorry`, and standard axioms `[propext, Quot.sound]` only, certifying the exact same-field GT inversion for all $g \ge 2$, the composite crossover $(g - 2)^2 > 0 \iff g \ge 3$ and $4(g - 1) < n g$, the generic-IC bound $W^{g+1} \ge p^{2g}$, prime-field $n = 1$ subfield non-existence, the 1-DOF pullback wall $2W \ge N$, and concrete `secp256k1` bit-security gaps (`+128b` at $g=2$, `+213b` at $g=3$, `+256b` at $g=4$) `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Exact Bielliptic Genus-2 Pullback

For every prime-order short-Weierstrass curve $E_1(\mathbb{F}_p) : y^2 = x^3 + a x + b$, the bielliptic cover $C_2 : Y^2 = X^6 + a X^2 + b$ is smooth of genus $2$ with two $\mathbb{F}_p$-rational points at infinity $\infty_\pm$ ($D_\infty = [\infty_+] + [\infty_-]$). Every divisor class in $\mathrm{Jac}(C_2)(\mathbb{F}_p)$ is uniquely represented as $D(u, v, n)$ with $\deg u \le 2$, $\deg v < \deg u$, $u \mid F - v^2$, and $0 \le n \le 2 - \deg u$, and the pullback $\pi_1^*(x_0, y_0) = D(X^2 - x_0, y_0, 0)$ is an exact injective group homomorphism.

| Metric | Observed | Expected / Target | Status |
|---|---:|---:|---|
| Prime-order curves tested (`12..18b`, `6`/rung) | `24` `[pcc:unverified]` | `24` | PASS |
| Exact homomorphism $\pi_1^*([k]G) == [k]\pi_1^*(G)$ | `2,400 / 2,400` (`100.0%`) `[pcc:unverified]` | `2,400 / 2,400` | PASS |
| Injectivity & reduced-form validity checks | `2,400 / 2,400` (`100.0%`) `[pcc:unverified]` | `2,400 / 2,400` | PASS |
| Full-$\mathrm{Jac}(C_2)$ Cantor associativity triples | `2,400 / 2,400` (`100.0%`) `[pcc:unverified]` | `2,400 / 2,400` | PASS |
| Panel 1 wall time | `90.78 ms` `[pcc:unverified]` | `< 2,000 ms` | PASS |

---

## 3. Panel 2 — Positive Control B: Live Small-$q$ $\mathrm{Jac}(C_3)(\mathbb{F}_q)$ Gaudry–Thériault Index Calculus

When the base field $q$ is small relative to the group order ($N \approx \#\mathrm{Jac}(C_3)(\mathbb{F}_q) \approx q^3$, mimicking $n = 3$ GHS descent), Gaudry–Thériault with a reduced factor base $B \approx 1.25 q^{2/3}$, $1$-large-prime graph merging, and exact sparse modular elimination beats $\sqrt{N}$ decisively on every curve:

| $q$ | $\#\mathrm{Jac}(C_3)(\mathbb{F}_q)$ | Bits | Subgroup $N$ | $B / M_{\text{full}}$ | Smooth + 1-LP | GT Cantor Ops | GT LA Ops | GT Total GAE | Rho Mean Ops | Rho / GT Ratio `[pcc:unverified]` | Check |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 13 | 2,411 | 11.24 | 2,411 | 5 / 7 | 6 + 3 | 51 | 16 | 51.53 | 62.25 | `1.21x` `[pcc:unverified]` | GT+Rho |
| 17 | 3,929 | 11.94 | 3,929 | 4 / 6 | 3 + 5 | 87 | 35 | 88.17 | 97.50 | `1.11x` `[pcc:unverified]` | GT+Rho |
| 19 | 7,817 | 12.93 | 7,817 | 9 / 11 | 9 + 4 | 60 | 91 | 63.03 | 147.25 | `2.34x` `[pcc:unverified]` | GT+Rho |
| 23 | 16,097 | 13.98 | 16,097 | 11 / 14 | 9 + 6 | 81 | 105 | 84.50 | 132.50 | `1.57x` `[pcc:unverified]` | GT+Rho |
| 29 | 19,813 | 14.27 | 19,813 | 10 / 12 | 11 + 3 | 113 | 112 | 116.73 | 148.25 | `1.27x` `[pcc:unverified]` | GT+Rho |
| 31 | 34,471 | 15.07 | 34,471 | 13 / 17 | 13 + 4 | 102 | 142 | 106.73 | 282.50 | `2.65x` `[pcc:unverified]` | GT+Rho |
| 37 | 58,066 | 15.83 | 29,033 | 14 / 21 | 13 + 5 | 111 | 105 | 114.50 | 285.50 | `2.49x` `[pcc:unverified]` | GT+Rho |
| 41 | 83,794 | 16.36 | 41,897 | 15 / 24 | 9 + 10 | 164 | 323 | 174.77 | 185.00 | `1.06x` `[pcc:unverified]` | GT+Rho |
| 43 | 77,029 | 16.23 | 77,029 | 16 / 21 | 15 + 5 | 148 | 181 | 154.03 | 509.75 | `3.31x` `[pcc:unverified]` | GT+Rho |
| 53 | 158,009 | 17.27 | 158,009 | 18 / 28 | 14 + 8 | 280 | 230 | 287.67 | 417.25 | `1.45x` `[pcc:unverified]` | GT+Rho |
| 59 | 233,578 | 17.83 | 116,789 | 19 / 32 | 12 + 11 | 176 | 339 | 187.30 | 723.25 | `3.86x` `[pcc:unverified]` | GT+Rho |
| 67 | 266,947 | 18.03 | 266,947 | 21 / 29 | 13 + 12 | 299 | 393 | 312.10 | 856.50 | `2.74x` `[pcc:unverified]` | GT+Rho |

- **OLS Scaling (GT Total GAE vs $\log_2(\#\mathrm{Jac})$):** **`0.3290 [0.2306, 0.4274]`** ($R^2 = 0.847$, strictly `< 0.44 << 0.50`; GT Cantor ops only: `0.3226 [0.2206, 0.4246]`) `[pcc:unverified]`.
- **OLS Scaling (Matched `Jac(C_3)` Pollard $\rho$ vs $\log_2(N)$):** **`0.5289 [0.3994, 0.6583]`** ($R^2 = 0.892$) `[pcc:unverified]`.
- **Wins:** Gaudry–Thériault strictly beats matched `Jac(C_3)` Pollard $\rho$ on **`12/12` (`100.0%`)** curves (`5/5` upper rungs $q \ge 41$) `[pcc:unverified]`.

---

## 4. Panel 3A & 3B — Same-Field $\mathbb{F}_p$ Smoothness, $n = 1$ Subfield, & Complexity-Inversion Wall

### 4.1 Smoothness & Splitting Audit (`28` Cold Prime-Order Curves, `56,000` Total Divisor Probes)

| Probe Family | Total Probes | Observed | Null Expected | Obs / Exp | Anomalous Curves |
|---|---:|---:|---:|---:|---:|
| Pullback $u(X) = X^2 - x_0$ $\mathbb{F}_p$-splits | `28,000` | `13,981` (`0.4993`) `[pcc:unverified]` | `14,000` (`0.5000`) | `0.9986` `[pcc:unverified]` | `0 / 28` |
| Pullback symmetric FB hits ($B = \lceil \sqrt{p} \rceil$) | `28,000` | `516` `[pcc:unverified]` | `484.20` `[pcc:unverified]` | `1.0657` `[pcc:unverified]` | `0 / 28` |
| Pullback symmetric FB hits ($B = \lceil p^{1/3} \rceil$) | `28,000` | `116` `[pcc:unverified]` | `111.43` `[pcc:unverified]` | `1.0410` `[pcc:unverified]` | `0 / 28` |
| Generic $\mathrm{Jac}(C_2)(\mathbb{F}_p)$ $\mathbb{F}_p$-splits | `28,000` | `13,953` (`0.4983`) `[pcc:unverified]` | `14,000` (`0.5000`) | `0.9966` `[pcc:unverified]` | `0 / 28` |
| Generic $\mathrm{Jac}(C_2)(\mathbb{F}_p)$ FB hits ($B = \lceil \sqrt{p} \rceil$) | `28,000` | `18` `[pcc:unverified]` | `24.27` `[pcc:unverified]` | `0.7417` `[pcc:unverified]` | `0 / 28` |

Every pullback divisor $\pi_1^*(x_0, y_0) = \langle X^2 - x_0, y_0, 0 \rangle$ has only **one degree of freedom** ($x_0 \in \mathbb{F}_p$): hitting a symmetric factor base of size $B$ occurs with rate $2B / (N - 1)$, so harvesting $B + 1$ relations requires $(B + 1) / (2B / (N - 1)) \approx N / 2 = \Theta(p^{1.00})$ Cantor operations regardless of $B$. Generic $\mathrm{Jac}(C_2)(\mathbb{F}_p)$ divisors have 2 degrees of freedom, which lowers the hit rate quadratically to $\frac{1}{2}(B/p)^2$ and drives generic IC to $\Omega(p^{4/3})$ (or $\Omega(p^{1.00})$ with Thériault large primes).

### 4.2 Prime-Field $n = 1$ No-Subfield & Higher-Genus Complexity Inversion

- **Prime-field extension degree:** **`28/28` (`100.0%`)** cold curves have prime $p$ with $n = [\mathbb{F}_p : \mathbb{F}_p] = 1$ and **`0` proper subfields** $\mathbb{F}_q \subsetneq \mathbb{F}_p$, blocking GHS Weil descent unconditionally `[pcc:unverified]`.
- **Complexity inversion:** Fixing base field $q = p \approx N$ while raising genus $g \ge 2$ inflates $\#\mathrm{Jac}(C_g)(\mathbb{F}_p) \approx p^g$ and turns Gaudry–Thériault $O(q^{2 - 2/g})$ into $O(p^{2 - 2/g})$:
  - **`secp256k1` (`256b`, Pollard $\rho$ = `128b`):** same-field GT requires `256b` at $g = 2$ (`+128b` worse), `341b` at $g = 3$ (`+213b` worse), and `384b` at $g = 4$ (`+256b` worse); generic $B$-FB + sparse-LA IC requires `341b` already at $g = 2$ (`+213b` worse) `[pcc:unverified]`.

---

## 5. Panel 4 — E2E Head-to-Head Benchmarks (`28` Cold Curves, `12..18b`)

| Rung | Native Rho Ops (`S`) | Native Rho fmuls | Pullback Rho Ops | Pullback Rho fmuls (`vs Nat`) | Same-Field IC Ops (`vs Nat`) | Same-Field IC fmuls (`vs Nat`) |
|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `68.2` (`1.211`) | `750` | `89.4` | `6,707` (`8.94x`) | `1,706` (`25.0x`) | `127,982` (`170.6x`) `[pcc:unverified]` |
| `14b` | `172.1` (`1.579`) | `1,893` | `151.6` | `11,371` (`6.01x`) | `5,944` (`34.5x`) | `445,789` (`235.5x`) `[pcc:unverified]` |
| `16b` | `344.9` (`1.566`) | `3,794` | `267.2` | `20,038` (`5.28x`) | `23,591` (`68.4x`) | `1,769,357` (`466.4x`) `[pcc:unverified]` |
| `18b` | `758.8` (`1.747`) | `8,347` | `689.9` | `51,739` (`6.20x`) | `96,636` (`127.4x`) | `7,247,732` (`868.3x`) `[pcc:unverified]` |

| Solver | Checked Solves `[pcc:unverified]` | OLS Slope (`log2 ops` vs `log2 N`) | 95% CI | $R^2$ | 18b Wall Time | RAM |
|---|---:|---:|---:|---:|---:|---:|
| **Native $E(\mathbb{F}_p)$ $W = 16$ Negation Pollard $\rho$** | `112 / 112` `[pcc:unverified]` | `0.5817` `[pcc:unverified]` | `[0.5325, 0.6310]` | `0.957` | `174.0 us` `[pcc:unverified]` | `608 B` (`O(1)`) |
| **Pullback $\mathrm{Jac}(C_2)(\mathbb{F}_p)$ $W = 16$ Pollard $\rho$** | `112 / 112` `[pcc:unverified]` | `0.4976` `[pcc:unverified]` | `[0.4222, 0.5731]` | `0.875` | `1,673.9 us` (`9.62x`) `[pcc:unverified]` | `O(1)` |
| **Same-Field $\mathrm{Jac}(C_2)(\mathbb{F}_p)$ Index Calculus** | `28 / 28` `[pcc:unverified]` | `0.9935` `[pcc:unverified]` | `[0.9393, 1.0476]` | `0.982` | `87,795.4 us` (`504.5x`) `[pcc:unverified]` | `O(p^{1/3})` |
| **Small-$q$ $\mathrm{Jac}(C_3)(\mathbb{F}_q)$ GT Control (Panel 2)** | `12 / 12` `[pcc:unverified]` | `0.3290` (`log2 #Jac`) `[pcc:unverified]` | `[0.2306, 0.4274]` | `0.847` | `2.74x` faster than rho at `q=67` `[pcc:unverified]` | `O(q^{2/3})` |

Same-field $\mathrm{Jac}(C_2)(\mathbb{F}_p)$ index calculus loses strictly to native $W = 16$ Pollard $\rho$ on **`28/28` (`100.0%`)** cold prime-order curves `[pcc:unverified]`.

---

## 6. Panel 5 — Zero-Dependency Core Lean 4 Formalization

- **File:** [SameFieldHigherGenusPrymGhsEcWall.lean](lean/SameFieldHigherGenusPrymGhsEcWall.lean)
- **Toolchain:** `leanprover/lean4:v4.34.1` (zero external dependencies, zero Mathlib)
- **Build Result:** `lake build` succeeded in `4.23 s` with **`266` public constructive theorems**, **`0` sorry**, **`0` warnings**, and standard axioms **`[propext, Quot.sound]`** only `[pcc:unverified]`.
- **Key certified theorems:**
  - `same_field_gt_always_beats_rho_false`: $\forall p \ge 2, g \ge 2,\; p^{2(2g-2)} > p^g$ (same-field GT strictly worse than Pollard $\rho$ for every genus $g \ge 2$).
  - `composite_field_gt_crossover_iff` & `general_ng_threshold_n1_impossible`: when $N = q^g$, GT beats $\rho$ iff $(g - 2)^2 > 0 \iff g \ge 3$; for general $(n, g)$, $4(g - 1) < n g$ requires $n \ge 3$ and is impossible at $n = 1, 2$ for every $g \ge 2$.
  - `same_field_generic_ic_power_bound` & `same_field_theriault_1lp_power_bound`: generic $B$-FB + sparse-LA satisfies $W^{g+1} \ge p^{2g}$ ($W \ge p^{2g/(g+1)} \ge p^{4/3} \gg p^{1/2}$) and 1-LP Thériault satisfies $W^g \ge p^{2g-2}$ ($W \ge p^{2-2/g} \ge p^1 \gg p^{1/2}$).
  - `prime_field_no_proper_subfield`: for prime $p$, $q^n = p$ ($q \ge 2, n \ge 1$) implies $n = 1 \land q = p$.
  - `bielliptic_pullback_1dof_relation_bound` & `bielliptic_bsgs_amgm_wall`: 1-DOF pullback relation harvest forces $2W \ge N$ independent of $B$, and birthday collision / BSGS obeys $(B + M)^2 \ge 4N$.
  - `master_secp256k1_same_field_certification`: concrete `secp256k1` bit-security lower bounds (`256b`, `341b`, `384b` vs `128b` $\rho$).

---

## 7. Artifact & Reproducibility Index

- Preregistration: [PROTOCOL.md](PROTOCOL.md), [PREDICTIONS.md](PREDICTIONS.md), [SEEDS.json](SEEDS.json), [EXP-PGHS-001.yaml](EXP-PGHS-001.yaml)
- Zero-dep Rust implementation: [Cargo.toml](native/Cargo.toml), [main.rs](native/src/main.rs), [cantor_g2.rs](native/src/cantor_g2.rs), [cantor_g3.rs](native/src/cantor_g3.rs), [ec.rs](native/src/ec.rs), [fp.rs](native/src/fp.rs)
- Core Lean 4 formalization: [SameFieldHigherGenusPrymGhsEcWall.lean](lean/SameFieldHigherGenusPrymGhsEcWall.lean)
- Raw measurements & visuals: [results.json](results/results.json), [REPORT.svg](REPORT.svg), [REPORT.pdf](REPORT.pdf), [render_report.py](render_report.py)
- Otto audit lab: [otto_lab/verify.py](otto_lab/verify.py), [otto_lab/ledger.jsonl](otto_lab/ledger.jsonl)
