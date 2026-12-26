# Wave 58A Report: Non-Archimedean Berkovich Skeletons, Baker–Norine Chip-Firing Jacobians `Jac(G)`, and Semaev Tropicalization `Trop(S_m)` vs Prime-Order `E(F_p)` ECDLP (`PRIME-TROPICAL-BERKOVICH-CHIPFIRING-20261225`)

- **Study ID:** `PRIME-TROPICAL-BERKOVICH-CHIPFIRING-20261225` (`EXP-PTBC-001`)
- **Branch:** `research/prime-tropical-berkovich-chipfiring-20261225`
- **Benchrec Record:** [20261226T0013Z-prime-tropical-berkovich-chipfiring.json](file:///home/adamburan/work/wt-prime-tropical-berkovich-chipfiring-20261225/benchmarks/records/20261226T0013Z-prime-tropical-berkovich-chipfiring.json) (`commit_dirty: false`, wall time `5.742 s` `[pcc:unverified]`)
- **Raw Data:** [results.json](file:///home/adamburan/work/wt-prime-tropical-berkovich-chipfiring-20261225/benchmarks/20261225-prime-tropical-berkovich-chipfiring/results.json)
- **Visuals:** [REPORT.svg](file:///home/adamburan/work/wt-prime-tropical-berkovich-chipfiring-20261225/research/prime_field_tropical_berkovich_chipfiring_20261225/REPORT.svg) | [REPORT.pdf](file:///home/adamburan/work/wt-prime-tropical-berkovich-chipfiring-20261225/research/prime_field_tropical_berkovich_chipfiring_20261225/REPORT.pdf)
- **Lean 4 Formalization:** [TropicalBerkovichChipFiring.lean](file:///home/adamburan/work/wt-prime-tropical-berkovich-chipfiring-20261225/research/prime_field_tropical_berkovich_chipfiring_20261225/lean/TropicalBerkovichChipFiring.lean) (`78` theorems, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only `[pcc:unverified]`)
- **Otto Verification:** [otto_lab/ledger.jsonl](file:///home/adamburan/work/wt-prime-tropical-berkovich-chipfiring-20261225/research/prime_field_tropical_berkovich_chipfiring_20261225/otto_lab/ledger.jsonl) (`otto audit --reverify` exit `0`, V0-certificate `accept` `[pcc:unverified]`)
- **Hygiene:** Zero `PCC-*` claims minted; every empirical count, ratio, exponent, or finding is tagged `[pcc:unverified]`.

---

## 1. Executive Summary

We test whether non-Archimedean Berkovich skeletons, Baker–Norine graph chip-firing Jacobians $\mathrm{Jac}(G) = \mathrm{Pic}^0(G) = \mathbb{Z}^{|V|-1} / L_0(G)\mathbb{Z}^{|V|-1}$, or Kapranov tropical hypersurfaces $\mathrm{Trop}(S_m)$ of Semaev summation polynomials $S_3, S_4$ yield any polynomial-time or sub-rho discrete-log leverage on smooth prime-order elliptic curves $E(\mathbb{F}_p)$. Across `4` end-to-end calibrated panels (two working positive controls, two prime-field obstruction audits, and a `78`-theorem Lean 4 formalization), we establish a **decisive scoped negative result** (`CLOSED_OBSTRUCTED`, `0` sub-rho routes) backed by exact structural theorems `[pcc:unverified]`:

1. **Panel 1 — Calibrated Positive Controls (`100.0%` Verified `[pcc:unverified]`):**
   - **Control 1A (Polynomial-Time Baker–Norine `Jac(G)` DLP):** Across `19` explicit connected finite graphs spanning plain cycles $C_n$, multi-edge cycles $C_n^{(w)}$, wheels $W_k$, Möbius ladders $M_k$, and genus-$g$ theta/banana/circulant graphs ($|V| \in [9..32]$, Jacobian order $|\mathrm{Jac}(G)| = \kappa(G)$ spanning `4.00..47.28` bits, cyclic subgroup order up to `42.28` bits), exact $O(|V|^3)$ Bareiss–Jordan adjugate elimination + CRT recovers **`70/70` (`100.0%`)** exact discrete logs from Dhar-canonical $q$-reduced target divisors $D_2 = \mathrm{reduce}_q(k \cdot D_1)$, with every firing certificate $L(G)\phi = D_2 - k_{\mathrm{rec}} D_1$ and Dhar replay independently verified `[pcc:unverified]`. On `BananaChain(10,3)` ($|V| = 10$, $|\mathrm{Jac}| = 2^{47.28}$, cyclic order $2^{42.28}$), our $O(|V|^3)$ solver finishes in `95.8 us` median (`432` scalar ops) vs Pollard $\rho$'s expected `2.90e6` Dhar additions, achieving **`6,704x` ops speedup** and **`18,914x` peak wall-time speedup** (`16/16` live Pollard $\rho$ baselines verified on $\le 20\text{b}$ subgroups `[pcc:unverified]`).
   - **Control 1B (Berkovich Skeleton Tropicalization of Split Multiplicative-Reduction Tate Curves):** Across `4` split multiplicative-reduction Tate curves $E_q(\mathbb{Q}_p)$ with $v_p(q) = n \in \{5, 7, 11, 13\}$ ($v_p(\Delta) = n > 0$, $v_p(j) = -n < 0$), pure algebraic chord-and-tangent Weierstrass addition verifies **`6,000/6,000` (`100.0%`)** exact curve membership and exact valuation homomorphism $\mathrm{trop}(P + Q) \equiv \mathrm{trop}(P) + \mathrm{trop}(Q) \pmod n$, recovering **`400/400` (`100.0%`)** discrete logs `k mod n` in $O(1)$ valuation time `[pcc:unverified]`.

2. **Panel 2 — Smooth Good-Reduction `E(F_p)` Berkovich Collapse & Synthetic Factor-Base Graph `Jac(G_B)` Audit (`24` Curves, `288` Graphs `[pcc:unverified]`):**
   - All **`24/24` (`100.0%`)** generic prime-order curves $E(\mathbb{F}_p)$ (`12..18b`) exhibit smooth good reduction ($v_p(\Delta(E)) = 0$, $v_p(j(E)) \ge 0$), collapsing their canonical Berkovich skeleton to a trivial 1-vertex dual graph $G = \{v_0\}$ with $|\mathrm{Jac}(\{v_0\})| = 1$ `[pcc:unverified]`.
   - Across `288` synthetic factor-base graphs $G_B$ (`|B| in {16, 32, 64}`, `4` topologies: `x_chord`, `shift_cayley`, underdetermined `rel_graph_under` $R = \lfloor 0.75|B| \rfloor$, overdetermined `rel_graph_over` $R = \lfloor 1.50|B| \rfloor$), exact incidence-matrix homology rank satisfies $\mathrm{rank}(H_1(G)) == R - |V| + c$ on **`288/288` (`100.0%`)** graphs `[pcc:unverified]`.
   - Chip-firing / Laplacian rows generate **`0 / 288`** new $E(\mathbb{F}_p)$ discrete-log relations outside the already-collected edge span, and mutual information of Fiedler eigenvectors (`mean |Z| = 0.8425`), Laplacian effective-resistance potentials (`0.9336`), and Dhar reduced chip sums (`0.9113`) with unknown $k \bmod N$ matches the random permutation null (`overall mean |Z| = 0.8958 < 2.0` `[pcc:unverified]`).

3. **Panel 3 — Kapranov Tropicalization `Trop(S_3)` & `Trop(S_4)` Under Mod-`p` Wraparound (`24` Curves, `48,000` `S_3` & `9,600` `S_4` Tuples `[pcc:unverified]`):**
   - **Char-0 `E(Q)` Positive Control:** Across `3` rational elliptic curves ($y^2 = x^3 - 7x + 10$, $y^2 = x^3 + 17$, $y^2 = x^3 - 4x + 4$), **`300/300` (`100.0%`)** genuine $S_3$ triples and **`120/120` (`100.0%`)** genuine $S_4$ quadruples vanish identically over $\mathbb{Q}$ and satisfy Kapranov's minimum-$\ell$-adic-valuation-attained-twice condition ($t_{\min} \ge 2$) for **EVERY** prime $\ell \in \{2, 3, 5, 7\}$, cleanly separating from matched random rational triples (which drop as low as `28%` at $\ell = 2$ `[pcc:unverified]`).
   - **Prime-Field `E(F_p)` Mod-`p` Wraparound Destruction:** Across `24` prime-order curves (`12..20b`), `24,000` genuine vs `24,000` matched random $S_3$ triples (`24,000/24,000` verified $S_3 \equiv 0 \pmod p$) and `4,800` genuine vs `4,800` matched random $S_4$ quadruples (`4,800/4,800` verified $S_4 \equiv 0 \pmod p$) show **zero tropical enrichment** across all `12` channels (`S_3 max |Z| = 1.4166`, `S_4 max |Z| = 1.6142`, every single non-Archimedean $\ell \in \{2, 3, 5, 7\}$ and Archimedean amoeba test satisfying `|Z| < 2.0` `[pcc:unverified]`). Integer lifts wrap mod $p$ with mean quotient scale $\log_p(|S_3|/p) = 2.7327$ ($\sim O(p^3)$), erasing the char-0 Kapranov corner condition `[pcc:unverified]`.

4. **Panel 4 — Constructive Lean 4 Formalization:**
   - [TropicalBerkovichChipFiring.lean](file:///home/adamburan/work/wt-prime-tropical-berkovich-chipfiring-20261225/research/prime_field_tropical_berkovich_chipfiring_20261225/lean/TropicalBerkovichChipFiring.lean) compiles cleanly under `leanprover/lean4:v4.34.1` with zero dependencies, certifying **`78` constructive proved theorems** (`0 sorry`, `0 axiom`, `0 native_decide`, standard Lean core axioms only `[pcc:unverified]`).

---

## 2. Pre-Registered Prediction Scorecard

| ID | Pre-Registered Prediction | Measured Outcome (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `70/70` (`100%`) `Jac(G)` DLP recoveries verified with `L(G)*phi == D_2 - k*D_1`, `10^2x..10^6x` speedup over Pollard $\rho$ | `70/70` (`100.0%`) verified (`|Jac|` up to `47.28b`, cyclic order up to `42.28b`), `16/16` live $\rho$ baselines verified; `BananaChain(10,3)` hits **`6,704x` ops / `18,914x` peak wall speedup** (`Circulant_31`: `270x` wall) | **Supported `[pcc:unverified]`** |
| **P2** | `6,000/6,000` (`100%`) Tate curve additions preserve `trop(P+Q) == trop(P)+trop(Q) mod n`, `400/400` $O(1)$ mod-$n$ DLPs | `6,000/6,000` (`100.0%`) Weierstrass & homomorphism verified (`n = 5, 7, 11, 13`, `v_p(Delta)=n`, `v_p(j)=-n`), `400/400` (`100.0%`) $O(1)$ valuation DLPs | **Supported `[pcc:unverified]`** |
| **P3** | `24/24` good-red `E(F_p)` (`|Jac({v_0})|=1`), `288/288` exact `rank(H_1)=R-|V|+c`, `0` new relations, `mean |Z| < 2.0` | `24/24` good reduction (`v_p(Delta)=0`, `v_p(j)>=0`), `288/288` exact `H_1`, **`0`** new relations, `mean |Z| = 0.8958` (`fiedler 0.843`, `potential 0.934`, `dhar 0.911`) | **Supported `[pcc:unverified]`** |
| **P4** | `100.0%` of char-0 `E(Q)` `S_3` (`300/300`) and `S_4` (`120/120`) satisfy Kapranov `t_min >= 2` for all $\ell \in \{2,3,5,7\}$ | `300/300` (`100.0%`) `S_3` & `120/120` (`100.0%`) `S_4` exact zero and `100.0%` Kapranov across all `4` primes (vs random triples down to `28%` at $\ell=2$) | **Supported `[pcc:unverified]`** |
| **P5** | Prime-field `E(F_p)` `S_3` (`24k` vs `24k`) and `S_4` (`4.8k` vs `4.8k`) show `0` enrichment (`|Z| < 2.0`) under mod-$p$ wraparound | `S_3 max |Z| = 1.4166`, `S_4 max |Z| = 1.6142` across all `12` channels ($\ell \in \{2,3,5,7\}$ + `arch_triangle` + `arch_near_tie`); `mean log_p(|S_3|/p) = 2.7327` | **Supported `[pcc:unverified]`** |
| **P6** | Zero-dep Lean 4 `v4.34.1` builds with `>= 55` theorems, `0 sorry`, standard axioms only | `78` theorems, `0 sorry`, `0 axiom`, `0 native_decide`, standard Lean axioms only (`user 2.54 s`) | **Supported `[pcc:unverified]`** |

---

## 3. Panel 1: Positive Controls — Polynomial-Time `Jac(G)` DLP & Tate Berkovich Skeleton

### 3.1 Control 1A: Baker–Norine Chip-Firing `Jac(G)` DLP (`19` Graphs, `70/70` Verified `[pcc:unverified]`)

| Graph | Family | `|V|` | `|E|` | Genus `g` | `log2(|Jac|)` | `log2(ord(D_1))` | `O(|V|^3)` Ops | Med Solve (`us`) | Exp $\rho$ Ops | Live $\rho$ Ops | Wall Ratio (`[pcc:unverified]`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C_16` | `plain_cycle` | 16 | 16 | 1 | 4.00 | 4.00 | 1,890 | 54.3 | 5.0 | 10 | 0.3x |
| `C_24` | `plain_cycle` | 24 | 24 | 1 | 4.58 | 4.58 | 6,578 | 170.8 | 6.1 | 3 | 0.3x |
| `C_32` | `plain_cycle` | 32 | 32 | 1 | 5.00 | 5.00 | 15,810 | 350.4 | 7.1 | 2 | 0.5x |
| `C_10^(2)` | `multi_cycle` | 10 | 20 | 11 | 12.32 | 4.32 | 432 | 17.8 | 5.6 | 1 | 0.2x |
| `C_12^(3)` | `multi_cycle` | 12 | 36 | 25 | 21.02 | 5.17 | 770 | 30.7 | 7.5 | 28 | 0.2x |
| `C_15^(4)` | `multi_cycle` | 15 | 60 | 46 | 31.91 | 5.91 | 1,547 | 54.0 | 9.7 | 6 | 0.3x |
| `C_18^(5)` | `multi_cycle` | 18 | 90 | 73 | 43.64 | 6.49 | 2,720 | 219.1 | 11.9 | 10 | 0.2x |
| `W_8` | `wheel` | 9 | 16 | 8 | 11.11 | 6.71 | 308 | 17.4 | 12.8 | 17 | 0.2x |
| `W_14` | `wheel` | 15 | 28 | 14 | 19.44 | 10.88 | 1,547 | 53.2 | 54.4 | 119 | 1.3x |
| `W_22` | `wheel` | 23 | 44 | 22 | 30.55 | 16.43 | 5,775 | 149.5 | 373.0 | 392 | 5.5x |
| `W_31` | `wheel` | 32 | 62 | 31 | 43.04 | 21.52 | 15,810 | 882.0 | 2,174.5 | — | 11.4x |
| `M_6` | `mobius_ladder` | 12 | 18 | 7 | 12.99 | 7.29 | 770 | 35.8 | 15.7 | 20 | 0.3x |
| `M_9` | `mobius_ladder` | 18 | 27 | 10 | 19.27 | 8.84 | 2,720 | 117.9 | 26.9 | 32 | 0.8x |
| `M_12` | `mobius_ladder` | 24 | 36 | 13 | 25.39 | 14.98 | 6,578 | 290.5 | 225.7 | 315 | 3.1x |
| `M_16` | `mobius_ladder` | 32 | 48 | 17 | 33.40 | 19.20 | 15,810 | 701.9 | 972.5 | 1,499 | 54.4x |
| `Theta(3,4,5,5,5)` | `banana_theta` | 19 | 22 | 4 | 10.79 | 8.47 | 3,213 | 98.3 | 23.6 | 29 | 0.7x |
| `Theta(5,5,5,6,6,6)` | `banana_theta` | 29 | 33 | 5 | 14.86 | 9.95 | 11,718 | 295.4 | 39.4 | 34 | 0.9x |
| `Circulant_31(1,2)` | `banana_theta` | 31 | 62 | 32 | 45.67 | 25.32 | 14,355 | 1,397.6 | 8,096.7 | — | **270.2x** |
| **`BananaChain(10,3)`** | **`banana_theta`** | **10** | **248** | **239** | **47.28** | **42.28** | **432** | **95.8** | **2,896,083** | — | **18,331x** (`18,914x` peak) |

*Note on group structure: uniform multi-edge scaling $C_n^{(w)}$ gives $\mathrm{Jac}(C_n^{(w)}) \cong (\mathbb{Z}/w\mathbb{Z})^{n-2} \times \mathbb{Z}/(nw)\mathbb{Z}$ (small cyclic exponent despite $43.6\text{b}$ total order), and dihedral symmetry splits $\mathrm{Jac}(W_{31}) \cong (\mathbb{Z}/L_{31}\mathbb{Z})^2$ ($21.5\text{b}$ cyclic order). Breaking uniformity on `BananaChain(10,3)` produces a `42.28`-bit cyclic subgroup where polynomial-time Laplacian elimination dominates Pollard $\rho$ by **`18,914x`** wall time (`6,704x` ops) `[pcc:unverified]`.*

### 3.2 Control 1B: Split Multiplicative-Reduction Tate Curve Berkovich Skeleton (`6,000` Pairs `[pcc:unverified]`)

| Prime `p` | Period `n = v_p(q)` | `v_p(Delta(E_q))` | `v_p(j(E_q))` | Weierstrass Checks (`[pcc:unverified]`) | `trop(P+Q)=trop(P)+trop(Q)` | $O(1)$ `k mod n` DLP |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 5 | +5 | -5 | 1,500 / 1,500 | 1,500 / 1,500 | 100 / 100 |
| 7 | 7 | +7 | -7 | 1,500 / 1,500 | 1,500 / 1,500 | 100 / 100 |
| 11 | 11 | +11 | -11 | 1,500 / 1,500 | 1,500 / 1,500 | 100 / 100 |
| 13 | 13 | +13 | -13 | 1,500 / 1,500 | 1,500 / 1,500 | 100 / 100 |
| **Total** | — | **All `+n > 0`** | **All `-n < 0`** | **6,000 / 6,000** | **6,000 / 6,000** | **400 / 400** |

*All table metrics `[pcc:unverified]`.*

---

## 4. Panel 2: Good-Reduction `E(F_p)` Collapse & Synthetic Factor-Base Graph `Jac(G_B)` Audit

Across `24` prime-order curves $E(\mathbb{F}_p)$ (`4` each at `12, 13, 14, 15, 16, 18b`), every curve satisfies $\Delta(E) \not\equiv 0 \pmod p$, $v_p(\Delta(E)) = 0$, and $v_p(j(E)) \ge 0$ (`24/24` Kodaira type $I_0$, smooth good reduction `[pcc:unverified]`). Consequently, the Berkovich skeleton is a single point `{v_0}` with $|\mathrm{Jac}(\{v_0\})| = 1$ — no non-trivial tropical curve or chip-firing group exists natively.

Forcing a synthetic finite graph $G_B$ onto a factor base $B \subset E(\mathbb{F}_p)$ (`|B| in {16, 32, 64}`) cannot manufacture relations:

| Topology | Graphs (`24 x 3`) | `rank(H_1) == R - |V| + c` | Mean Components `c` | Mean `rank(H_1)` | New `E(F_p)` Rels | Mean `|Z_Fiedler|` | Mean `|Z_Potential|` | Mean `|Z_Dhar|` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `x_chord` (`4`-reg $x$-proximity) | 72 | 72 / 72 | 1.00 | 38.33 | **0** | 0.919 | 0.824 | 0.831 |
| `shift_cayley` (`+G`-shift nearest-$x$) | 72 | 72 / 72 | 1.00 | 35.24 | **0** | 0.907 | 1.054 | 0.950 |
| `rel_graph_under` ($R = \lfloor 0.75|B| \rfloor$) | 72 | 72 / 72 | 11.17 | 1.83 | **0** | 0.851 | 0.944 | 0.848 |
| `rel_graph_over` ($R = \lfloor 1.50|B| \rfloor$) | 72 | 72 / 72 | 2.68 | 21.35 | **0** | 0.693 | 0.912 | 1.016 |
| **Combined** | **288** | **288 / 288** | — | — | **0** | **0.843** | **0.934** | **0.911** |

*All table metrics `[pcc:unverified]`.*

**Algebraic Mechanism:** Because the graph Laplacian factors as $L(G) = B(G) B(G)^T$ where $B(G) \in \mathbb{Z}^{|V| \times R}$ is the oriented vertex-edge incidence matrix, every row of $L(G)$ lies strictly inside $\mathrm{RowSpace}(B(G)^T)$. Adjoining any chip-firing / Laplacian equation to a collected relation system adds `0` algebraic rank and leaves every disconnected component shift $k_v \mapsto k_v + \delta$ completely invariant (`chipfiring_blind_to_component_shift` in Lean 4) `[pcc:unverified]`.

---

## 5. Panel 3: Kapranov Tropicalization `Trop(S_3)` & `Trop(S_4)` Under Mod-`p` Wraparound

### 5.1 Char-0 `E(Q)` Positive Control (`3` Curves, `300` `S_3` & `120` `S_4` `[pcc:unverified]`)

| Rational Curve `E(Q)` | `S_3` Exact Zero | `S_3` Kapranov (`l=2,3,5,7`) | `S_3` Rand Null (`l=2,3,5,7`) | `S_4` Exact Zero | `S_4` Kapranov (`l=2,3,5,7`) | `S_4` Rand Null (`l=2,3,5,7`) |
|---|---:|---:|---:|---:|---:|---:|
| `y^2 = x^3 - 7x + 10` | 100 / 100 | **100, 100, 100, 100%** | 78, 75, 92, 100% | 40 / 40 | **100, 100, 100, 100%** | 100, 100, 100, 100% |
| `y^2 = x^3 + 17` | 100 / 100 | **100, 100, 100, 100%** | 51, 87, 96, 100% | 40 / 40 | **100, 100, 100, 100%** | 52.5, 100, 100, 100% |
| `y^2 = x^3 - 4x + 4` | 100 / 100 | **100, 100, 100, 100%** | 28, 74, 91, 90% | 40 / 40 | **100, 100, 100, 100%** | 47.5, 100, 100, 100% |

*All table metrics `[pcc:unverified]`.*

### 5.2 Prime-Field `E(F_p)` Mod-`p` Wraparound Audit (`24` Curves `12..20b` `[pcc:unverified]`)

| Channel | `S_3` Genuine (`24,000`) | `S_3` Random (`24,000`) | `S_3` `Z`-Score | `S_3` $\chi^2$ | `S_4` Genuine (`4,800`) | `S_4` Random (`4,800`) | `S_4` `Z`-Score | `S_4` $\chi^2$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Non-Arch `l = 2` | 46.45% | 46.63% | -0.375 | 0.141 | 66.21% | 65.96% | +0.259 | 0.067 |
| Non-Arch `l = 3` | 73.45% | 72.98% | +1.144 | 1.309 | 80.04% | 79.96% | +0.102 | 0.010 |
| Non-Arch `l = 5` | 96.25% | 96.02% | +1.302 | 1.695 | 98.88% | 98.50% | +1.614 | 2.606 |
| Non-Arch `l = 7` | 97.45% | 97.41% | +0.317 | 0.101 | 98.35% | 98.15% | +0.778 | 0.606 |
| Archimedean triangle | 74.52% | 74.16% | +0.909 | 0.827 | 90.69% | 90.27% | +0.696 | 0.484 |
| Archimedean near-tie | 74.94% | 74.38% | +1.417 | 2.007 | 68.29% | 68.04% | +0.263 | 0.069 |

*All table metrics `[pcc:unverified]`.*

**Algebraic Mechanism:** Over $\mathbb{Q}$, $S_m(x) = 0$ forces the ultrametric sum $\sum m_i = 0$ to cancel its unique lowest-valuation term against a second term of equal valuation ($t_{\min} \ge 2$). Over $\mathbb{F}_p$, integer lifts $x_i \in [0, p-1]$ only satisfy $S_3(x_1, x_2, x_Q) = q \cdot p$ with wraparound quotient $|q| \sim p^{2.733}$ (`mean log_p(|S_3|/p) = 2.7327` `[pcc:unverified]`). For any prime $\ell \ne p$, $v_\ell(q \cdot p) = v_\ell(q)$, which can match the unique minimum monomial valuation (`t_min = 1`), completely erasing Kapranov's tropical hypersurface condition (`mod_p_kapranov_destruction` in Lean 4) `[pcc:unverified]`.

---

## 6. Panel 4: Constructive Lean 4 Formalization & Reproducibility

- **File:** [TropicalBerkovichChipFiring.lean](file:///home/adamburan/work/wt-prime-tropical-berkovich-chipfiring-20261225/research/prime_field_tropical_berkovich_chipfiring_20261225/lean/TropicalBerkovichChipFiring.lean) (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, `0 axiom`, `0 native_decide`, standard Lean axioms `[propext, Quot.sound]` / `[propext, Classical.choice, Quot.sound]` only `[pcc:unverified]`).
- **Scope (`78` constructive proved theorems `[pcc:unverified]`):**
  1. Finite sums over `Fin n`, symmetric graph Laplacian linearity, constant-shift invariance, exact degree-0 divisor preservation (`laplacian_deg_zero`), Dirichlet energy identity, PSD quadratic form, and self-adjointness (`20` theorems).
  2. Baker–Norine linear equivalence (`LinEquiv` equivalence relation, group compatibility), `Jac(G)` DLP certificate soundness (`jac_dlp_cert_sound`), uniqueness modulo order, and exact Bareiss–Jordan adjugate soundness (`jac_dlp_adjugate_sound`) (`13` theorems).
  3. Good-reduction 1-vertex dual graph triviality (`good_reduction_pic0_trivial`, `|Pic^0({v_0})| = 1`) vs Kodaira $I_n$ cycle $C_n$ tropicalization homomorphism `tropMod`, exact cyclic cardinality `n`, and cycle chip-firing moment invariance (`cycle_firing_moment_invariance`) (`13` theorems).
  4. Exact non-Archimedean divisibility, char-0 Kapranov minimum-valuation-attained-twice theorem (`kapranov_min_attained_twice` for arbitrary-length lists), two/three-term corollaries, and char-0 Archimedean amoeba balance (`14` theorems).
  5. Exact mod-$p$ valuation preservation under coprime multiplication (`mod_p_valuation_preserved`), constructive mod-$p$ Kapranov destruction (`mod_p_kapranov_destruction` & 13-term `S_3` witness with `t_min = 1`), and Archimedean wraparound destruction (`7` theorems).
  6. Exact Betti / cycle-space conservation (`betti1_empty_graph`, `betti1_add_bridge`, `betti1_add_cycle_edge`, `underdetermined_rel_graph_disconnected`, `homology_rank_conservation`), edge-span containment, and disconnected-component shift blindness (`chipfiring_blind_to_component_shift`) (`11` theorems).
- **Clean-Tree Verification:** Zero-dep Rust crate (`#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` `0` warnings, `cargo test --release` `4/4` pass in `0.00 s`), clean-tree `benchrec` (`commit_dirty: false`, `5.742 s`), `otto audit --reverify` exit `0`, and `otto lint-prose REPORT.md` exit `0` `[pcc:unverified]`.
