# Wave 48B Report: Prime-Field `E(F_p)` Elliptic Yang–Baxter / Baxter `T-Q` (`IDEA-102`), Forman Discrete Morse Collapsing (`IDEA-073`), and Garland HDX / Miller-Coboundary Expansion (`IDEA-164`)

- **Study ID:** `PRIME-YANG-BAXTER-MORSE-HDX-20261225`
- **Verdict:** **`CLOSED_OBSTRUCTED`** — all three untouched prime-field `E(F_p)` mechanisms are algebraically exact, pass every positive and null calibration check, and exhibit structural obstructions preserving the `Omega(sqrt(N))` generic ECDLP barrier (`falsifier_triggered = false`, total sweep wall time `0.685 s`, clean-tree `benchrec` wall time `0.700 s`) `[pcc:unverified]`.
- **Formalization & Audit:** `43` kernel-checked zero-dependency Lean 4 theorems (`0 sorry`, standard axioms only) in `lean/YangBaxterMorseHdx.lean`; Otto ledger `accept` (`score 1000`, `4` entries, `otto audit --reverify` exit `0`, head `sha256:69e5686dc59dbe020cc3898f012044edd1bea05fda7248d21d9802463a14315a`) `[pcc:unverified]`.
- **Scope:** Public synthetic prime-order `E(F_p)` and Jacobi-intersection `E_k(F_p)[N]` curves (`7..18b`). No claims on real cryptographic curves (`ECCp-131`, `P-256`, `secp256k1`). All empirical numbers carry `[pcc:unverified]`.

---

## 1. Executive Summary

| Panel | Mechanism | Exact Algebraic Verification | Positive Control | Main-Ladder Obstruction vs Null / Matched `W=16` Rho | Verdict |
|---|---|---|---|---|---|
| **Panel 1** | Elliptic Yang–Baxter `R(u)` & Baxter `T-Q` (`IDEA-102`) | `2,250/2,250` (`100%`) exact `8x8` `F_p` YBE; `576/576` `[T_L(u), T_L(v)] = 0` (`L in {2,3,4,5}`); `9/9` nullity-`1` `T-Q` solutions (`0` residuals) `[pcc:unverified]` | `70/70` (`100%`) small-`N` (`N in {13,19,29,31}`) `k` recovery `[pcc:unverified]` | Exact shift-`S_P` Krylov dim `>= N - 1` (`min_ratio = 0.9924`); `Krylov_Q / Rho` rises monotonically `4.28x` (`10b`) to `56.67x` (`18b`) `[pcc:unverified]` | **Obstructed** (`Theta(N)` module) `[pcc:unverified]` |
| **Panel 2** | Forman Discrete Morse Collapsing of `3`-Uniform Semaev Complex (`IDEA-073`) | `4/4` exact Euler invariance (`c0 - c1 + c2 = f0 - f1 + f2`), `4/4` acyclic gradients, `2/2` exact `Z/NZ` homology (`c_k == beta_k`), `2/2` e2e ECDLP recovery `[pcc:unverified]` | `4/4` planted chordal cones collapse `99.83%..99.98%` to `(c0,c1,c2) = (1,0,0)` `[pcc:unverified]` | `E(F_p)` is **anti-collapsing** vs random `3`-hypergraphs (`Z in [-4.10, -1.26]`, half as many shared `1`-faces); Forman critical-`2` rank `= 0` vs full rank `104, 208`; collection loses `49.8x` (`12b`) to `381.4x` (`18b`) vs rho `[pcc:unverified]` | **Obstructed** (anti-collapsing + `Omega(N)` floor) `[pcc:unverified]` |
| **Panel 3** | Garland HDX Links `Lk(v)` & Miller-Coboundary `delta^1` (`IDEA-164`) | `2,740/2,740` (`100%`) Miller chord-line collinearity; `2,740/2,740` (`100%`) `delta^1(delta^0 k) = 0 mod N`; `0` Miller-weighted `delta^1_M` rank gap `[pcc:unverified]` | `4/4` planted `2`-cluster non-expanders flagged (`lambda_2 = 0.936..0.953`, `h_0 = 0.033..0.046`) `[pcc:unverified]` | `1,554/1,554` (`100%`) active vertices have `Delta(Lk(v)) <= 2`; `0/1,522` non-trivial links pass Garland `lambda_2 < 0.5` (`min lambda_2 = 1.0000`); `1`-skeleton matches null (`max|Z| = 1.63` for `lambda_2`, `1.42` for `h_0`) `[pcc:unverified]` | **Obstructed** (degree-`2` link barrier + null parity) `[pcc:unverified]` |

---

## 2. Panel 1 — Elliptic Yang–Baxter `R(u)` & Baxter `T-Q` (`IDEA-102`)

On the Jacobi-intersection elliptic curve $E_k(\mathbb{F}_p): s^2 + c^2 = 1,\; k^2 s^2 + d^2 = 1$ with $p \equiv 3 \pmod 4$, $-1$ is a quadratic non-residue so $E_k(\mathbb{F}_p)$ has zero points at infinity over $\mathbb{F}_p$ and the affine addition law on the prime-order subgroup $G = E_k(\mathbb{F}_p)[N]$ ($\#E_k(\mathbb{F}_p) = 8 N$) is completely exception-free. The exact `4 x 4` Baxter 8-vertex matrix $R(u)$ with weights $a(u) = \mathrm{sn}(u+\eta)$, $b(u) = \mathrm{sn}(u)$, $c(u) = \mathrm{sn}(\eta)$, $d(u) = k\,\mathrm{sn}(\eta)\,\mathrm{sn}(u)\,\mathrm{sn}(u+\eta)$ satisfies exact $8 \times 8$ $\mathbb{F}_p$ Yang–Baxter equality on `2,250 / 2,250` (`100%`) tested curve-point triples and exact periodic spin-chain transfer-matrix commutativity $[T_L(u), T_L(v)] = 0$ on `576 / 576` (`100%`) pairs across $L \in \{2, 3, 4, 5\}$ `[pcc:unverified]`.

For $L = 2$, the Bell-0 state $|00\rangle + |11\rangle$ is an exact simultaneous eigenvector of $T_2(u)$ with eigenvalue $\Lambda_0(u) = a(u)^2 + b(u)^2 + 2 c(u) d(u)$, and the Baxter $T$-$Q$ difference equation $\Lambda_0([m]P)\,Q_m = a([m]P)^2\,Q_{m-1} + b([m]P)^2\,Q_{m+1}$ decouples at $m = 0$ ($b(0) = 0$) to yield a unique (nullity `1`, rank `N - 1`) exact $\mathbb{F}_p$-eigenfunction $Q([m]P)$ with `0` nonzero residuals across all `9/9` curves `[pcc:unverified]`. On the `4` small positive controls (`N in {13, 19, 29, 31}`), the `N`-point `T-Q` eigensystem recovers `70 / 70` (`100%`) planted targets `[pcc:unverified]`. However, across all `5` main-ladder curves (`10..18b`, including split-cyclotomic `yb-10b` with `ord_N(p) = 65 < 130` via exact Berlekamp–Massey and primitive-root `12..18b` cross-checked by BM/$\Phi_N$ parity on `12b, 14b`), the exact shift-$S_P$ Krylov subspace dimension of $Q$, $\Lambda_0$, and $\mathrm{Tr}(T_L)$ stays locked at `N` (even $L$ / $Q, \Lambda_0$) or `N - 1` (odd $L$ / $\mathrm{sn}$), losing monotonically as $\Theta(\sqrt{N})$ to matched `W = 16` cycle-free Pollard rho `[pcc:unverified]`:

| Curve | `bits` | `p` | `N` (prime) | `ord_N(p)` | Exact YBE | `[T_L, T_L]=0` | `Krylov(Q)` | `Krylov(Tr T_2..5)` | `W=16` Rho Mean Ops | `Krylov(Q) / Rho` |
|---|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|
| `pos-N13` | 7 | 107 | 13 | 3 | `250/250` | `64/64` | 13 | `(13, 12, 13, 12)` | 12.0 | `1.08x` |
| `pos-N19` | 8 | 163 | 19 | 3 | `250/250` | `64/64` | 19 | `(19, 18, 19, 18)` | 12.6 | `1.51x` |
| `pos-N29` | 8 | 251 | 29 | 28 | `250/250` | `64/64` | 29 | `(29, 28, 29, 28)` | 17.6 | `1.65x` |
| `pos-N31` | 8 | 227 | 31 | 15 | `250/250` | `64/64` | 31 | `(31, 30, 31, 30)` | 15.9 | `1.95x` |
| `yb-10b` | 10 | 1,019 | 131 | 65 | `250/250` | `64/64` | 131 | `(131, 130, 131, 130)` | 30.6 | `4.28x` |
| `yb-12b` | 12 | 4,099 | 509 | 508 | `250/250` | `64/64` | 509 | `(509, 508, 509, 508)` | 61.5 | `8.28x` |
| `yb-14b` | 14 | 16,411 | 2,039 | 2,038 | `250/250` | `64/64` | 2,039 | `(2039, 2038, 2039, 2038)` | 161.0 | `12.66x` |
| `yb-16b` | 16 | 65,539 | 8,167 | 8,166 | `250/250` | `64/64` | 8,167 | `(8167, 8166, 8167, 8166)` | 230.6 | `35.41x` |
| `yb-18b` | 18 | 262,147 | 32,687 | 32,686 | `250/250` | `64/64` | 32,687 | `(32687, 32686, 32687, 32686)` | 576.8 | `56.67x` |

All table entries are `[pcc:unverified]`.

---

## 3. Panel 2 — Forman Discrete Morse Collapsing of `3`-Uniform Semaev Complexes (`IDEA-073`)

On `4` prime-order Weierstrass curves $E(\mathbb{F}_p)$ (`12b..18b`) with canonical small-$x$ factor bases $|F| = B \approx 1.63\sqrt{N}$ plus planted target $Q = [k^*]G$, our exact Forman discrete Morse acyclic matching satisfies Euler-characteristic invariance $c_0 - c_1 + c_2 = f_0 - f_1 + f_2$ and gradient acyclicity on `100%` of true, random-null, and chordal-control complexes `[pcc:unverified]`. On `ec-12b` and `ec-14b`, our Morse matching achieves **exact perfection** (`c_k == beta_k` identically over $\mathbb{Z}/N\mathbb{Z}$: `(1, 265, 0)` and `(1, 475, 0)`), and the planted contractible chordal cones collapse `99.83%..99.98%` of simplices down to `(c_0, c_1, c_2) = (1, 0, 0)` `[pcc:unverified]`.

Two sharp structural obstructions kill `IDEA-073` as an ECDLP solver `[pcc:unverified]`:
1. **Abelian anti-collapsing shift (`Z < 0` on `4/4` curves):** Because an $x$-distinct elliptic-curve factor base allows each pair $\{P_i, P_j\}$ to complete at most two signed `3`-point relations ($\pm(P_i + P_j)$ and $\pm(P_i - P_j)$), conditioned on one relation occurring only ONE remaining group-law slot can hit $F$ (probability $\approx 2 B / N$), half the conditional shared-edge rate of a density-matched Erdős–Rényi `3`-hypergraph ($\approx 4 B / N$). Consequently $K(F)$ has roughly half as many shared `1`-faces (`11..15` vs `23..31`), strictly MORE critical `1`-cycles $c_1$, and strictly LOWER Forman collapse ratio than random `3`-hypergraphs (`Z in [-4.10, -1.26]`, moving strictly *away* from chordal collapsibility) `[pcc:unverified]`.
2. **Algebraic rank destruction & `Omega(N)` collection floor:** Collapsing free `1`-faces eliminates every `2`-simplex (`c_2 = 0`), collapsing the `GF(N)` group-relation rank from full rank (`104, 208` with `2/2` exact end-to-end ECDLP recovery) down to `0`, whereas vertex-singleton `2`-core `col_G` pruning preserves the `2`-core relation rank (`101, 200`). Even before linear algebra, enumerating `O(B^2)` pair sums costs `10,920` to `693,056` group ops, losing `49.8x` (`12b`) to `381.4x` (`18b`) against matched `W = 16` Pollard rho `[pcc:unverified]`:

| Curve | `N` | `B` | `(f_0, f_1, f_2)` | `(c_0, c_1, c_2)` | `E(F_p)` Collapse | Null Collapse (`16x`) | `Z` | Chordal Ctrl | `GF(N)` Rank (Full / `2`-Core / Crit-`2`) | Collect Ops / Rho |
|---|---:|---:|---|---|---:|---:|---:|---:|---|---:|
| `ec-12b` | 4,049 | 104 | `(105, 560, 191)` | `(1, 265, 0)` | `0.6893` | `0.7016 ± 0.0030` | `-4.10` | `0.9983` | `104 / 101 / 0` (e2e OK) | `49.8x` |
| `ec-14b` | 16,361 | 208 | `(209, 1030, 347)` | `(1, 475, 0)` | `0.6999` | `0.7035 ± 0.0029` | `-1.26` | `0.9991` | `208 / 200 / 0` (e2e OK) | `115.8x` |
| `ec-16b` | 65,761 | 416 | `(417, 2196, 737)` | `(4, 1046, 0)` | `0.6866` | `0.6893 ± 0.0011` | `-2.57` | `0.9996` | `— / — / 0` | `227.2x` |
| `ec-18b` | 261,439 | 832 | `(833, 4384, 1465)` | `(9, 2095, 0)` | `0.6851` | `0.6878 ± 0.0009` | `-2.83` | `0.9998` | `— / — / 0` | `381.4x` |

All table entries are `[pcc:unverified]`.

---

## 4. Panel 3 — Garland HDX Vertex-Link Expansion & Miller-Coboundary Audit (`IDEA-164`)

The same abelian uniqueness law creates a universal **degree-2 link obstruction**: for every fixed $P_v \in F$ and every $P_u \in F$, an edge $\{P_u, P_w\}$ enters the vertex link $\mathrm{Lk}(P_v)$ iff $\pm P_u \pm P_w = P_v$, restricting $P_w$ to at most TWO $x$-distinct neighbors $\{\pm(P_u + P_v), \pm(P_u - P_v)\}$. Across all `1,554 / 1,554` (`100%`) active vertices on `12..18b`, we measure $\Delta(\mathrm{Lk}(v)) \le 2$, and across all `1,522 / 1,522` non-trivial links ($|V(\mathrm{Lk}(v))| \ge 4$), **zero** vertices satisfy Garland's $\lambda_2(\mathrm{Lk}(v)) < 0.5$ local-to-global HDX condition (`min lambda_2 = 1.0000` on every curve) `[pcc:unverified]`.

Meanwhile, the global `1`-skeleton $K^{(1)}(F)$ exhibits normal random-hypergraph expansion matching `16x` density-matched nulls within `|Z| <= 1.63` (`lambda_2`) and `|Z| <= 1.42` (`h_0`), while our spectral detector cleanly flags `4/4` planted `2`-cluster non-expander controls (`lambda_2 = 0.936..0.953`, `h_0 = 0.033..0.046`) `[pcc:unverified]`. Exact Miller chord-line collinearity $\ell_{P_i, P_j}(R) = \ell_{P_j, P_k}(R) = \ell_{P_k, P_i}(R)$ and discrete-log `1`-cocycle exactness $\delta^1(\delta^0 k) \equiv 0 \pmod N$ hold on `2,740 / 2,740` (`100%`) relations, and the Miller-ratio-weighted `2`-coboundary operator $\delta^1_M : C^1(K, \mathbb{F}_p) \to C^2(K, \mathbb{F}_p)$ exhibits full rank (`191 / 191` at `12b`, `347 / 347` at `14b`, exact `0` rank gap vs unweighted $\delta^1$ and random $\mathbb{F}_p^*$-weighted nulls) `[pcc:unverified]`:

| Curve | Active / `deg<=2` Links | Garland HDX Pass (`|V|>=4`) | `1`-Skel `lambda_2` (`Z`) | `1`-Skel `h_0` (`Z`) | Planted `2`-Cluster (`lambda_2`, `h_0`) | Miller Collinear & `delta^1 o delta^0` | `delta^1_M` Rank vs Null |
|---|---:|---:|---|---|---|---:|---|
| `ec-12b` | `105 / 105` | `0 / 102` | `0.5918` (`-0.37`) | `0.3345` (`+1.42`) | `0.9464, 0.0398` (flagged) | `191 / 191` (`100%`) | `191` vs `191.0` (`gap 0`) |
| `ec-14b` | `209 / 209` | `0 / 201` | `0.6277` (`-0.80`) | `0.3045` (`+0.34`) | `0.9362, 0.0457` (flagged) | `347 / 347` (`100%`) | `347` vs `347.0` (`gap 0`) |
| `ec-16b` | `414 / 414` | `0 / 403` | `0.6146` (`-1.63`) | `0.2907` (`-0.31`) | `0.9529, 0.0329` (flagged) | `737 / 737` (`100%`) | — |
| `ec-18b` | `826 / 826` | `0 / 816` | `0.6293` (`-0.67`) | `0.3049` (`+0.52`) | `0.9457, 0.0378` (flagged) | `1465 / 1465` (`100%`) | — |

All table entries are `[pcc:unverified]`.

---

## 5. Panel 4 — Core Lean 4 Formalization (`lean/YangBaxterMorseHdx.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` clean with `0` warnings, `0 sorry`, standard axioms `[propext, Quot.sound]` only) proves `43` constructive/algebraic theorems across all three mechanisms `[pcc:unverified]`:
- **Part I (Theorems 1–20, `IDEA-102`):** Yang–Baxter braid symmetry, intertwining transfer-matrix commutativity, cyclic shift periodicity `shiftPow_N_eq_id` (`S_P^N = id`), exact characterization `S_P f = f <-> IsConst f`, irreducible cyclotomic Krylov lower bounds `krylov_dim_lower_bound_of_nonconst` (`>= N - 1`) and `krylov_dim_eq_N_of_nonzero_sum` (`= N`), and `baxter_tq_recurrence_unique`.
- **Part II (Theorems 21–34, `IDEA-073`):** Exact Forman Euler-characteristic invariance `forman_euler_invariance` (`c0 - c1 + c2 = f0 - f1 + f2`), elementary `2-1` and `1-0` collapse invariance, Euler–Poincaré identity, weak and strong Morse inequalities (`c_k >= beta_k`, `c1 - c0 >= beta1 - beta0`), exact contractible cone control `coneCompleteMatching`, relation-rank ceiling `forman_c2_le_f2`, and anti-collapsing cycle monotonicity `more_distinct_edges_more_critical_cycles`.
- **Part III (Theorems 35–42 + helper, `IDEA-164`):** Exact coboundary identity `delta1_comp_delta0` (`delta^1 o delta^0 = 0`) and modular form `delta1_comp_delta0_mod`, Miller collinearity triviality `miller_collinear_trivial_cocycle`, abelian group-law degree-`2` link obstruction `abelian_link_degree_at_most_two` and `x_distinct_at_most_two_link_neighbors`, and pair-enumeration collection floor `collection_floor_omega_N` (`N <= B * (B - 1)`).

![Wave 48B Summary Plot](REPORT.svg)
