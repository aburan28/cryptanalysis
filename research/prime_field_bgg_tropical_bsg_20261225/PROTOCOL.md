# Protocol: PRIME-BGG-TROPICAL-BSG-20261225

- **Study ID**: `PRIME-BGG-TROPICAL-BSG-20261225`
- **Campaign**: Wave 48C — Deep Prime-Field `E(F_p)` Structural Probe
- **Leads / Mechanisms Audited**:
  1. Rectangular BGG / Tate-Resolution Exterior-Algebra Kernel (`IDEA-152`, exact `F_p` linear algebra)
  2. Tropical Hypersurface / BKK Exact Mixed Volume & Monomial-Order Audit of Prime-Field `S_3`, `S_4`
  3. Additive-Combinatorics Elliptic Additive Energy `E_+(A)` & Balog–Szemerédi–Gowers (`BSG`) Approximate-Subgroup Audit
  4. Zero-Dependency Core Lean 4 Formalization (`lean/BggTropicalBsgEnergy.lean`)
- **Scope**: Public synthetic prime-order `E(F_p)` curves only (with minimal-cofactor prime-subgroup `j = 1728` curves in Panel 1 since `y^2 = x^3 + ax` always has 2-torsion `(0, 0)` and hence even order `2 | |E(F_p)|`). No secret keys, no private curves, no `PCC-*` claims minted. Every empirical claim or threshold is tagged `[pcc:unverified]`.

## 1. Panel 1 — Rectangular BGG / Tate-Resolution Exterior-Algebra Kernel (`IDEA-152`)

### Mathematical Object
For a standard graded polynomial ring $S = \mathbb{F}_p[x_0, x_1, \dots, x_m]$ ($N = m+1$ variables) and homogeneous ideal $I \subset S$, let $M = S/I = \bigoplus_{k \ge 0} M_k$. Under the Bernstein–Gel'fand–Gel'fand (BGG) correspondence between graded $S$-modules and linear complexes over the exterior algebra $\Lambda = \Lambda(e_0, \dots, e_m)$, the exact graded BGG / Tate-resolution differential is:
$$d_{k,j} : M_k \otimes_{\mathbb{F}_p} \Lambda^j \longrightarrow M_{k+1} \otimes_{\mathbb{F}_p} \Lambda^{j-1},$$
$$d_{k,j}\!\left(f \otimes (e_{i_1} \wedge \dots \wedge e_{i_j})\right) = \sum_{r=1}^{j} (-1)^{r-1} \overline{x_{i_r} f} \otimes \left(e_{i_1} \wedge \dots \wedge \widehat{e_{i_r}} \wedge \dots \wedge e_{i_j}\right).$$
By Eisenbud–Fløystad–Schreyer, the BGG cohomology dimensions $\beta_{j, k+j}(M) = \dim_{\mathbb{F}_p} \ker(d_{k,j}) - \dim_{\mathbb{F}_p} \operatorname{im}(d_{k-1,j+1})$ equal the exact graded Betti numbers $\dim \operatorname{Tor}_j^S(M, \mathbb{F}_p)_{k+j}$, and Castelnuovo–Mumford regularity is $\operatorname{reg}(M) = \max \{k \ge 0 : \exists j \ge 0, \dim H_{k,j}(M) > 0\}$.

### Curve Panel & Ideal Families
- **Curves**: `32` synthetic elliptic curves over `10..18`-bit primes (`p` in `{1031, 4099, 16411, 65537, 262147}` or deterministic bit-band primes from `SEEDS.json`), stratified as `8` `j = 0` prime-order curves ($a = 0$), `8` `j = 1728` minimal-cofactor prime-subgroup curves ($b = 0$, $2 \mid |E(\mathbb{F}_p)|$), and `16` `generic j` prime-order curves.
- **Ideals Audited per Curve** (exact $\mathbb{F}_p$ Macaulay-quotient reduction $M_k = S_k / I_k$ and exact $\mathbb{F}_p$ Gaussian elimination):
  1. `s3_hypersurface`: homogenized $I = (\tilde{S}_3(x_0, x_1, x_2, x_3))$ in $S = \mathbb{F}_p[x_0, x_1, x_2, x_3]$ ($\deg = 4$).
  2. `s3_fb_ci`: homogenized $I = (\tilde{S}_3, \tilde{f}_B(x_0, x_1), \tilde{f}_B(x_0, x_2))$ with $|B| = 2$ (degrees `(4, 2, 2)` in `4` variables).
  3. `s4_sym_hypersurface`: homogenized elementary-symmetric $I = (\tilde{S}_4^{\text{sym}}(e_0, e_1, e_2, e_3, e_4))$ ($\deg = 4$, weighted deg `12` in `5` variables) and `s4_sym_ci` with a quadratic symmetric constraint (degrees `(4, 2)` in `5` variables).
  4. `s4_raw_fb_ci`: homogenized raw $I = (\tilde{S}_4(x_0, x_1, x_2, x_3, x_R), \tilde{f}_B(x_0, x_1), \tilde{f}_B(x_0, x_2))$ in `4` variables (exact total degree `12`, degrees `(12, 2, 2)` — noting explicitly that raw $S_4 = \operatorname{Res}_z(S_3(x_1,x_2,z), S_3(x_3,x_4,z))$ has degree `4` in each variable and total degree `12`, while symmetric $S_4^{\text{sym}}$ has unweighted total degree `4`).
- **Matched Controls per Curve**:
  - `generic_null`: dense generic hypersurface / complete-intersection ideals over the same $\mathbb{F}_p$ with identical generator degrees (`(4)`, `(4, 2, 2)`, `(4, 2)`, `(12, 2, 2)`).
  - `planted_reducible_ctrl` (**positive control**): reducible/split ideal of identical generator degrees sharing a planted common linear factor $L$ — `(L * C_3, L * L_1, R_2)` of degrees `(4, 2, 2)` in `4` variables and `(L * C_3, L * L_1)` of degrees `(4, 2)` in `5` variables — where the low-degree syzygy $L_1 F_1 - C_3 F_2 = 0$ creates an early nonzero exterior kernel class and strictly drops $\operatorname{reg}(S/I)$ by `1`!
- **Invariants Checked**:
  - Exact chain-complex identity $d_{k+1,j-1} \circ d_{k,j} = 0$ (100% exact $\mathbb{F}_p$ zero matrices across every $(k, j)$ tested).
  - Exact graded Betti table $\beta_{j, k+j}$ and Castelnuovo–Mumford regularity $\operatorname{reg}(S/I)$ across all `32` curves vs `generic_null` and `planted_reducible_ctrl`.

## 2. Panel 2 — Tropical Hypersurface / BKK Exact Mixed Volume & Monomial-Order Audit

### Polytopes, Mixed Volume & Exact `msolve 0.11.0` Cross-Check
- **Exact Newton Polytope Geometry**: compute exact vertices, support sizes, and exact normalized lattice volumes $\operatorname{Vol}_n(\operatorname{NP})$ via exact integer arithmetic for:
  - `NP(S_3_raw)` in $\mathbb{R}^3$ (`generic`, `j = 0`, `j = 1728`),
  - `NP(S_3_sym)` in $\mathbb{R}^3$ (`generic`, `j = 0`, `j = 1728`),
  - `NP(S_4_raw)` in $\mathbb{R}^4$ (`generic`, `j = 0`, `j = 1728`),
  - `NP(S_4_sym)` in $\mathbb{R}^4$ (`generic`, `j = 0`, `j = 1728`).
- **Exact BKK Mixed Volume & Cayley-Trick Mixed Cells**:
  - Compute exact BKK mixed volume $\operatorname{MV}(Q_1, \dots, Q_n)$ via deterministic regular-subdivision Cayley-trick mixed-cell enumeration (`sum |\det(v_i - u_i)|`) cross-checked against Minkowski inclusion–exclusion normalized lattice volume.
  - Evaluate across `p in {307, 1009, 4099}` and `|B| in {4, 6, 8}` (`j = 0`, `j = 1728`, `generic`) on:
    1. Raw square `S_3` system: $\{S_3(x_1, x_2, x_3) = 0, f_B(x_1) = 0, f_B(x_2) = 0\}$ (dense Bézout $4|B|^2$, exact $\operatorname{MV} = 2|B|^2$, exact affine root count $2|B|^2 - |B|$).
    2. Raw square `S_4` system: $\{S_4(x_1, x_2, x_3, x_4) = 0, f_B(x_1) = 0, f_B(x_2) = 0, f_B(x_3) = 0\}$ (dense Bézout $12|B|^3$, exact $\operatorname{MV} = 4|B|^3$).
    3. Elementary-symmetric square `S_3` system: $\{S_3^{\text{sym}}(e_1, e_2, e_3) = 0, c_1(e) = 0, c_2(e) = 0\}$ and full overdetermined symmetric system with $c_0(e) = 0$, where $f_B(t) \equiv c_2 t^2 + c_1 t + c_0 \pmod{t^3 - e_1 t^2 + e_2 t - e_3}$.
    4. Overdetermined target-decomposition system $\{S_4(x_1, x_2, x_3, x_R) = 0, f_B(x_1) = 0, f_B(x_2) = 0, f_B(x_3) = 0\}$ verified with 100% exhaustive $B^3$ solution-set parity in `msolve 0.11.0`.
  - **Positive Control (`toric_sparse_ctrl`)**: sparse shifted-simplex / toric degree-8 3-variable system (dense Bézout $8^3 = 512$) whose Newton polytopes are unit/scaled simplices yielding exact $\operatorname{MV} \le 4$ (`>= 128x` collapse, exceeding `10x`), confirmed by both Cayley-trick mixed cells and exact `msolve 0.11.0` torus root count!
  - **Monomial-Order Audit**: run `msolve 0.11.0` (`-v 2`) across variable orders (`(x_1, x_2, x_3)`, `(x_3, x_1, x_2)`, `(e_1, e_2, e_3)`, `(e_3, e_2, e_1)`) recording exact F4 solving degree `d_solv`, peak matrix cells (`rows * cols`), and exact quotient dimension / root count.

## 3. Panel 3 — Elliptic Additive Energy `E_+(A)` & BSG Approximate-Subgroup Audit

- **Curves**: `48` strictly prime-order elliptic curves $E(\mathbb{F}_p)$ spanning `12..20` bits (`10` at `12b`, `10` at `14b`, `10` at `16b`, `10` at `18b`, `8` at `20b`), each certified to have prime order $N = |E(\mathbb{F}_p)|$ and an $\mathbb{F}_p$-rational cyclic $3$-isogeny $\phi_3 : E_0 \to E$ (via an $\mathbb{F}_p$-rational root $x_0$ of $\psi_3(x) = 0$ on $E_0$ with $x_0^3 + a_0 x_0 + b_0$ non-square, certifying $\phi_3(P + Q) = \phi_3(P) + \phi_3(Q)$).
- **Regimes**: two factor-base sizes per curve: $B_1 = \max(8, \lceil N^{1/3} \rceil)$ and $B_2 = \max(16, \lceil N^{1/2} \rceil)$.
- **Factor-Base Families** (all subsets taken in canonical half-plane $0 < y \le (p-1)/2$ where applicable so $A \cap (-A) = \emptyset$, eliminating trivial negation collisions $P + (-P) = \mathcal{O}$):
  1. `interval_x`: first $B$ valid points with $x = 1, 2, 3, \dots$
  2. `arith_prog_x`: first $B$ valid points along arithmetic progression $x_k = (x_0 + k d) \bmod p$
  3. `qr_subgroup_x`: first $B$ valid points whose $x$-coordinates lie in the minimal multiplicative subgroup/coset $c \cdot H \subset \mathbb{F}_p^*$ yielding $\ge B$ curve points
  4. `small_y`: first $B$ valid points with $y = 1, 2, 3, \dots$ (automatically $y < p/2$)
  5. `velu_isogeny_image`: $\phi_3(\text{interval\_x}(E_0)) \subset E(\mathbb{F}_p)$ under the certified $\mathbb{F}_p$-rational $3$-isogeny
  6. `planted_group_ap` (**positive control**): $\{[i] P : 1 \le i \le B\}$ for a generator $P \in E(\mathbb{F}_p)$, where $|A +_E A| = 2B - 1$ ($K < 2$) and $E_+(A) = (2B^3 + B)/3$
  7. `random_subset_null`: uniformly sampled $B$-subset of $E^+(\mathbb{F}_p)$ (plus multi-draw empirical mean & std for exact $Z$-scores).
- **Exact Measurements**:
  - Exact pair-sum multiplicity histogram $r_{A+A}(S)$ via Montgomery batch-inverted affine EC addition and sorted key reduction.
  - Exact sumset size $|A +_E A|$, doubling constant $K = |A +_E A| / B$, exact additive energy $E_+(A) = \sum_S r_{A+A}(S)^2$, exact excess collision ratio $\rho = (E_+(A) - (2B^2 - B)) / (B^4 / N)$, and empirical $Z$-score vs `random_subset_null`.
  - **Matched `W = 16` cycle-free Pollard rho benchmark** across all `48` curves, measuring exact group operations per solve and cost unit $S = \text{ops} / \sqrt{N}$ with 100% verified discrete-log recovery $[k]G = Q$.

## 4. Panel 4 — Core Lean 4 Formalization (`lean/BggTropicalBsgEnergy.lean`)

- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only (`propext`, `Classical.choice`, `Quot.sound` or fewer).
- At least `32` verified theorems covering:
  - Exterior wedge anticommutativity and exact BGG differential squares `d^2 = 0` (at $j = 2$ and $j = 3$, over `Int` and `mod p`), complete-intersection regularity, and reducible-ideal syzygy drop.
  - Semaev $S_3, S_4$ Bézout vs BKK mixed-volume constant-factor bounds and sparse toric positive-control collapse.
  - Constructive Cauchy–Schwarz `|A|^4 <= |A + A| * E_+(A)` over `Nat`, trivial-diagonal lower bound `E_+(A) >= 2B^2 - B`, exact arithmetic-progression doubling `2B - 1` and energy `(2B^3 + B)/3`, and birthday/BSG lower-bound implications (`W = B^2 = Omega(N^{1/2})` for pair-sum collision and `B = Omega(N)` for BSG bounded-doubling compression under random-null energy).

## 5. Falsifier & Decision Rules

- **Falsifier (`FALSIFIER-BGG-TROPICAL-BSG`)**: Triggered if ANY of the following occurs [pcc:unverified]:
  1. Any `E(F_p)` curve in Panel 1 exhibits lower Castelnuovo–Mumford regularity $\operatorname{reg}(S/I)$ or earlier nonzero BGG exterior cohomology than its matched `generic_null` of identical degrees;
  2. Any prime-field Semaev system in Panel 2 exhibits asymptotic BKK mixed-volume collapse (`MV / Bezout < 0.10` or scaling below $\Theta(|B|^m)$) or `msolve` F4 complexity dropping strictly below `generic` / `O(|B|^m)`;
  3. Any coordinate-defined factor base in Panel 3 achieves doubling constant $K < 0.25 \cdot B$ or mean excess collision ratio $\rho > 1.5$ with $|Z| \ge 3.0$ across `12..20b` curves.
- **Null / Obstruction Verdict (`CLOSED_OBSTRUCTED`)**: Triggered if all positive controls separate cleanly (`planted_reducible_ctrl` drops `reg` on `100%` of curves; `toric_sparse_ctrl` collapses `MV / Bezout` by `>= 10x`; `planted_group_ap` separates by `> 100x` with `K < 2.0`), `d^2 = 0` holds `100%`, `msolve` parity is `100%`, `rho` recovery is `100%`, the falsifier is NOT triggered, runtime is `< 45 s`, and Lean 4 proves `>= 32` theorems with `0 sorry` [pcc:unverified].
