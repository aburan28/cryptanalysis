# Protocol: IDEAS-CORPUS-TRANSFORMS-20261223

## 1. Objective & Lead Scope (`LEAD-EXO-ideas-corpus-algebraic-transforms`)

Execute a preregistered, four-panel mathematical, Lean-4 formal, and deterministic empirical preflight across four flagship representation-changing and sequence-compression hypotheses from the ECDLP ideas corpus (`ECDLP-IDEA-050`, `ECDLP-IDEA-006`, `ECDLP-IDEA-059`, and `ECDLP-IDEA-434`):

1. **Panel A (`ECDLP-IDEA-050` — Spinor-Matchgate Addition Transform):** Test whether 4-ary factor-base elliptic addition indicator signatures $T^{(R)}(b_1, b_2, b_3, b_4) = [P_{1,b_1} + P_{2,b_2} + P_{3,b_3} + P_{4,b_4} == R]$ over 2-point factor-base subdecks $\{P_{i,0}, P_{i,1}\} \subset F_E$ lie in Valiant's matchgate / Pfaffian variety $\mathcal{M}_4(\mathbb{F}_p)$ under any public local spinor basis transform $G_1 \otimes G_2 \otimes G_3 \otimes G_4 \in \mathrm{GL}_2(\mathbb{F}_p)^4$.
2. **Panel B (`ECDLP-IDEA-006` — Elliptic-Net Short Displacement Annihilator):** Measure the exact minimal linear / Hankel displacement annihilator order $r^*(N)$ of normalized Stange rank-2 elliptic-net ratio blocks $R_{\mathrm{shift}}(k) = W_{P,Q}(k+1,1) W_{P,Q}(k-1,1) / W_{P,Q}(k,1)^2 = x(P) - x([k]P + Q)$ and signed ordinate blocks $Y_{\mathrm{shift}}(k) = y([k]P + Q)$ on strictly prime-order curves $E(\mathbb{F}_p)$ ($N = \#E(\mathbb{F}_p)$ prime) across `10..16` bits.
3. **Panel C (`ECDLP-IDEA-059` — Cremona-Shrunk Toric Decomposition):** Evaluate target-independent Cremona birational maps — standard monomial inversion $\Phi_{\mathrm{inv}}(u_1, u_2) = (u_1^{-1}, u_2^{-1})$ (and base-point-shifted inversions) and quadratic de Jonquières syzygy maps $\Phi_{\mathrm{dJ}}(u_1, u_2) = (u_1, u_2 / (u_1 + c))$ — on symmetric `m = 3` ($S_3$) and 3D chained `m = 4` ($S_4$) factor-base decomposition ideals, measuring exact 2D and 3D saturated Newton polytope mixed volumes, open-torus $(\mathbb{F}_p^*)^d$ factor-base witness conservation, and exceptional-divisor branch multiplicity across `11..16` bits.
4. **Panel D (`ECDLP-IDEA-434` — Isogeny-Class Variation of Semaev Decomposition Yield & Cold ECDLP Pricing):** Across `16` ordinary $\mathbb{F}_p$-isogeny classes $C_t$ (`12, 14, 16, 18` bits, $|C_t| \ge 4$ distinct $j$-invariants enumerated by explicit $\ell \in \{2, 3, 5, 7\}$ Vélu walks with logged volcano depth), measure exact `m = 3` fibering decomposition yield $Y(E, B, 3)$ under one identical canonical factor-base rule $F_E = \{P \in \langle G_E \rangle : x(P) < B\}$ ($B = \mathrm{round}(N_{\mathrm{sub}}^{1/3})$), fit intra-class max/min yield spread vs $p$, and price full cold Vélu-class-enumeration + best-curve isogeny transport + `m = 3` MITM Pure-IC against single-curve Pure-IC and matched $W = 16$ `cyclefree_pollard_rho`.

All claims remain strictly `toy`, `heuristic`, `model-bound`, and `novelty-unverified`, with **zero** ECDLP breakthrough claims.

## 2. Four-Panel Experimental Matrix, Controls & Exactness Invariants

Every panel executes deterministically across two domain-separated PRNG streams (`Stream A` and `Stream A'`) keyed from `SEEDS.json` via `SplitMix64`, with strict finite iteration caps on every loop (`#![forbid(unsafe_code)]`, zero external Rust crates).

### 2.1 Panel A: `ECDLP-IDEA-050` Spinor-Matchgate Addition Transform (`11..18` Bits, `96` Ordinary Curves)

- **Corpus:** `8` bit-rungs $b \in \{11, 12, 13, 14, 15, 16, 17, 18\} \times 6$ ordinary prime-order curves/stream $\times 2$ streams = `96` curves (`>= 80`), plus an exhaustive projective $\mathrm{GL}_2(\mathbb{F}_q)^4$ basis search audit over $q \in \{3, 5\}$ (`81` and `810,000` projective 4-leg spinor bases per tensor).
- **Spinor-Invariant Algebraic & Rank Obstruction Tests:**
  1. For each curve $E/\mathbb{F}_p$, freeze canonical factor base $F_E$ ($B = \mathrm{round}(N^{1/3})$) and deterministic 2-point factor-base leg subdecks $\{P_{i,0}, P_{i,1}\} \subset F_E$ (both symmetric identical-deck $\{P_0, P_1\}^4$ and distinct-leg subdecks), forming the 16-entry target-indexed 4-ary indicator tensors $T^{(R)}(b_1, b_2, b_3, b_4) = [P_{1,b_1} + P_{2,b_2} + P_{3,b_3} + P_{4,b_4} == R] \in \mathbb{F}_p^{16}$.
  2. Evaluate the **$\mathrm{GL}_2(\mathbb{F}_p)^4$-invariant bipartition flattening ranks** $r_\pi(T^{(R)}) = \mathrm{rank}_{\mathbb{F}_p} F_\pi(T^{(R)})$ for $\pi \in \{(12|34), (13|24), (14|23)\}$ and the **isotropic square invariant** $-\det F_\pi(T^{(R)}) \in (\mathbb{F}_p)^2$: since every $M \in \mathcal{M}_4(\mathbb{F}_p)$ has $2\times 2$-block determinants satisfying $\det(E) + \det(O) = \Delta_{\mathrm{GP}}(M) = 0$, every tensor in $\mathrm{GL}_2(\overline{\mathbb{F}}_p)^4 \cdot \mathcal{M}_4$ must satisfy $r_\pi \in \{0, 1, 2, 4\}$ (never $3$) and $-\det F_\pi \in (\mathbb{F}_p)^2$.
  3. Measure raw Grassmann–Plücker / parity violation rate across active target slices and full $B \times B$ balanced pair-sum relation matrix rank $W_{\mathrm{bal}}(E)$ over $\mathbb{F}_p$ (lower-bounding planar Pfaffian contraction width).
- **Controls:**
  - *Positive Control (`planted_planar_matchgate`):* A genuine 4-terminal planar skew-symmetric Pfaffian matchgate network transported through random invertible $G_1, G_2, G_3, G_4 \in \mathrm{GL}_2(\mathbb{F}_p)$ per curve; must pass `100%` of spinor-invariant rank & isotropic-square checks, satisfy $\Delta_{\mathrm{GP}} \equiv 0 \pmod p$ after inverse spinor transform, and recover `100%` of planted matching witnesses via exact conditioned Pfaffian self-reduction.
  - *Negative Control (`random_matched_4ary`):* Random 4-ary $\mathbb{F}_p$ indicator tensors of matched sparsity.

### 2.2 Panel B: `ECDLP-IDEA-006` Elliptic-Net Short Annihilator (`10..16` Bits, `112` Prime-Order Curves)

- **Corpus:** `7` bit-rungs $b \in \{10, 11, 12, 13, 14, 15, 16\} \times 8$ strictly prime-order ordinary curves/stream ($N = \#E(\mathbb{F}_p)$ prime) $\times 2$ streams = `112` curves (`16` curves/rung `>= 15`).
- **Sequences & Exact Rank / Berlekamp–Massey Backend:**
  1. For public generator $P$ of prime order $N$ and planted target $Q = [x^*]P$ ($x^* \in [2, N-2]$), construct `2N + 8` samples of the normalized Stange rank-2 elliptic-net ratio sequence
     $$R_{\mathrm{shift}}(k) = \frac{W_{P,Q}(k+1, 1) W_{P,Q}(k-1, 1)}{W_{P,Q}(k, 1)^2} = x(P) - x([k]P + Q) \pmod p$$
     (defined as $0$ at the unique projective pole $[k]P + Q = \mathcal{O}$) and the signed ordinate sequence $Y_{\mathrm{shift}}(k) = y([k]P + Q) \pmod p$.
  2. Compute exact minimal linear annihilator order $r^*_{\mathrm{BM}}(N)$ over $\mathbb{F}_p$ via exact Berlekamp–Massey, verify withheld-sample prediction across `32` held-out indices, and cross-check exact $r \times r$ Hankel matrix rank $\mathrm{rank}_{\mathbb{F}_p}(H_r)$ via $\mathbb{F}_p$ Gaussian elimination on pole-free windows ($r = \min((N-1)/2, 64)$ and exhaustive full-window cross-check on `10..12` bits).
  3. Fit $\hat{\rho} = d(\ln r^*) / d(\ln N)$ by OLS with 95% confidence bounds and leave-largest-rung-out sensitivity.
- **Controls:**
  - *Positive Control (`planted_order4_lrs`):* Degree-3 polynomial shift sequence $s_{\mathrm{shift}}(k) = s_{\mathrm{base}}(k + x^*) \pmod p$ with exact minimal annihilator $(Z - 1)^4$ ($r^* = 4$), recovering hidden shift $x^*$ in $O(1)$ finite-difference/Hankel steps with zero DLP calls and verifying $[x^*]P == Q$.
  - *Negative Control (`random_period_n`):* Uniform random period-$N$ sequence over $\mathbb{F}_p$.
  - *Degeneracy Control (`projective_gauge_rescaled`):* Random projective gauge rescaling $\widetilde{W}(k,1) = \alpha^{k^2} \beta^k \gamma W(k,1) \pmod p$ ($\alpha, \beta, \gamma \in \mathbb{F}_p^*$), verifying exact ratio invariance $\widetilde{R}_{\mathrm{shift}}(k) = R_{\mathrm{shift}}(k)$ and zero rank drift.

### 2.3 Panel C: `ECDLP-IDEA-059` Cremona-Shrunk Toric Decomposition (`11..16` Bits, `96` Curves)

- **Corpus:** `6` bit-rungs $b \in \{11, 12, 13, 14, 15, 16\} \times 8$ ordinary prime-order curves/stream $\times 2$ streams = `96` curves (`16` curves/rung), evaluated on both `m = 3` 2D Semaev decomposition systems ($S_3(u_1, u_2, x_R) = 0$ paired with factor-base / symmetric slice equations in $(u_1, u_2)$ and symmetric $(e_1, e_2)$ coordinates) and `m = 4` 3D chained Semaev systems ($S_3(u_1, u_2, z) = 0,\; S_3(z, u_3, x_R) = 0$ paired with factor-base polynomial support).
- **Birational Cremona Maps & Saturated Polytope Mixed Volumes:**
  1. Apply frozen target-independent Cremona transformations:
     - $\Phi_{\mathrm{inv}}(u_1, u_2) = (u_1^{-1}, u_2^{-1})$ and base-point-shifted $\Phi_{\mathrm{shift}}(u_1, u_2) = (s_1 + u_1^{-1}, s_2 + u_2^{-1})$;
     - Quadratic de Jonquières syzygy map $\Phi_{\mathrm{dJ}}(u_1, u_2) = (u_1, u_2 / (u_1 + c))$ ($c \in \mathbb{F}_p^*$ target-independent) and 3D chained extension $(u_1, u_2/(u_1+c), z/(u_1+c))$.
  2. Clear denominators, saturate with respect to coordinate/exceptional divisors $(I : (u_1 u_2 (u_1 + c))^\infty)$ by stripping maximal monomial/divisor factors, and compute **exact 2D lattice mixed volume** $\mathrm{MV}_2(P_1, P_2) = \mathrm{Area}(P_1 + P_2) - \mathrm{Area}(P_1) - \mathrm{Area}(P_2)$ and **exact 3D lattice mixed volume** $\mathrm{MV}_3(P_1, P_2, P_3)$ via exact 3D convex-hull face triangulation.
  3. Exhaustively enumerate open-torus factor-base solutions in $(F_E \cap \mathbb{F}_p^*)^d$ before and after each Cremona map plus exceptional-fiber zeroes along $\{u_1 = 0\} \cup \{u_2 = 0\} \cup \{u_1 + c = 0\}$, verifying `100%` open-torus witness bijection (`0` lost, `0` false witnesses).
- **Positive Control (`bkk_syzygy_lifting`):** Borger–Kahle–Kretschmer shared-dominant-face quadratic system $g_k(u_1, u_2) = (u_1 + c u_2)^2 + \alpha_k u_1 + \beta_k u_2 + \gamma_k$ (and 3D analogue), verifying strict `0.50x` mixed-volume drop ($\mathrm{MV}_2: 4 \to 2$, $\mathrm{MV}_3: 8 \to 4$) with `100%` open-torus $(\mathbb{F}_p^*)^d$ root bijection.

### 2.4 Panel D: `ECDLP-IDEA-434` Isogeny-Class Yield Invariance & Cold ECDLP Pricing (`12, 14, 16, 18` Bits, `16` Isogeny Classes)

- **Corpus:** `4` bit-rungs $b \in \{12, 14, 16, 18\} \times 2$ distinct ordinary $\mathbb{F}_p$-isogeny classes $C_t$ per stream $\times 2$ streams = `16` isogeny classes (`>= 12`), each having prime or small-cofactor near-prime order $\#E(\mathbb{F}_p) = h \cdot N_{\mathrm{sub}}$ ($N_{\mathrm{sub}}$ prime, $N_{\mathrm{sub}} > p / 8$) and $|C_t| \ge 4$ distinct $j$-invariants enumerated via explicit cyclic $\ell \in \{2, 3, 5, 7\}$ Vélu walks (using Kohel symmetric kernel polynomials $h_K(x) \mid \psi_\ell(x)$ over $\mathbb{F}_p$), logging $j(E)$, $\ell$-isogeny path, and $\ell$-volcano depth.
- **Identical Factor-Base Rule & Exact `m = 3` Fibering Yield:**
  On every curve $E \in C_t$, apply the frozen canonical rule $F_E = \{P \in \langle G_E \rangle \setminus \{\mathcal{O}\} : x(P) < B\}$ with $B = \mathrm{round}(N_{\mathrm{sub}}^{1/3})$ (no per-curve tuning) and compute exact `m = 3` decomposition yield $Y(E, B, 3)$ over all $R \in \langle G_E \rangle$ by exact pair-sum fibering ($P_1 + P_2 = R - P_3$ across all $R \in \langle G_E \rangle$).
- **Controls & Cold End-to-End ECDLP Benchmark:**
  - *Negative Control (`weierstrass_u2_isomorphism`):* Rescaled curve $E_u: Y^2 = X^3 + u^4 a X + u^6 b$ under $\iota_u(x,y) = (u^2 x, u^3 y)$ (`0.0` transported-FB yield drift; matched binomial spread under raw $X < B$).
  - *Positive Control (`between_class_density`):* Distinct group-order / $2B$ threshold calibration confirming $> 2.5\times$ yield sensitivity.
  - *Cold ECDLP Solvers (`100%` verified `[k]G_0 == Q_0`):* On every class $C_t$, solve planted $Q_0 = [k^*]G_0$ via (1) **Cold Vélu-class-enum + best-curve isogeny transport + `m = 3` MITM Pure-IC** (charging class enumeration, per-curve yield probe, Vélu point transport, relation collection, mod-$N_{\mathrm{sub}}$ linear algebra, and target descent), (2) **Single-curve `m = 3` MITM Pure-IC** on $E_0$, and (3) **$W = 16$ `cyclefree_pollard_rho`** on $E_0$, counting exact curve/field operations (`GAE`).

## 3. Frozen Falsification & Decision Criteria

- **Exactness Gates (Invalidation if violated):**
  1. `100%` satisfaction (`0` violations) on Panel A planted planar matchgate positive control + `100%` Pfaffian self-reduction recovery; `100%` (`112/112`) shift recovery on Panel B planted $r^* = 4$ LRS control; `0` lost or false open-torus witnesses on Panel C Cremona saturation + strict `0.50x` MV drop on BKK control; `0` transported Weierstrass isomorphism drift and `100%` (`48/48` across 3 solver arms $\times$ 16 classes) verified `[k]G_0 == Q_0` cold ECDLP solves on Panel D.
  2. `>= 22` proved theorems in zero-dep core Lean 4 (`leanprover/lean4:v4.34.1`) with `0 sorry` and standard axioms only.
- **Four-Hypothesis Decision Rule (`ALL-FOUR-CORPUS-HYPOTHESES-FALSIFIED-NULL-INVARIANTS-CONFIRMED`):**
  1. `ECDLP-IDEA-050` falsified iff `100%` (`96/96`) of elliptic curve factor-base subdeck families violate the $\mathrm{GL}_2(\mathbb{F}_p)^4$ spinor-matchgate orbit (`0%` public target-independent realizability).
  2. `ECDLP-IDEA-006` falsified iff exact minimal elliptic-net annihilator order slope $\hat{\rho} = d(\ln r^*)/d(\ln N)$ has lower 95% confidence bound $\ge 0.25$ (predicted $\hat{\rho} \approx 1.00$).
  3. `ECDLP-IDEA-059` falsified iff `100%` (`96/96`) of saturated target-independent Cremona transforms on `S_3` and chained `S_4` systems satisfy $\mathrm{MV}_{\mathrm{sat}} / \mathrm{MV}_{\mathrm{orig}} \ge 1.000$ (zero strict mixed-volume drops).
  4. `ECDLP-IDEA-434` falsified (`H0` class invariance promoted) iff intra-class yield spread $\max_{E \in C_t} Y / \min_{E \in C_t} Y - 1$ has non-positive growth slope vs $p$ ($\le 0.05$, consistent with $O(p^{-1/6})$ binomial decay) and cold Vélu-enum + best-curve Pure-IC fails to beat single-curve Pure-IC or $W = 16$ Pollard $\rho$ in total counted operations.

## 4. 3-Commit Governance Discipline

Commit 1 freezes `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `experiment.yaml`, and top `docs/ACTIVE.md` bullet (`PROTOCOL.md`, `PREDICTIONS.md`, and `SEEDS.json` receive zero edits after Commit 1); Commit 2 lands `#![forbid(unsafe_code)]` zero-dep Rust (`native/`) + zero-dep core Lean 4 (`lean/`, `0 sorry`); Commit 3 lands `results/measurements.json`, closed `tools/benchrec.py` record, Otto audit (`otto audit --reverify` exit `0`), `REPORT.{md,svg,pdf}` (`< 64 KiB` each), `[pcc:unverified]` prose tags with zero `PCC-*` IDs, and `tools/prepush_research_gate.py` (`STATUS: OK`).
