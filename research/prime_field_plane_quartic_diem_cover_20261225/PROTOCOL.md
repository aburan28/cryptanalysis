# Protocol: Prime-Field Smooth Plane-Quartic Diem Cover & Ciani 3-Quotient Obstruction (`PRIME-PLANE-QUARTIC-DIEM-COVER-20261225`)

- **Experiment ID:** `EXP-PPQD-001`
- **Wave:** `Wave 67A`
- **Branch:** `research/prime-plane-quartic-diem-cover-20261225`
- **Directory:** `research/prime_field_plane_quartic_diem_cover_20261225`
- **Date:** `2026-12-25`
- **Epistemic Status:** All empirical predictions, targets, and forthcoming measurements carry `[pcc:unverified]` until independently verified; zero `PCC-*` claims are minted.

## 1. Scientific Question & Algebraic Setup

Every smooth non-hyperelliptic genus-$3$ curve over a prime field $\mathbb{F}_p$ ($p > 3$) embeds canonically in $\mathbb{P}^2$ as a smooth plane quartic $C_4: F_4(X, Y, Z) = 0$ of degree $d = 4$ (genus $g = \frac{(d-1)(d-2)}{2} = 3$, canonical degree $2g - 2 = 4$). On $\mathrm{Jac}(C_4)(\mathbb{F}_p)$, Diem's secant-line index calculus collects $4$-point relations $L \cap C_4 = \{P_1, P_2, P_3, P_4\}$ over a factor base $B_C \subset C_4(\mathbb{F}_p)$ of size $|B_C| = \Theta(p^{2/3})$ and solves the resulting sparse linear system via Wiedemann in total time $\tilde{O}(p^{4/3})$ — strictly beating generic $\mathrm{Jac}(C_4)(\mathbb{F}_p)$ Pollard rho $\Theta(p^{3/2})$ by a factor of $\Theta(p^{1/6})$.

We instantiate explicit **Ciani plane quartics** over $\mathbb{F}_p$:
$$C_4:\; F_4(X, Y, Z) = c_1 X^4 + c_2 Y^4 + c_3 Z^4 + c_4 X^2 Y^2 + c_5 X^2 Z^2 + c_6 Y^2 Z^2 = 0.$$
Let $M = \begin{pmatrix} 2 c_1 & c_4 & c_5 \\ c_4 & 2 c_2 & c_6 \\ c_5 & c_6 & 2 c_3 \end{pmatrix}$ with principal $2\times 2$ minors $\Delta_{12} = 4 c_1 c_2 - c_4^2$, $\Delta_{13} = 4 c_1 c_3 - c_5^2$, $\Delta_{23} = 4 c_2 c_3 - c_6^2$. Over $\overline{\mathbb{F}}_p$ ($\mathrm{char}\,\mathbb{F}_p > 3$), $C_4$ is smooth ($\nabla F_4 \neq (0,0,0)$ everywhere on $\mathbb{P}^2(\overline{\mathbb{F}}_p)$) if and only if:
$$c_1 c_2 c_3 \neq 0, \qquad \Delta_{12} \Delta_{13} \Delta_{23} \neq 0, \qquad \det(M) \neq 0.$$
The Klein four-group $V_4 = \{1, \iota_1, \iota_2, \iota_3\} \subset \mathrm{Aut}(C_4)$ acts via $\iota_1(X:Y:Z) = (-X:Y:Z)$, $\iota_2(X:Y:Z) = (X:-Y:Z)$, and $\iota_3(X:Y:Z) = (X:Y:-Z)$. Each involution has exactly $4$ fixed points on $C_4(\overline{\mathbb{F}}_p)$, so by Riemann-Hurwitz each quotient $D_i = C_4 / \langle \iota_i \rangle$ has genus $1$:
- $D_1: W_1^2 = (-\Delta_{12}) Y^4 + \beta_1 Y^2 Z^2 + (-\Delta_{13}) Z^4$, where $W_1 = 2 c_1 X^2 + c_4 Y^2 + c_5 Z^2$, $\beta_1 = 2 c_4 c_5 - 4 c_1 c_6$,
- $D_2: W_2^2 = (-\Delta_{12}) X^4 + \beta_2 X^2 Z^2 + (-\Delta_{23}) Z^4$, where $W_2 = c_4 X^2 + 2 c_2 Y^2 + c_6 Z^2$, $\beta_2 = 2 c_4 c_6 - 4 c_2 c_5$,
- $D_3: W_3^2 = (-\Delta_{23}) Y^4 + \beta_3 Y^2 X^2 + (-\Delta_{13}) X^4$, where $W_3 = c_5 X^2 + c_6 Y^2 + 2 c_3 Z^2$, $\beta_3 = 2 c_5 c_6 - 4 c_3 c_4$.

Whenever $-\Delta_{12} = s_1^2$ and $-\Delta_{23} = s_3^2$ are nonzero squares in $\mathbb{F}_p$, all three quotients $D_1, D_2, D_3$ carry explicit $\mathbb{F}_p$-rational points at infinity ($\infty_+ \mapsto O_{E_i}$, $\infty_- \mapsto T_i = (0,0) \in E_i[2]$) and are $\mathbb{F}_p$-isomorphic via $(u, v) \mapsto (X_w, Y_w) = (2 s v + 2 s^2 u^2 + b,\, 2 s u X_w)$ to explicit smooth elliptic curves $E_i: Y_w^2 = X_w^3 - 2 b_i X_w^2 + (b_i^2 - 4 s_i^2 c_i') X_w$, shifted by $x = X_w - 2 b_i / 3$ into exact short Weierstrass form $y^2 = x^3 + A_i x + B_i$. Thus $\pi_1, \pi_2, \pi_3: C_4 \to E_1, E_2, E_3$ are explicit **degree-$2$ quotient maps**, $\mathrm{Jac}(C_4) \sim E_1 \times E_2 \times E_3$ with $\#\mathrm{Jac}(C_4)(\mathbb{F}_p) = \#E_1 \cdot \#E_2 \cdot \#E_3$, and every $\mathbb{F}_p$-line $L$ intersecting $C_4$ in $4$ points $(P_1, P_2, P_3, P_4)$ pushes forward to an exact **non-Semaev $4$-term additive relation**:
$$\pi_i(P_1) + \pi_i(P_2) + \pi_i(P_3) + \pi_i(P_4) = 2 T_i = O_{E_i} \quad (i \in \{1, 2, 3\}).$$

**Core Question:** Can Diem's $O(p^{4/3})$ smooth-plane-quartic secant-line relation engine yield a sub-rho ($< O(p^{1/2})$) discrete-log solver for a large prime-order subgroup $\langle G \rangle \subset E_1(\mathbb{F}_p)$ directly over $\mathbb{F}_p$, or does the exact same $4$-point secant-line mechanism that beats $O(p^{3/2})$ on $\mathrm{Jac}(C_4)$ hit an unavoidable $\Omega(p^{4/3})$ barrier (and $\Omega(p)$ even under free linear algebra) on $E_1(\mathbb{F}_p)$, losing to $E_1(\mathbb{F}_p)$ Pollard rho $O(p^{1/2})$ by $\Omega(p^{5/6})$?

## 2. Deterministic Curve Generation & Inputs (`SEEDS.json`)

All primes, Ciani quartics, factor bases, cold ECDLP targets, and Pollard rho seeds are generated deterministically from `SEEDS.json` (`master_seed = 670120261225`, SplitMix64).
For each bit-size $b \in \{10, 11, 12, 13, 14, 15\}$:
- Sample $4$ distinct smooth Ciani plane quartics $C_4 / \mathbb{F}_p$ ($p \in [2^{b-1}, 2^b)$ prime, $p > 3$) satisfying:
  1. Exact smoothness over $\overline{\mathbb{F}}_p$: $c_1 c_2 c_3 \neq 0$, $\Delta_{12}, \Delta_{13}, \Delta_{23} \neq 0$, $\det(M) \neq 0$.
  2. Rational basepoints on all three quotients: $-\Delta_{12}$ and $-\Delta_{23}$ are nonzero squares in $\mathbb{F}_p$.
  3. Exact point-counting of $\#E_1(\mathbb{F}_p)$, $\#E_2(\mathbb{F}_p)$, $\#E_3(\mathbb{F}_p)$, and $\#C_4(\mathbb{F}_p)$ by exhaustive projective enumeration.
  4. Prime-order subgroup on $E_1$: $\#E_1(\mathbb{F}_p) = h_1 \cdot r_1$ with odd prime $r_1 \ge p / 8$, $\gcd(h_1, r_1) = 1$, and exact coprime orthogonality $\gcd(r_1, 2 \cdot \#E_2(\mathbb{F}_p) \cdot \#E_3(\mathbb{F}_p)) = 1$.

## 3. Experimental Panels

### Panel 1 — Exact Smooth Ciani Construction, 3-Quotient Pushforward Verification & Live Diem $O(p^{4/3})$ Control
- **Scope:** $24$ smooth Ciani quartics across $b \in \{10, 11, 12, 13, 14, 15\}$ ($4$ curves/bit).
- **Algebraic Verification:**
  1. Verify $\nabla F_4(P) \neq (0,0,0)$ on $100\%$ of $P \in C_4(\mathbb{F}_p)$ and exact discriminant/determinant smoothness over $\overline{\mathbb{F}}_p$.
  2. Verify $100\%$ of $P \in C_4(\mathbb{F}_p)$ map to valid short-Weierstrass points $\pi_i(P) \in E_i(\mathbb{F}_p)$ for all $i \in \{1, 2, 3\}$.
  3. Across $256$ $\mathbb{F}_p$-secant lines splitting into $4$ $\mathbb{F}_p$-points per curve ($6,144$ lines total, $18,432$ quotient checks), verify $100\%$ satisfy $\pi_i(P_1) + \pi_i(P_2) + \pi_i(P_3) + \pi_i(P_4) = O_{E_i}$ ($K_i = O_{E_i}$).
- **Live Diem $O(p^{4/3})$ Positive Control on $C_4(\mathbb{F}_p)$:**
  - Set $B_C \subset C_4(\mathbb{F}_p)$ with $|B_C| = \min(\lfloor 3.5 \, p^{2/3} \rfloor, \#C_4(\mathbb{F}_p) - 2)$.
  - Iterate distinct secant pairs $\{P_1, P_2\} \subset B_C$, extract residual quadratic $a_3 t^2 + a_2 t + a_1 = 0$, test $\mathbb{F}_p$-splitting and $P_3, P_4 \in B_C$, and collect $|B_C| + 16$ distinct $4$-point relations.
  - Measure empirical secant lines per relation (expected $\Theta(p^{2/3})$), total relation-collection secant lines & field ops (expected $\Theta(p^{4/3})$), and sparse Wiedemann LA ops $O(|B_C|^2) = O(p^{4/3})$ (executed live at $10..13\text{b}$ and measured via exact sparse matvec cost at $10..15\text{b}$), comparing total Diem cost against $\mathrm{Jac}(C_4)(\mathbb{F}_p)$ generic Pollard rho baseline $\sqrt{\frac{\pi}{2} \#E_1 \#E_2 \#E_3} \approx \Theta(p^{3/2})$.

### Panel 2 — Live Non-Semaev Plane-Quartic 4-Relation ECDLP Solver on $E_1(\mathbb{F}_p)$ vs Cold $E_1(\mathbb{F}_p)$ Pollard Rho
- **Part 2A (Residual Splitting & Involution-Degeneracy Audit, $10..14\text{b}$, $20$ curves):**
  - Compare two factor-base selections of target size $M_E = \lfloor 2.0 \, p^{2/3} \rfloor$:
    1. `x_smallest`: the $M_E$ points of $E_1(\mathbb{F}_p)$ with smallest affine $x$-coordinate, lifted via $\pi_1^{-1}$ to $B_C \subset C_4(\mathbb{F}_p)$ (measuring exact liftability fraction $\approx 50\%$ and $|B_C| \approx M_E$),
    2. `c4_preimage_dense`: $M_E$ points of $\pi_1(C_4(\mathbb{F}_p))$ chosen directly from $C_4(\mathbb{F}_p)$ so $100\%$ have $2$ preimages ($|B_C| = 2 M_E$).
  - Scan up to $\min(\binom{|B_C|}{2}, 60{,}000)$ secant lines per curve/FB; measure:
    - Exact empirical non-degenerate hit rate $\hat{q} = \Pr[P_3, P_4 \in B_C]$ vs null theoretical quadratic collision probability $q_0 = \frac{1}{2} (|B_C| / \#C_4(\mathbb{F}_p))^2$, enrichment ratio $\hat{q} / q_0$, and exact binomial $Z$-score;
    - Exact rate of degenerate involution-pair lines $\{P, \iota_1(P)\}$ yielding trivial $2 Q_1 + 2(-Q_1 + T_1) = O_{E_1}$ cancellations.
- **Part 2B (End-to-End Live $E_1(\mathbb{F}_p)$ DLP Solves vs Cold $W=16$ Pollard Rho, $10..13\text{b}$, $16$ curves $\times 3$ cold targets $= 48$ solves):**
  - Using `c4_preimage_dense` ($M_E = \lfloor 2.0 \, p^{2/3} \rfloor$, $|B_C| = 2 M_E$), run the full cold Ciani $4$-relation index-calculus solver on $\langle G \rangle \subset E_1(\mathbb{F}_p)$:
    1. Collect non-degenerate $4$-point relations on $[h_1] B_E \subset \langle G \rangle$ until rank reaches $M_E - 1$ (oversampled to $\lceil 1.35 M_E \rceil$ unique relations);
    2. Recover exact right kernel vector $v \in (\mathbb{F}_{r_1})^{M_E}$ ($A v \equiv 0 \pmod{r_1}$, $v \neq 0$) via exact **sparse Wiedemann (Berlekamp-Massey over $\mathbb{F}_{r_1}$)**;
    3. Descend $G$ and $Q_{\text{target}} = [k_{\text{true}}] G$ into $[h_1] B_E$ via cold random linear combinations $[a]G + [b]Q_{\text{target}}$, recover $k_{\text{rec}} \pmod{r_1}$, and verify $[k_{\text{rec}}] G == Q_{\text{target}}$ on $E_1(\mathbb{F}_p)$.
  - On the exact same $48$ cold $(E_1, G, Q_{\text{target}})$ instances, run matched cold cycle-free **$W = 16$ Pollard rho** (tracking exact group operations, `ops30` equivalent work, and wall time) and verify $100\%$ `[k_rec]G == Q_target`.
  - Fit OLS log-log scaling exponents against $p$ for Diem total ops, Diem relation-search ops, Diem Wiedemann LA ops, and matched cold $W=16$ Pollard rho ops.

### Panel 3 — Exact Semaev $S_4$ Subvariety Inclusion & 3-Quotient Coprime Orthogonality Audit
- **Part 3A (Semaev $S_4$ Vanishing Audit, $10..14\text{b}$, $20$ curves):**
  - For up to $200$ non-degenerate Ciani secant-line $4$-relations per curve ($4,000$ relations total), evaluate Semaev's $4$-variable summation polynomial $S_4(x_1, x_2, x_3, x_4) = \mathrm{Res}_X(S_3(x_1, x_2, X), S_3(x_3, x_4, X)) \pmod{p}$ on the exact short-Weierstrass $x$-coordinates of $\pi_1(P_1), \dots, \pi_1(P_4)$.
  - Evaluate the same $S_4$ formula on $200$ matched random non-relation $4$-tuples per curve ($4,000$ negative controls) to verify non-triviality ($S_4 \neq 0 \pmod{p}$ with rate $1 - O(1/p)$).
- **Part 3B (3-Quotient Coprime Orthogonality Audit, $10..14\text{b}$, $20$ curves):**
  - Across $256$ points $P \in C_4(\mathbb{F}_p)$ per curve ($5,120$ points total), verify exact pullback-pushforward annihilation $\pi_1(P) + \pi_1(\iota_2(P)) = O_{E_1}$, $\pi_1(P) + \pi_1(\iota_3(P)) = O_{E_1}$, and symmetric identities on $E_2, E_3$.
  - On every curve, construct the $E_1$ relation matrix $A_1 \pmod{r_1}$ and append pushed-forward relations generated from $E_2$ and $E_3$ subgroups (both via $\pi_{1*} \circ \pi_2^*, \pi_{1*} \circ \pi_3^*$ and via $[\#E_2], [\#E_3]$ subgroup annihilators); compute exact rank over $\mathbb{F}_{r_1}$ to verify `rank_gain_mod_r1 == 0` on $100\%$ of curves.

## 4. Formal Verification & Reproducibility Gates

1. **Zero-dep Rust crate (`native/`):** `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` (0 warnings), `cargo test --release` (`< 2 s`), deterministic replay bit-for-bit on non-timing JSON fields.
2. **Zero-dep Core Lean 4 (`lean/PlaneQuarticDiemCover.lean`, `leanprover/lean4:v4.34.1`):** $\ge 65$ constructive proved theorems, `0 sorry`, `0` custom axioms, `lake build < 15 s`.
3. **Clean-tree `benchrec`:** `python3 tools/benchrec.py`, `commit_dirty: false`, `wall_s < 20 s`.
4. **Otto audit & prose lint:** `/home/adamburan/work/otto/bin/otto audit --reverify` (exit `0`, `status: accept`) and `/home/adamburan/work/otto/bin/otto lint-prose REPORT.md` (exit `0`).
5. **Pre-push gate:** `python3 tools/prepush_research_gate.py --base origin/main` (`STATUS: OK`), `REPORT.svg` & `REPORT.pdf` both `< 64 KiB`, zero `native/target/` or `lean/.lake/` build artifacts committed.
