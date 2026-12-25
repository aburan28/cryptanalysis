# Pre-Registered Falsifiable Predictions (`PRIME-FIELD-QQ-HORNER-GCD-AND-PRYM-20261212`)

Frozen prior to running `ca-icx qq-prym-relations` on PR #2736 (`research/prime-field-qq-secant-prym-20261212`). Every quantitative statement or baseline figure below is tagged `[pcc:unverified]`.

## P1 — Exact algebraic equivalence (`qq-horner-gcd` vs F4 arms)

- **Prediction:** Across all `972` historical target runs (`fp17-d2`, `fp83-d3`, `fp101-d4`, `fp127-d5`), all `26/26` historical capped `fp127-d5` systems, and all `6` fresh cells (`fresh-p131-d3`, `fresh-p137-d4`, `fresh-p149-d3`, `fresh-p157-d5`, `fresh-p163-d6`, `fresh-p173-d6`) across `candidate`, `low-x`, and `hash-x`, `qq-horner-gcd` will return **0** undetermined systems, **0** root-set or signed-witness discrepancies, and **0** RREF rank or recovered-logarithm discrepancies relative to `degree-preserving-four-branch-sharing` and `same-base-dense` `[pcc:unverified]`.
- **Falsifier:** Any single target (distinct secant, tangent doubling $x=z$, vertical/zero-slope $m=0$, or zero-leading $A_h(0)=0$) where `qq-horner-gcd` misses a valid root or emits a spurious root falsifies P1 `[pcc:unverified]`.

## P2 — Non-enumerative split-graph solve speedup and `w ∈ {0, 0.1, 1}` native-work invariance

- **Prediction:** Because `qq-horner-gcd` replaces four 3-variable F4 + FGLM runs with a single shared Horner division $h(T) \bmod Q_m(T)$ ($\deg_m \le 2d-2$), two same-sign univariate GCDs, and one joint opposite-sign univariate GCD:
  1. On every `candidate` split-graph cell with $d \ge 3$ (`fp83-d3`, `fp101-d4`, `fp127-d5`, `fresh-p131-d3`, `fresh-p137-d4`, `fresh-p149-d3`, `fresh-p157-d5`, `fresh-p163-d6`, `fresh-p173-d6`), `qq-horner-gcd` will reduce total `charged_field_ops` by at least **`5x`** (`ratio <= 0.20x`) relative to `degree-preserving-four-branch-sharing` and at least **`6x`** (`ratio <= 0.167x`) relative to `same-base-dense`, with the ratio improving monotonically as $d$ grows from $3$ to $6$ `[pcc:unverified]`.
  2. Across all weights $w \in \{0, 0.1, 1\}$ in the native-bookkeeping band $C(w) = \text{charged\_field\_ops} + w \cdot \text{native\_bookkeeping\_ops}$, no order reversal will occur (`qq-horner-gcd < degree-preserving-four-branch-sharing < same-base-dense` on every $d \ge 3$ `candidate` cell) `[pcc:unverified]`.
- **Falsifier:** Any $d \ge 3$ `candidate` cell where `qq-horner-gcd / degree-preserving-four-branch-sharing > 0.25x` or where $w = 1$ reverses the ordering falsifies P2 `[pcc:unverified]`.

## P3 — Genuine split-graph geometric advantage (`H2` preserved without point-list enumeration)

- **Prediction:** Unlike the December triangular point-list pass (`crypto:research/prime_split_graph_triangular_20261210`, which collapsed candidate and nongraph controls to identical $O(|F|)$ scans), `qq-horner-gcd` uses polynomial remainder degree $2d-2$ via $\deg h = d$ on split-graph `candidate` bases versus degree $4d-2$ via $\deg F_W = 2d$ on matched-size (`|W| = 2d`) nongraph `low-x` and `hash-x` controls. Consequently:
  1. On every $d \ge 3$ fresh cell, `qq-horner-gcd` on `candidate` will strictly beat `qq-horner-gcd` on `low-x` and `hash-x` (`candidate / control <= 0.65x` in `charged_field_ops`) `[pcc:unverified]`.
  2. Even on nongraph `low-x` and `hash-x` controls (where `degree-preserving-four-branch-sharing` previously lost `1.35x–1.85x` to `same-base-dense`), `qq-horner-gcd` via $F_W(T) \bmod Q_m(T)$ will beat `same-base-dense` (`<= 0.50x` for $d \ge 3$) `[pcc:unverified]`.
- **Falsifier:** Candidate failing to beat matched-size nongraph controls under `qq-horner-gcd` (`candidate / control >= 0.90x`) falsifies P3 `[pcc:unverified]`.

## P4 — Prym pushforward multiplicity collapse, QR target-lift loss, and dual-projection rank invariance

- **Prediction:**
  1. **Bielliptic genus-2 Prym pushforward ($C_t: y^2 = f(u^2+t) \to E$):** Random trial targets $R = [a]G + [b]Q$ fail to lift to $C_t(\mathbb{F}_p)$ on approximately **$50\%$** of trials ($X_R - t \notin (\mathbb{F}_p)^2$, within `[0.35, 0.65]` on finite toy curves); $L(3H)$ subset interpolation suffers multi-witness divisor collapse (`multiplicity_collapse_factor > 1.5x`); and every pushed-forward relation lies inside the ordinary $\mathbb{F}_r$-relation space of $E(\mathbb{F}_p)$ (`rank_gain_over_direct_E = 0`) at higher `charged_field_ops` per independent relation than direct `qq-horner-gcd` `[pcc:unverified]`.
  2. **Bielliptic genus-3 plane-quartic Prym line pushforward ($C_4: v^4 = f(x) \to E$):** Target lift availability is restricted to $y_R \in (\mathbb{F}_p)^2$ ($\approx 50\%$ of affine points), every pushed-forward line relation is equivalent to a square-parabola $y = \beta^{-2}(\alpha x + \gamma)^2$ section on $E(\mathbb{F}_p)$ (`rank_gain_over_direct_E = 0`), and costs strictly more `charged_field_ops` per independent relation than direct `qq-horner-gcd` `[pcc:unverified]`.
  3. **Frey–Kani $(2,2)$-glued dual projection:** Dual pushforwards $(f_{1*}, f_{2*})$ of principal divisors on $C$ produce identical integer coefficient matrices $M^{(1)} = M^{(2)}$ (`dual_projection_matrix_rank_delta = 0`) acting on two disjoint factor-base unknown vectors unless restricted to the $(B/p)^2$-sparse joint preimage `[pcc:unverified]`.
- **Falsifier:** Any Prym pushforward arm producing higher $\mathbb{F}_r$-rank than the direct $E(\mathbb{F}_p)$ factor-base relation space or lower `charged_field_ops` per independent relation than `qq-horner-gcd` falsifies P4 `[pcc:unverified]`.

## P5 — End-to-end coordinate-only DLP speedup over F4 IC and honest distance to matched Pollard $\rho$

- **Prediction:** On exhaustive coordinate-only `eval_point(E, G, Q)` across all $r - 1 = 136$ nonzero scalars on `fresh-p131-d3` (and on the 16-target `probe-p1009-d5` scaling probe), `ic-qq-horner-gcd` will recover **100%** of secret scalars (`136/136` and `16/16`), reduce end-to-end IC `charged_field_ops` by at least **`5x`** relative to `ic-degree-preserving-f4` and `ic-same-base-dense-f4`, while remaining **above parity (`> 1.0x`)** against matched same-target negation Pollard $\rho$ because arity-$2$ decomposition probability scales as $\binom{2d}{2}/\#E(\mathbb{F}_p) = \Theta(d^2/p)$ `[pcc:unverified]`.
- **Falsifier:** Any wrong scalar recovery (`< 100%`), `< 3x` end-to-end IC field-op reduction over F4 IC, or an unsubstantiated sub-$\rho$ claim falsifies P5 `[pcc:unverified]`.
