# Protocol: Prime-Field Factor-Base Construction Normal Form (`CONSTR-NF-20261220`)

- **Study ID:** `CONSTR-NF-20261220`
- **Branch:** `research/prime-constr-nf-20261220`
- **Origin:** `LEAD-ICP-construction-normal-form` (`CONSTR-NF`, registry `research/prime_field_open_leads_registry_20261217/EXPERIMENTS/CONSTR-NF.md`).
- **Standing:** Public synthetic toy curves only (`p in {12289, 65537}`). Every empirical count and yield ratio carries `[pcc:unverified]`. No `PCC-*` identifier is minted (no coordinate-input ECDLP solver is built).

## 1. Research question

Across the catalogued prime-field factor-base constructions — small-`x` interval, shifted `x`-interval, Kummer `mu_N`, Kummer coset `c * mu_N`, Mobius-Kummer `(a u + b)/(c u + d)`, Dickson `T_d` image, split-graph `y = h(x)`, and random subset — on ordinary prime-order curves `y^2 = x^3 + 3x + b` at `p in {12289, 65537}`, how many distinct `PGL_2(F_p)`-and-curve-isomorphism normal forms exist, and do distinct normal forms exhibit distinct arity-3 decomposition yield at matched on-curve size `B`?

## 2. Instances (frozen before any measurement)

- **Primes:** `p in {12289, 65537}` (`p - 1 = 12288 = 2^12 * 3` and `p - 1 = 65536 = 2^16`).
- **Curves:** For each prime `p`, select the smallest integer `b >= 1` such that `E: y^2 = x^3 + 3x + b` over `F_p` is nonsingular (`4*3^3 + 27*b^2 != 0 mod p`), ordinary and non-special (`j != 0, 1728`, `n != p`), and has prime group order `n = |E(F_p)|`.
- **Ambient set size `M`:** `M = 48` at `p = 12289` (`4M = 192 | p - 1`) and `M = 64` at `p = 65537` (`4M = 256 | p - 1`).
- **Seeds:** Frozen in `SEEDS.json` (`experiment-seeds/v1`, `10` seeds per parameterized construction and random baseline).

## 3. Constructions and normal-form equivalence

We evaluate `7` structured factor-base constructions plus `1` random baseline:

1. **`interval`:** Ambient `x`-set `S = {0, 1, ..., M - 1}` (negation-closed on `E`).
2. **`shifted-interval`:** Ambient `x`-set `S = {c_0, c_0 + 1, ..., c_0 + M - 1}` for seeded `c_0 in F_p^*` (`10` seeds, negation-closed on `E`).
3. **`kummer`:** Ambient `x`-set `S = mu_M = {x in F_p^* : x^M = 1}` (negation-closed on `E`).
4. **`kummer-coset`:** Ambient `x`-set `S = c * mu_M` for seeded `c in F_p^*` (`10` seeds, negation-closed on `E`).
5. **`mobius-kummer`:** Ambient `x`-set `S = {(a u + b)/(c u + d) : u in mu_M}` for seeded `[[a, b], [c, d]] in PGL_2(F_p)` with no pole on `mu_M` (`10` seeds, negation-closed on `E`).
6. **`dickson`:** Ambient `x`-set `S = {x in F_p : T_M(x) = 0} = {u + u^-1 : u^{2M} = -1}` (degree-`M` Dickson/Chebyshev image of the primitive coset of `mu_{4M}`, exact size `M`, negation-closed on `E`).
7. **`split-graph`:** One-sided graph section `F_split = {(x, y) in E(F_p) : y = h(x)}` taking a single canonical sign (`1 <= y <= (p - 1)/2`) per `x`-coordinate over `2B` on-curve `x`-coordinates starting from a seeded offset (`10` seeds; NOT negation-closed on `E`).
8. **`random` (baseline control):** Uniformly random seeded subsets of `F_p` of size `M` for normal-form checks, and uniformly random seeded on-curve factor bases of exact matched size `B` (`2B` signed points) for arity-3 yield (`10` seeds).

### Normal-form equivalence relation

Two constructions `(E_1, S_1, neg_closed_1)` and `(E_2, S_2, neg_closed_2)` are equivalent under `(PGL_2(F_p) on x, curve scaling (x, y) -> (u^2 x, u^3 y), sign (x, y) -> (x, -y))` if and only if:
- `E_1` and `E_2` lie in the same curve scaling isomorphism class (checked via `j(E_1) == j(E_2)` and scaling witness `u`),
- `neg_closed_1 == neg_closed_2` (sign-symmetry invariant), and
- For negation-closed `x`-sets `S_1, S_2 subset P^1(F_p)` of equal cardinality `M >= 4`, their exact canonical `PGL_2(F_p)` normal forms coincide:
  `NF(S) := min_{(x_0, x_1, x_inf) distinct in S} sort({ [(x - x_0)(x_1 - x_inf)] / [(x - x_inf)(x_1 - x_0)] : x in S })`.
We also record the exact projective automorphism group order `|Aut_{PGL_2}(S)|` (count of ordered triples achieving `NF(S)`).

## 4. Arity-3 decomposition yield at matched on-curve size `B`

- For each prime `p`, let `B` be the matched on-curve `x`-coordinate count: the minimum on-curve count `|S cap E_x|` across the six negation-closed structured constructions (taking the minimum over all seeds of `shifted-interval`, `kummer-coset`, and `mobius-kummer`, capped if needed so every construction has at least `B` on-curve `x`-coordinates).
- Each negation-closed factor base `F` consists of the first `B` on-curve `x`-coordinates of `S` in canonical sorted order, together with both signs `(x, +-y)`, giving exact point count `|F| = 2B`.
- Each `split-graph` factor base `F_split` consists of `2B` on-curve points `(x, y)` with `1 <= y <= (p - 1)/2`, giving the exact same on-curve point count `|F_split| = 2B`.
- **Metric (`yield_3`):** Exact fraction of all `n = |E(F_p)|` group elements `R in E(F_p)` admitting a non-cancelling arity-3 decomposition `P_1 + P_2 + P_3 = R` with `P_1, P_2, P_3 in F` and `P_i + P_j != O` for all `i != j`. Computed exhaustively over all unordered triples `{P_1, P_2, P_3}` of `F` in the same Rust binary, charging group additions and field multiplications/inversions uniformly.

## 5. Controls

- **Curve-scaling positive control:** Map `(E, F)` via `(x, y) -> (u^2 x, u^3 y)` for a seeded `u in F_p^* \ {+-1}` to `E_u: Y^2 = X^3 + (u^4 A) X + (u^6 b)`. Verify `j(E_u) == j(E)`, `NF(u^2 * S) == NF(S)`, and bit-identical `yield_3` (`0` discrepancy).
- **Group-law integrity control:** Every point in every factor base and every sampled decomposition is checked on `E(F_p)` with `0` curve-equation or group-addition violations.
- **A/A control:** Compare two independent 5-seed halves of the `10`-seed `random` baseline; relative difference must be `<= 2%`.

## 6. Decision rule

- **Collapse & yield-parity closure:** P1 holds (`<= 4` distinct equivalence classes among the 7 structured constructions, with `{kummer, kummer-coset, mobius-kummer}` in one exact `PGL_2` orbit), P2 holds (all classes within `+-5%` of random `yield_3` at matched `B`), all controls pass, and `lean/NormalForm.lean` compiles with `0 sorry` and standard axioms only.
- **Open lead (falsifier fired):** Two distinct normal forms differ in arity-3 yield by `>= 25%` at matched on-curve size `B` on both primes (`p = 12289` and `p = 65537`); stop and flag as `OPEN LEAD`.

## 7. Lean 4 obligation

`lean/NormalForm.lean` (core Lean 4, zero external dependencies, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only):
1. Formalize that the curve scaling isomorphism `(x, y) -> (u^2 x, u^3 y)` maps any point `(x, y)` on `y^2 = x^3 + A x + B` onto a point `(X, Y)` on `Y^2 = X^3 + (u^4 A) X + (u^6 B)` over any commutative ring `R` `[pcc:unverified]`.
2. Formalize that the discriminant scales by `u^12` (`4 (u^4 A)^3 + 27 (u^6 B)^2 = u^12 (4 A^3 + 27 B^2)`) and that the `j`-invariant `1728 * 4 A^3 / (4 A^3 + 27 B^2)` is invariant under scaling in denominator-cleared cross-multiplied form `[pcc:unverified]`:
   `(1728 * 4 * (u^4 * A)^3) * (4 * A^3 + 27 * B^2) = (1728 * 4 * A^3) * (4 * (u^4 * A)^3 + 27 * (u^6 * B)^2)`.
