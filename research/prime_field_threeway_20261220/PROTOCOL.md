# Protocol: Three-Way Charged Comparison of Prime-Field Relation-Solving Families (`THREEWAY-20261220`)

- **Study ID:** `THREEWAY-20261220`
- **Branch:** `research/prime-threeway-20261220`
- **Origin:** `THREEWAY` (`isogeny-labs/cryptanalysis#2996`, `research/prime_field_open_leads_registry_20261217/EXPERIMENTS/THREEWAY.md`).
- **Standing:** Public synthetic toy curves only (`p in {100003, 131071, 262147}`). Every empirical count, ratio, and cost metric carries `[pcc:unverified]`. No `PCC-*` identifier is minted. Generic k-SUM / MITM is strictly labelled as a generic non-IC reference and never ranked as an algebraic index-calculus speedup.

## 1. Research question

On 10 frozen ordinary prime-order elliptic curves over prime fields `F_p` (`p in {100003, 131071, 262147}`), which of the three relation-finding families gives the cheapest exact decomposition per target under one common fully-charged field-operation ledger (setup + queries + witness verification):

1. **Family 1 (Structural algebraic):** split-graph `m = 4` pair-shift `qq-horner-pseudogcd` over a degree-`d` split-graph factor base `FB` of size `B = 2d` (`d = 6`, `B = 12`).
2. **Family 2 (Descent / cover / weak-class applicability screen):** exact programmatic eligibility check for anomalous (`n = p`), CM `j in {0, 1728}`, rational 2-torsion (`2 | n` for `(2,2)`-gluing), small embedding degree (`r | p^k - 1` for `k <= 6`), and prime-field trace/subfield conditions (`t = 0` supersingular, `t = 1` anomalous, `t = 2`, extension degree `1`).
3. **Family 3 (Generic non-IC reference — k-SUM / MITM pair table):** fully charged pair-table decomposition at the identical factor base `FB` (`B = 2d = 12`) and arity `m = 4`, plus an **A/A copy** of Family 3 on the identical instances.
4. **Reference (Matched plain Pollard rho):** `solve_rho_plain_brent` (20-partition additive walk, Brent cycle detection, no negation map) on the identical curves and targets, solving the full ECDLP `[k]G = Q` end-to-end.

## 2. Frozen instances (`SEEDS.json`)

- **Primes:** `p in {100003, 131071, 262147}` (4 curves at `100003`, 3 at `131071`, 3 at `262147`; 10 curves total).
- **Curve selection rule:** Deterministic scan over `y^2 = x^3 + 3x + b` (`a = 3`, smallest `b >= 1`) selecting curves with `4a^3 + 27b^2 != 0 (mod p)`, `j != 0, 1728`, exact group order `n = #E(F_p)` checked by BSGS within the Hasse interval, `n` prime (deterministic Miller-Rabin), and `n != p` (ordinary, non-anomalous).
- **Generator and targets:** Smallest affine point `G = (x, y)` with smallest `x >= 0` and smallest `y` (`[n]G = O`). For each curve, `10` deterministic seeded targets `Q_i = [k_i]G` (`k_i in [2, n - 2]`, generated from `root_seed` in `SEEDS.json`) are evaluated across all arms (`100` targets total).
- **Shared factor base:** For each curve, one deterministic split-graph polynomial `h(T)` of degree `d = 6` is found such that `h(T)^2 - (T^3 + 3T + b)` splits into `B = 2d = 12` distinct `F_p`-roots `x_1, ..., x_12`, defining `FB = {P_j = (x_j, h(x_j))}_{j=1}^{12}`. Both Family 1 and Family 3 (and Family 3 A/A) use this exact `FB`.

## 3. Unified fully-charged cost ledger

All arms and the Pollard rho reference execute inside one standalone zero-dependency Rust binary (`#![forbid(unsafe_code)]`, pure `std`) sharing a single counted `FieldCtx` that tallies every field multiplication (`muls`), addition/subtraction/negation (`adds`), and inversion (`invs`) over `F_p`:

- **Primary metric:** `charged_field_ops = muls + adds + invs` (unweighted total field ops), decomposed into `setup_ops`, `query_ops`, and `verify_ops`.
- **Sensitivity metric:** `weighted_field_ops = muls + adds + 10 * invs` (to check ranking invariance under inversion-heavy cost models).
- **Per-target relation cost (Families 1 and 3):** `cold_ops_per_target = (setup_ops + sum(query_ops) + sum(verify_ops)) / n_targets` and `amortized_ops_per_target = (sum(query_ops) + sum(verify_ops)) / n_targets`.
- **End-to-end IC lower bound vs Pollard rho:** `ic_e2e_lower_bound = setup_ops + (B + 1) * amortized_ops_per_target` (strict lower bound excluding linear algebra and duplicate relations), compared against `rho_ops_per_target` (full end-to-end DLP recovery `[k]G = Q` including walk table setup and scalar verification).

## 4. Controls and accounting checks

- **Curve & order check:** BSGS order check, primality test, `[n]G == O`, `j != 0, 1728`, `n != p` checked on 10/10 curves.
- **Exact decomposition witness check:** Every relation returned by Family 1, Family 3, and Family 3 A/A is independently checked on `E(F_p)`: `sum_{i=1}^4 s_i P_{j_i} == R_t` with `R_t = Q + [t]G`; `0` invalid witnesses allowed.
- **Exact algebraic bijection unit test:** On small `d` (`d = 3, 4`), `qq-horner-pseudogcd` (`m = 2`) is cross-checked exhaustively against the full `FB` pair table with `0` missed solutions and `0` false positives.
- **Weak-class screen positive control:** Unit tests confirm Family 2 flags planted anomalous (`n = p`), CM (`j = 0`, `j = 1728`), rational 2-torsion (`2 | n`), and small embedding degree (`k <= 6`) curves.
- **A/A control:** Family 3 A/A executes an independent copy of the generic k-SUM MITM arm on identical curves and targets; exact parity (`ratio = 1.0000`, `0` drift) is required.
- **Rho scalar verification:** Every `solve_rho_plain_brent` solve checks `[k_hat]G == Q`; `100/100` exact recoveries required.

## 5. Decision rule

- Record the exact per-curve ranking of Families 1, 2, 3 (generic non-IC reference), and the Pollard rho reference under `cold_ops_per_target`, `amortized_ops_per_target`, and `ic_e2e_lower_bound` vs `rho_ops_per_target`.
- **No exponent claim** is made; this is a fixed-parameter charged head-to-head comparison.
- **Falsifier:** If Family 1 (structural algebraic) or Family 2 (descent/cover) is cheaper per relation than Family 3 (generic k-SUM) on `>= 2` of the 10 ordinary instances, stop and report the falsifier as an open lead.
