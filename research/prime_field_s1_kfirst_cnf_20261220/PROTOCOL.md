# Protocol: Experiment S1 — `k`-First CNF for Scalar Recovery `Q = [k]G` (`PRIME-S1-KFIRST-CNF-20261220`)

Frozen before any solver run or measurement on branch `research/prime-s1-kfirst-cnf-20261220` `[pcc:unverified]`.

## 1. Research Question

When encoding fixed-base elliptic-curve scalar multiplication `Q = [k]G = sum_{i=0}^{b-1} k_i * (2^i G)` over a small prime field `F_p` (`p in {257, 641}`, scalar bit-lengths `b in {6, 8, 10, 12}`, 3 deterministic seeds per cell) as an exact `w`-bit bit-blasted modular-arithmetic Tseitin CNF passed to CDCL SAT solvers (`/usr/bin/cadical` and `/usr/bin/kissat`, 30 s per-instance timeout) `[pcc:unverified]`, does exposing the scalar bits `k_0..k_{b-1}` as primary decision variables via:

1. `free` — standard Tseitin CNF (baseline),
2. `shadow` — topologically ordered deterministic wire definitions with `k_0..k_{b-1}` placed first as variables `1..b` and clauses emitted in strict forward circuit order,
3. `ordered` — `shadow` plus redundant clauses directly linking `k_0` and `(k_0, k_1)` to the precomputed first-round and second-round accumulator point coordinates,
4. `staged` — fixing the top `j` bits of `k` as unit assumptions for `j in {0, b/2}`,

allow CDCL to recover `k` with `< 2^{0.5 b}` total conflicts, or reduce the fitted exponential scaling exponent `s` in `conflicts ~ 2^{s b}`? Addresses draft #2988 `[pcc:unverified]`.

## 2. Mathematical & CNF Specification

- **Prime fields:** `p = 257` (`w = 9` bits) and `p = 641` (`w = 10` bits).
- **Curve selection:** For each prime `p`, deterministically select the first short Weierstrass curve `E: y^2 = x^3 + A x + B` over `F_p` (`4 A^3 + 27 B^2 != 0 mod p`) with prime group order `r = #E(F_p)` and a deterministic non-identity generator `G in E(F_p)`.
- **Shifted fixed-base scalar multiplication:** Precompute `P_i = [2^i]G` for `i = 0..b-1` and a fixed non-zero offset point `R_0 = [c_0]G` (chosen deterministically per seed so that along the planted scalar `k`, every active addition step `i` with `k_i = 1` satisfies `Acc_i != ±P_i` and `Acc_i != O`). The CNF encodes `Acc_0 = R_0`, `Acc_{i+1} = Acc_i + P_i` if `k_i = 1` else `Acc_i`, and asserts `Acc_b == Q' = R_0 + [k]G`.
- **Exact `w`-bit modular arithmetic gates:**
  - Range constraint `0 <= x < p` on every field wire.
  - Modular addition/subtraction `(a ± b) mod p` via `w+1`-bit ripple-carry add/sub and conditional `±p` reduction.
  - Modular multiplication `a * b == c (mod p)` via exact `2w`-bit schoolbook bit-blasted product `a * b == q * p + c` with `0 <= q, c < p`.
  - Modular inversion relation `dx * inv_dx == 1 (mod p)` gated by `k_i = 1`, with `inv_dx = 0` forced when `k_i = 0` so all internal wires are uniquely determined by `k`.
- **Affine point addition step:** `dx = x_i - P_{i,x}`, `dy = y_i - P_{i,y}`, `dx * inv_dx == 1 (mod p)` (when `k_i = 1`), `lam = dy * inv_dx (mod p)`, `x_add = lam^2 - x_i - P_{i,x} (mod p)`, `y_add = lam * (x_i - x_add) - y_i (mod p)`, followed by a `k_i`-controlled mux selecting `(x_add, y_add)` vs `(x_i, y_i)`.
- **Verification:** On every SAT model returned by CaDiCaL or Kissat, extract the recovered scalar `k_hat` from the `k_0..k_{b-1}` variables and independently verify `[k_hat]G == Q` (and `R_0 + [k_hat]G == Q'`) using direct Rust elliptic-curve arithmetic.

## 3. Experimental Grid & Arms

- **Primes:** `p in {257, 641}` (2 primes).
- **Scalar bit-lengths:** `b in {6, 8, 10, 12}` (4 bit-lengths).
- **Seeds per `(p, b)` cell:** 3 deterministic seeds derived from `SEEDS.json` (`root_seed = 2026122011`).
- **Solvers:** `/usr/bin/cadical` and `/usr/bin/kissat`, 30 s wall-clock timeout per solver invocation.
- **Arms:**
  - `free` (baseline): default Tseitin variable/clause layout.
  - `shadow`: `k_0..k_{b-1}` mapped to DIMACS variables `1..b`, all internal wires and clauses emitted in strict forward topological order.
  - `ordered`: `shadow` plus direct binary/ternary linking clauses from `k_0` to `Acc_1` and from `(k_0, k_1)` to `Acc_2`.
  - `staged_j0` (`j = 0`) and `staged_jhalf` (`j = b/2`): `shadow` with the top `j` bits `k_{b-j}..k_{b-1}` fixed to their planted values as unit clauses.

## 4. Controls & Formal Proof

- **Exactness control:** Every SAT model must satisfy `[k_hat]G == Q` with 0 mismatches (`P3`).
- **Positive control (`staged_jhalf` vs `staged_j0`):** Fixing the top `b/2` bits of `k` must strictly reduce median conflicts at `b = 10, 12` compared to `j = 0`, confirming that the solver is sensitive to genuine scalar-bit information.
- **Negative control (A/A seed consistency):** Across the 3 seeds per `(p, b)` cell, check solver termination rate and conflict spread; any timeout is recorded explicitly as `timeout` and excluded from exact-solve means only if reported alongside total counts.
- **Lean 4 formalization:** Core Lean 4 (`leanprover/lean4:v4.34.1`, zero dependencies, `0 sorry`, standard axioms only) proving that the affine addition equations `lam * (x2 - x1) = y2 - y1`, `x3 = lam^2 - x1 - x2`, `y3 = lam * (x1 - x3) - y1` preserve membership on `y^2 = x^3 + A x + B` whenever `(x1, y1)` and `(x2, y2)` lie on the curve and `x1 != x2`.

## 5. Metrics & Analysis

- Primary metric: CDCL conflict count reported by CaDiCaL (`conflicts:`) and Kissat (`conflicts:`).
- Secondary metrics: decisions, propagations, wall-clock milliseconds, CNF variable count, CNF clause count, exact `[k_hat]G == Q` verification rate.
- Scaling fit: ordinary least squares of `log2(median_conflicts + 1)` against `b` (or `b - j` for `staged`) across `b in {6, 8, 10, 12}` per `(prime, solver, arm)`, yielding fitted exponent `s` in `conflicts ~ 2^{s b}`.
- Effect ratio: `median_conflicts(free) / median_conflicts(arm)` at `b = 10, 12` for `shadow` and `ordered`.

## 6. Claim Ceiling & Reporting Policy

- Toy prime fields (`p in {257, 641}`) and small scalars (`b <= 12`) only.
- No cryptographic security claim on real-world curves (e.g. P-256, Curve25519, secp256k1).
- Every empirical number and claim carries `[pcc:unverified]`. No `PCC-*` identifier is minted.
- Neither `PROTOCOL.md` nor `PREDICTIONS.md` may be edited after the freeze commit.
