# Protocol: Semaev `S_3` Quadratic Root-Finding vs Batched `x`-Addition MITM Join (`S3-BATCH-ROOT-VS-MITM-20261222`)

- **Study ID:** `S3-BATCH-ROOT-VS-MITM-20261222`
- **Branch:** `research/prime-s3-batch-root-vs-mitm-20261222`
- **Standing:** Public synthetic ordinary (`j != 0, 1728`) prime-order curves over `F_p` at `p in {16, 18, 20}` bits. Every empirical count, ratio, exponent, or finding carries `[pcc:unverified]`. Zero `PCC-*` identifiers are minted.

## 1. Research question

Over a prime field `F_p`, Semaev's third summation polynomial `S_3(x_1, x_2, x_3) = 0` on a short Weierstrass curve `E: y^2 = x^3 + a x + b` is quadratic in `x_3`:

```
A(x_1, x_2) x_3^2 + B(x_1, x_2) x_3 + C(x_1, x_2) = 0
A = (x_1 - x_2)^2
B = -2 * ((x_1 + x_2) * (x_1 * x_2 + a) + 2 * b)
C = (x_1 * x_2 - a)^2 - 4 * b * (x_1 + x_2)
```

with discriminant `Delta(x_1, x_2) = B^2 - 4 A C = 16 * (x_1^3 + a x_1 + b) * (x_2^3 + a x_2 + b) = 16 y_1^2 y_2^2`.

We benchmark four cold ECDLP solvers (`[k]G == Q`) on identical ordinary (`j != 0, 1728`) prime-order curves at `p in {16, 18, 20}` bits across two independent streams (Stream A and blind Stream A'):

1. **`s3_ec_add_hash`**: Direct EC addition + hash lookup. Build factor base `B` of size `m = ceil(2 * p^(1/3))`. For each shift `R = [u]G + [v]Q`, compute `x_3 = x(R + P_1 + P_2)` using Montgomery-batched inversion (batch size 64) and test `x_3 in x(B)`.
2. **`s3_semaev_quad`**: Semaev `S_3` quadratic polynomial evaluation + Tonelli–Shanks. For each shift `R`, compute `Q_1 = R + P_1` (affine) and for pairs `(Q_1.x, P_2.x)` with `Q_1.x != P_2.x`, evaluate `A, B, C` and `Delta = B^2 - 4AC`. Only when `Delta` is a quadratic residue (Euler criterion) extract `sqrt(Delta)` via Tonelli–Shanks to recover both roots `X_+ , X_-` without using point `y`-coordinates during search, then test `X_+, X_- in x(B)`.
3. **`s3_mitm_join`**: Symmetric pair-table `2`-sum MITM join. Precompute the hash table `T` of all `x(P_1 + P_2)` and `x(P_1 - P_2)` for `P_1, P_2 in B` using Montgomery-batched inversion (batch size 64). For each shift `R = [u]G + [v]Q`, compute `x(R - P_3)` (batched inversion) for `P_3 in B` and probe `T`.
4. **`cyclefree_pollard_rho`**: `W = 16` r-adding walk baseline with deterministic partition function and cycle-free distinguished-point collision recovery.

All three `S_3` arms collect linearly independent relations modulo the prime curve order `n` until rank reaches `m + 1` (solving the `m + 1` unknowns: `m` factor-base discrete logs plus `k = log_G Q`), solve via exact Gaussian elimination over `F_n`, and verify `[k]G == Q`.

## 2. Bit sizes, streams, and curve selection

- **Field sizes:** `p in {16, 18, 20}` bits (exact prime `p` chosen deterministically from `SEEDS.json`).
- **Curves:** Ordinary (`j != 0, 1728`, i.e., `a != 0` and `b != 0` and `4a^3 + 27b^2 != 0`), prime group order `n = #E(F_p)` (`n != p`), non-2-torsion base point `G` of order `n`, and planted target `Q = [k]G` with `k` derived from the stream seed.
- **Streams:**
  - Stream A: 4 curves/instances per bit size (12 instances total).
  - Stream A': 4 independent curves/instances per bit size with a disjoint seed (12 instances total).
- **Compute budget:** `< 90 s` total wall clock for both streams combined.

## 3. Metrics

For every cold solve instance and every arm:
- `wall_ns`: monotonic wall-clock nanoseconds for the complete cold solve (setup + search + relation verification + linear algebra).
- `muls`, `sqrs`, `invs`: exact `F_p` multiplication, squaring, and inversion counts.
- `ops30`: `muls + sqrs + 30 * invs`.
- `relations`: verified linear relations emitted (0 for `cyclefree_pollard_rho`).
- `rels_per_sec`: `relations / (wall_ns * 1e-9)`.
- `verified`: boolean check that recovered `k` satisfies `[k]G == Q` (must be `100%` true across all arms and streams).

## 4. Controls

- **Exact `[k]G == Q` verification:** `100%` pass rate required on all 96 cold solves (2 streams x 3 bit sizes x 4 instances x 4 arms).
- **Cross-arm factor-base parity:** On every curve instance, all three `S_3` arms use the exact same factor base `B` and the exact same shift sequence `R = [u]G + [v]Q` seed.
- **Independent Stream A' replay:** Stream A' uses disjoint primes/curves/targets from Stream A.

## 5. Frozen falsifier

The null ordering hypothesis (`cyclefree_pollard_rho` fastest, `s3_mitm_join` fastest among `S_3` arms) is **falsified** if, with `100%` `[x]G == Q`:

> `s3_semaev_quad` or `s3_ec_add_hash` beats `s3_mitm_join` in cold total `ns/solve` AND `ops30` at `p = 20` bits OR any `S_3` arm beats `cyclefree_pollard_rho` at `p = 20` bits with `100%` `[x]G == Q`.

## 6. Lean 4 proof obligation

`lean/S3Vieta.lean` (core Lean 4 `v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only):
- Prove the exact Semaev `S_3` quadratic symmetry identities and Vieta sum-and-product identities for elliptic curve addition on `y^2 = x^3 + a x + b` over any commutative ring `R`, including the discriminant identity `B^2 - 4AC = 16 y_1^2 y_2^2`.
