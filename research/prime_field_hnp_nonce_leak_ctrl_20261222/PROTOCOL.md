# Protocol: Synthetic Prime-Field HNP Nonce-Leakage LLL Control (`HNP-NONCE-LEAK-CONTROL-20261222`)

- **Study ID:** `HNP-NONCE-LEAK-CONTROL-20261222`
- **Branch:** `research/prime-hnp-nonce-leak-ctrl-20261222`
- **Standing:** Strictly synthetic toy prime-order curves (`32`-bit and `48`-bit, public parameters only, zero real keys). Every empirical count, ratio, exponent, or finding carries `[pcc:unverified]`. Zero `PCC-*` identifiers are minted.

## 1. Research question

Across `106` blind coordinate-only prime-order ECDLP PRs, zero sub-rho algorithms were found `[pcc:unverified]`. This study builds a standalone zero-dependency **Hidden Number Problem (HNP) lattice solver (Kannan embedding + LLL)** over `i128` for synthetic ECDSA signatures with **controlled MSB nonce leakage `l in {0, 1, 2, 3, 4, 6, 8}` bits**, validating that our lattice pipeline recovers exact private scalars `[d]G == Q` when algebraic nonce bias exists, while yielding `0%` recovery on unbiased `l = 0` controls (zero false positives) and contrasting directly with a measured `cyclefree_pollard_rho` blind baseline.

## 2. Public synthetic prime-order curves

Both curves are short Weierstrass `E(F_p): y^2 = x^3 + a x + b (mod p)` of prime order `n = #E(F_p)` (`a != 0, b != 0`), with verified generator `[n]G = O` (CM discriminant `-19`, non-2-torsion):

| Label | `p` | `a` | `b` | `n` (prime order) | `G = (x, y)` | `bitlen(n)` |
| --- | --- | --- | --- | --- | --- | --- |
| `toy32` | `4294967111` | `4294959663` | `247646` | `4294866787` | `(1, 3619403276)` | `32` |
| `toy48` | `281474976700667` | `281474976700059` | `5776` | `281474966277431` | `(8, 236750312321278)` | `48` |

## 3. HNP instance construction and Kannan-embedding lattice

For a trial with secret scalar `d in [1, n - 1]` and public key `Q = [d]G`, generate `d_sig` synthetic ECDSA signatures `(r_i, s_i, z_i)`:
- Message hash `z_i in [1, n - 1]` drawn from a seeded SplitMix64 PRNG.
- Nonce `k_i`:
  - For `l = 0` (unbiased null control): `k_i` uniform in `[1, n - 1]`.
  - For `l > 0` (MSB-leaked control): `k_i` uniform in `[1, min(n, 2^(N - l)) - 1]`, where `N = bitlen(n)`, so the top `l` bits of `k_i` are known to be `0`.
- `R_i = [k_i]G`, `r_i = R_i.x mod n`, `s_i = k_i^-1 * (z_i + r_i * d) mod n` (retrying if `r_i == 0` or `s_i == 0`).
- Every signature is asserted to satisfy `[s_i^-1 * z_i]G + [s_i^-1 * r_i]Q == R_i`.

Let `t_i = (s_i^-1 * r_i) mod n`, `a_i = (s_i^-1 * z_i) mod n`, midpoint `K = floor(2^(N - l - 1))` (with `K = floor(n / 2)` for `l = 0`), and `u_i = (a_i - K) mod n`. Define the exact integer scale `S = 2^(l + 1)` and build the `(d_sig + 2) x (d_sig + 2)` Kannan-embedding lattice basis over `i128`:
- Rows `0 .. d_sig - 1`: `S * n` on diagonal entry `(i, i)`, `0` elsewhere.
- Row `d_sig` (scalar row): `[S * t_0, ..., S * t_{d_sig - 1}, 1, 0]`.
- Row `d_sig + 1` (embedding row): `[S * u_0, ..., S * u_{d_sig - 1}, 0, n]`.

The exact HNP relation `s_i * k_i - z_i - r_i * d ≡ 0 (mod n)` implies there exist integers `q_i` such that the target vector
`v = (S * (k_0 - K), ..., S * (k_{d_sig - 1} - K), d, n)`
lies in this lattice, with `|S * (k_i - K)| <= n`, `|d| < n`, and `|v_{d_sig + 1}| = n`.

## 4. Solver and baseline

- **HNP LLL solver:** Exact unimodular `i128` basis updates (`#![forbid(unsafe_code)]`, checked arithmetic) with double-double (106-bit significand) Gram-Schmidt orthogonalization (`delta = 0.99`). After reduction, every row `v` is scanned for candidate scalars `+-v[d_sig] mod n`, and recovery is counted **if and only if** `[d_hat]G == Q` (exact curve check).
- **Blind baseline (`cyclefree_pollard_rho`):** Zero-dependency cycle-free Pollard's rho (Brent's cycle detection over a deterministic `r`-adding walk on `E(F_p)`) solving blind coordinate-only `(G, Q)` instances without any signatures.

## 5. Experimental matrix and streams

| Curve | `(l, d_sig)` cells | LLL trials per stream | Rho baseline trials per stream |
| --- | --- | --- | --- |
| `toy32` | `(0, 12), (1, 24), (2, 20), (3, 14), (4, 12), (6, 10), (8, 8)` | `40` | `8` |
| `toy48` | `(0, 12), (1, 24), (2, 24), (3, 20), (4, 16), (6, 12), (8, 10)` | `40` | `1` |

Two independent streams are executed: **Stream A** (primary) and **Stream A'** (independent replication with disjoint seed). Total budget: `< 60 s` wall-clock.

## 6. Controls and frozen numeric falsifier

- **Null control (`l = 0`):** Completely unbiased nonces; must yield `0%` lattice recovery.
- **Exact verifier:** `100%` of reported HNP and rho recoveries must satisfy `[d_hat]G == Q`.
- **Stream replication:** Stream A and Stream A' are reported separately and combined.
- **Frozen numeric falsifier:**
  > **`l = 0` unbiased control yields `> 0%` lattice recovery OR `l = 6, 8` biased synthetic control fails to recover `>= 90%` exact scalars `[d]G == Q` at `32` and `48` bits.**

## 7. Lean 4 proof obligation

`lean/HnpLattice.lean` (core Lean 4 `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only):
1. From `s_i * k_i - z_i - r_i * d ≡ 0 (mod n)` and `s_i * s_i_inv ≡ 1 (mod n)`, prove `k_i ≡ t_i * d + a_i (mod n)`.
2. Prove the exact integer witness identity `q_i * n + d * t_i + u_i = k_i - K` and scaled Kannan lattice membership `S * (q_i * n + d * t_i + u_i) = S * (k_i - K)`.
3. Prove the exact embedding coordinates `d * 1 + 1 * 0 = d` and `d * 0 + 1 * n = n` for the linear combination `sum_i q_i r_i + d r_d + r_e`.
