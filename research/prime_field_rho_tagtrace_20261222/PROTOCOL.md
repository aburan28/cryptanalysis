# Protocol: RHO-TAGTRACE-VS-BATCHED-20261222

Status: **FROZEN** prior to implementation and measurement.

## 1. Scientific Question

On prime-order elliptic curves $E(\mathbb{F}_p): y^2 = x^3 + ax + b$, does a
Cheon–Hong–Kim-style tag-tracing / lazy-affine $r$-adding distinguished-point
(DP) rho walk (`tag_trace_r_adding`) reduce total charged $\mathbb{F}_p$
operations or wall-clock `ns/solve` by at least 10% compared with
Montgomery-batched affine `r`-adding rho (`plain_dp_rho`), once tag
recomputation, table lookups, and full affine point recovery are charged
fairly? Alongside both, how does PR `#3290`'s shared-inversion `(P + R, P - R)`
walk (`best_of_2_shared_pm`, non-backtracking via `prev_x` and doubling escape
at `db == 0`) compare across the same batch-width grid?

All empirical statements in this study are exploratory and carry
`[pcc:unverified]`; no `PCC-*` identifier is minted.

## 2. Frozen Curve Panel

Three non-anomalous prime-order curves over the exact primes requested:

| Curve | $p$ | bits | $a$ | $b$ | $n = \#E(\mathbb{F}_p)$ | $G$ | `dp_bits` | `r` (steps) |
|---|---:|---:|---:|---:|---:|---|---:|---:|
| `p65537` | 65537 | 17 | 2 | 25 | 65371 | `(2, 13243)` | 4 | 32 |
| `p262147` | 262147 | 19 | 1 | 6 | 262111 | `(2, 4)` | 5 | 32 |
| `p1048583` | 1048583 | 21 | 2 | 22 | 1048799 | `(1, 1048578)` | 6 | 32 |

Each curve satisfies $4a^3 + 27b^2 \not\equiv 0 \pmod{p}$, $n$ prime, $n \ne p$,
and $nG = \mathcal{O}$ (asserted at startup and in unit tests).

## 3. Experimental Grid

- Batch widths: $W \in \{1, 8, 16, 32, 64, 256\}$.
- Matched-seed blind solves per `(curve, W, method)` cell: $n = 200$.
- Total cells: $3 \times 6 \times 3 = 54$ cells ($10{,}800$ blind solves), plus
  an A/A replicate control on `plain_dp_rho` vs `plain_dp_rho` (same seeds,
  different run pass) to bound measurement noise.
- Inversion-weight pricing scenarios: `inv_w` $\in \{10, 30\}$ field
  multiplication equivalents per field inversion $\mathbb{F}_p$.

Every walk is **blind**: the solver receives only $(E, G, Q)$ with $Q = kG$
derived from the seed manifest, never $k$. After collision recovery returns
$\hat{k}$, the harness verifies $\hat{k}G = Q$ (exact blind recovery target:
`100%` `[pcc:unverified]`).

## 4. Methods (All Cycle-Free DP Rho Walks)

All three methods use the same deterministic $r = 32$ adding table
$R_i = u_i G + v_i Q$ derived from the instance seed, the same DP predicate
`(x & ((1 << dp_bits) - 1)) == 0`, and a trail-length cap
`max_trail = 20 * (1 << dp_bits)` that re-seeds any stalled walker to prevent
single-trail cycles.

1. **`plain_dp_rho`:** Maintains $W$ simultaneous affine walkers. Each round
   evaluates $i = h(x_j) \in \{0..31\}$, computes $d_j = rx_i - x_j$, runs one
   Montgomery batch inversion across the $W$ walkers ($3(W-1)$ muls + $1$ inv),
   and completes affine addition ($2M + 1S$ per step). Doubling / infinity
   cases ($d_j = 0$) fall back cleanly to doubling or step rotation.
2. **`tag_trace_r_adding`:** Cheon–Hong–Kim-style tag-tracing / lazy-affine
   $r$-adding walk. Walkers evolve in mixed Jacobian coordinates $(X, Y, Z)$
   between sync boundaries (every `SYNC_INTERVAL = 8` steps) or on DP/miss
   events, avoiding per-step field inversion. A bounded precomputed tag table
   (`TAG_TABLE_SIZE = 4096`) predicts branch transitions; on hits, the walker
   uses the predicted transition and pays mixed Jacobian addition (`8M + 3S`)
   plus lookup (`c_lookup = 1` op-eq) and tag check (`c_tag_recomp = 1` op-eq).
   On misses or sync boundaries, all pending walkers flush through a shared
   Montgomery batch inversion to recover exact affine $(x, y)$, charging full
   recovery inversion and batch multiplications.
3. **`best_of_2_shared_pm`:** Shared-inversion `(P + R, P - R)` walk (PR
   `#3290`). For each walker, $P + R_i$ and $P - R_i$ share the exact same
   denominator $d = rx_i - x$. After one shared Montgomery batch inversion, both
   candidate $x$-coordinates $(x_+, x_-)$ are computed (extra $1M + 1S$). When
   $x = rx_i$ (`db == 0`), a doubling escape advances cleanly. Non-backtracking
   via `prev_x` forbids returning to the immediately preceding $x$-coordinate;
   otherwise the walk selects a DP candidate if present or the smaller
   $x$-coordinate deterministically.

## 5. Accounting Model

For every solve, the harness records exact counts:
- `steps`: total curve walk steps taken across all walkers.
- `f_mul`, `f_sqr`, `f_inv`: exact $\mathbb{F}_p$ multiplications, squarings,
  and inversions performed (including Montgomery batch prefix/suffix muls and
  recovery inversions).
- `tag_lookups`, `tag_hits`, `tag_misses`, `tag_recomputes`, `recoveries`.
- Charged $\mathbb{F}_p$ op-equivalents for $w \in \{10, 30\}$:
  $$\text{ops}(w) = M + S + w \cdot I + \text{tag\_lookups} + \text{tag\_recomputes}.$$
- Wall-clock `ns_total`, `ns_per_step`, `ns_per_solve`.
- Exact blind recovery rate (`recovered / n_solves`).

## 6. Pre-Registered Falsifier

`tag_trace_r_adding` **passes** the falsifier only if it achieves:
- `< 0.90x` total charged $\mathbb{F}_p$ ops per solve vs `plain_dp_rho`
  **OR**
- `< 0.90x` wall-clock `ns/solve` vs `plain_dp_rho`

across **at least 2 of the 3 primes** at batch width **$W \ge 16$** (constant-factor
win; expected scaling exponent remains $0.50$ `[pcc:unverified]`).

Otherwise, the falsifier is **refuted** `[pcc:unverified]` (null / negative result for tag tracing
at batched widths $W \ge 16$).

## 7. Formal Proof & Audit Requirements

- Zero-dependency `#![forbid(unsafe_code)]` Rust crate in `native/`, passing
  `cargo test --release` and `cargo clippy --all-targets -- -D warnings`.
- Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) in
  `lean/TagTraceCost.lean` proving the amortized batch-inversion cost bound
  `c_batch(W) = c_add + c_inv / W` vs tag-tracing `c_tag = c_lookup + c_add + p_miss * c_inv`
  with `0 sorry` and standard axioms only.
- `benchrec.py` record closed `measured` with `commit_dirty: false`.
- `otto_lab/` passing `/home/adamburan/work/otto/bin/otto audit --reverify`
  with exit `0`.
- `REPORT.{md,svg,pdf}` each `< 64 KiB` and `otto lint-prose` clean (`0`).
- Build caches `native/target/` and `lean/.lake/` deleted before final commit.
