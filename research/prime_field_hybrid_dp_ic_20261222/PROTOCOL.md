# Protocol: `HYBRID-DP-IC-20261222`

- **Study ID:** `HYBRID-DP-IC-20261222`
- **Date:** `2026-12-22`
- **Branch:** `research/prime-hybrid-dp-ic-20261222`
- **Status:** FROZEN at Commit 1 (do not edit after Commit 1).

## Question

Does a **hybrid** Distinguished-Point Pollard-rho walk feeding a small `2`-core
factor-base linear system reduce expected `total_ops30` or wall-clock
`ns/solve` compared to pure `cyclefree_pollard_rho` on ordinary
($j \neq 0, 1728$) prime-order elliptic curves at $16, 18, 20, 22$ bits?

## Context & Prior Results

- Pure `cyclefree_pollard_rho` wins at all tested prime-field scales
  (`#3341`, `#3357`, `#3360`).
- Pure `2-core + 1LP` IC beats plain IC by `12.32x–16.97x`
  (`#3251`, `#3273`, `#3341`, `#3357`), yet still loses to rho by
  `17.9x–22.9x` at 24 bits (`#3360`).

## Arms

All arms operate on identical ordinary prime-order short Weierstrass curves
$E/\mathbb{F}_p: y^2 = x^3 + ax + b$ ($j \neq 0, 1728$, $n = |E(\mathbb{F}_p)|$
prime) using the canonical negation map ($y \le p/2$) and a deterministic
16-branch $r$-adding walk ($S_j = \alpha_j G + \beta_j Q$) with `W=16`
Distinguished Points (`x & 0xF == 0`).

1. **`pure_rho`**: Pure `cyclefree_pollard_rho` with `W=16` DP table only.
2. **`hybrid_0.02`**: `W=16` DP table + factor base $B$ of size
   $|B| = \max(2, \lfloor 0.02 \sqrt{n} \rceil)$ stored in a hash table. Every
   walk step checks both the DP table and $B$. Each hit $R = aG + bQ = \pm P_i$
   ($P_i \in B$) inserts the linear equation $a + b k^* \equiv \pm x_i \pmod n$
   into a tiny `2`-core linear system; solving occurs as soon as either a DP
   collision or a factor-base cycle/collision closes with non-singular
   determinant.
3. **`hybrid_0.05`**: Same as `hybrid_0.02` with $|B| = \max(2, \lfloor 0.05 \sqrt{n} \rceil)$.
4. **`hybrid_0.10`**: Same as `hybrid_0.02` with $|B| = \max(2, \lfloor 0.10 \sqrt{n} \rceil)$.
5. **`known_log_0.10`** (diagnostic ceiling only, excluded from falsifier
   claim): Same $|B| = 0.10 \sqrt{n}$ table, except $P_i = s_i G$ is treated as
   having **known** log $s_i$ so a single FB hit solves $k^*$ immediately. This
   empirically upper-bounds any factor-base-assisted walk.

## Cost Accounting

- **`ops30`**: Affine $\mathbb{F}_p$ arithmetic operation count with
  `mul = 1`, `sqr = 1`, `inv = 30`.
- **`total_ops30 = build_ops30 + walk_ops30 + la_ops30`**, where
  `build_ops30` is the exact cost of constructing factor base $B$ (incremental
  EC point additions, `0` for `pure_rho`), `walk_ops30` is the EC arithmetic
  cost during the walk, and `la_ops30` is the scalar/linear-algebra cost.
- **`wall_ns`**: Total wall-clock nanoseconds per solve measured with
  `std::time::Instant`, including factor-base build, hash-table lookups, DP
  table management, and linear-algebra solve.
- **Correctness invariant**: Every solve in every arm and every stream MUST
  independently verify `[x]G == Q` on the curve (`100%` pass rate).

## Scales & Streams

- **Bit sizes:** `16, 18, 20, 22` bits (prime order $n$).
- **Stream A (primary):** 8 distinct ordinary prime-order curves per bit size
  $\times$ 4 random non-zero targets $Q = k^* G$ = 32 solves per bit size
  (128 solves per arm).
- **Stream A' (independent replication):** 8 fresh curves per bit size $\times$
  4 fresh targets = 32 solves per bit size (128 solves per arm).
- **Pooled headline:** Stream A + Stream A' pooled at `20` and `22` bits
  (64 solves per bit size, 128 pooled solves per arm across `20–22` bits).

## Explicit Frozen Falsifier

The hybrid hypothesis is **ACCEPTED** (i.e., the null hypothesis that pure
`cyclefree_pollard_rho` dominates is **FALSIFIED**) **if and only if**:

> Any hybrid arm (`hybrid_0.02`, `hybrid_0.05`, or `hybrid_0.10`) achieves
> **BOTH** `< 0.90x` pooled `total_ops30` **AND** `< 0.92x` pooled wall-clock
> `ns/solve` relative to `pure_rho` at `20–22` bits (including factor-base build
> cost), with `100%` `[x]G == Q` verification.

Otherwise, the verdict is **`negative-for-this-protocol`** (pure
`cyclefree_pollard_rho` remains undefeated).
