# Distinguished-point precomputation time-memory-data tradeoff (toy)

**Date:** 2026-12-26 · **Tier:** toy · `[pcc:unverified]`
**Launcher:** `research/precompute_tmd_20261226/native` (zero-dependency Rust)
**Mirrors:** `suite/src/cryptanalysis/precompute_tmd.rs`
**Raw:** `data/results.json` · **Figure:** `report.svg` (`python3 render.py`)

## Question

For parallel distinguished-point collision search (van Oorschot-Wiener 1999),
how much does **target-independent offline precomputation** `P` cut the
**per-target online** cost `A`, and where is the `sqrt(n)` floor?

Predicted shape: `A ~ min( sqrt(pi*n/2),  c * n / P )`. The first term is the
single-target rho floor; precomputation only helps once `P > sqrt(n)`, after
which `A` falls toward `n/P` and the per-target speedup grows like `P/sqrt(n)`.

## Method

Three independent generic prime-order toy curves (`n ~ 2^20`, anomalous curves
skipped), DP rate `theta = 2^-4`. Each solve is van Oorschot-Wiener **segments**
(fresh `a*G + b*Q` seed walked to a distinguished point, then reseeded with a new
`b`). A segment's DP is matched against the offline table (entries `b = 0`, a hit
solves) and against earlier online segments (different `b`, a repeat DP solves).

- **baseline (matched rho):** empty table -> online self-collision at the floor.
- **precompute arm:** a real offline table of `P` steps (`W` distinct DPs).
- **negative control:** a same-size **sterile** table of fabricated DPs.

Metrics are per-target online steps over 32 planted targets per row, with a
2000-sample bootstrap 95% CI. **Every** recovered log is verified `[d]*G == Q`;
the run exits non-zero if any target is not recovered and verified.

## Result (`all_verified = true`)

| P (offline) | W (DPs) | A (online) | A / floor | speedup vs matched rho | control / floor |
|------------:|--------:|-----------:|----------:|-----------------------:|----------------:|
| ~250        | 16      | ~870-1030  | 0.78-0.91 | 1.0-1.3x               | ~1.0            |
| ~1000       | 64      | ~510-660   | 0.49-0.56 | 1.7-1.9x               | ~1.0            |
| ~4500       | 256     | ~150-270   | 0.13-0.21 | 4.8-7.1x               | ~1.0            |
| ~19000      | 1024    | ~41-62     | 0.04-0.05 | 20-24x                 | ~1.0            |
| ~125000     | 4096    | ~21-29     | 0.017-0.028| **34-61x**            | ~1.0            |

(Per-curve rows and CIs in `data/results.json`.) Reading:

1. **The `sqrt(n)` floor is real.** A tiny table (`P ~ 250 < sqrt(n) ~ 1250`)
   barely helps: `A/floor ~ 0.8`. Precomputation starts paying only once `P`
   passes `sqrt(n)`.
2. **Large precomputation drives the online cost far below the floor**, reaching
   a 34-61x per-target speedup at `P ~ 10^5` (`A ~ 2% of the floor`).
3. **The negative control shows no speedup.** A same-size bogus table leaves the
   online cost at the floor (`control/floor ~ 1.0` at every `P`): the speedup is
   genuine recovery via the real table, not an artifact of a populated hash map.

## Honest limits

- **`A * P` is not a scale-invariant constant** at this toy size. `A*P/n` grows
  from ~0.25 to ~2-6 across the sweep, i.e. `A` falls **sub-linearly** in `P` at
  large `P` (diminishing returns toward the per-segment floor and the online
  self-collision limit). The measured relationship -- strong, monotone,
  floor-respecting -- is reported; the idealized `A*P = n` invariant is **not**
  claimed.
- Toy tier (`n ~ 2^20`), single DP rate, 32 targets/row. This measures the
  *shape* of the tradeoff and its controls; it is not a cost model for ECCp-131.
- The suite-integrated module (`precompute_tmd.rs`) carries the identical logic
  and unit tests; it could not be exercised here because the cryptanalysis suite
  lib does not build on main (multiple unrelated modules broken by concurrent
  merges), so this standalone harness is the runnable artifact.
