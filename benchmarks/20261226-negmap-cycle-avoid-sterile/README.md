# Cycle-avoidance: isolated bug cost vs detection scope (corrected #3102)

A controlled **five-arm** single-walk full-table Pollard rho study on generic
prime-order curves, 1024 instances per size over 16–22 bits, every recovered
log verified `[recovered]·G == Q` (all five arms). Unit `S = ops / √N`.

The arms separate the two changes that the first redo conflated (per a tier-2
review):

| arm | avoidance rule |
|:--|:--|
| `base` | fold off |
| `neg` | fold on, no avoidance |
| `bounded_point` | #3102's buggy rule: escape any 2-/4-back point match (dodges fruitful solves) |
| `bounded_sterile` | the fix at the **same** 2-/4-back scope: escape only a same-`b` (sterile) match |
| `avoid` | full-table: escape any sterile collision — an **idealized oracle** |

`bounded_point` vs `bounded_sterile` is the pure bug cost (same detection
scope, buggy vs fixed); `bounded_sterile` vs `avoid` is the detection-scope
effect.

## Result (paired geomean, 95% bootstrap CI)

- **Invariant:** `bounded_point` has **26 spurious fires** (`avoided>0` while
  `neg` never restarts — the dodged solves); `bounded_sterile` and `avoid`
  have **0**. Recovery: 0 disagreements across all five arms.
- **#3102 reproduced:** `neg/bounded_point = 1.0046 [0.9985, 1.0110]` — CI
  includes 1.0, matching #3102's reported null exactly.
- **The fix is significant:** `neg/bounded_sterile = 1.0102 [1.0043, 1.0161]`
  — CI excludes 1.0. Fixing the sterility check *at #3102's own bounded scope*
  moves the result from non-significant to a real ~1% op reduction.
- **Pure bug cost:** `bounded_point/bounded_sterile = 1.0056 [1.0032, 1.0085]`
  — the buggy point-only trigger is ~0.56% more expensive (the dodged solves).
- **Detection scope adds essentially nothing:** `bounded_sterile/avoid =
  1.0004 [0.9992, 1.0016]` — CI includes 1.0, even though the full table
  drives restarts to 0 (`neg` 782 → `bounded_sterile` 48 → `avoid` 0).

**Conclusion.** The ~1% recovery is attributable to the **correctness fix at a
realistic bounded 2-/4-back scope**, *not* to the idealized full-table oracle
(which is not realizable in a distinguished-point rho and contributes nothing
measurable here). #3102's "no change" was the bug dragging a genuine ~1%
effect below significance. This is consistent with #3099: fruitless-cycle
restarts are a real but minor cost, not the dominant √2-shortfall mechanism.

## Caveats

- **Restart-cost dependence.** The saving is avoided restarts, each paying a
  fresh `a·G + b·Q` (two scalar mults, `O(log N)`, charged). A cheaper restart
  strategy would shrink the figure; it is specific to this harness.
- Toy-tier 16–22-bit walk-kernel; group additions only (step-table build
  excluded, not wall time); generic random non-M31 curves; warm walk, not cold
  rho. Each row carries `fp` (curve+target fingerprint) and all five solvers'
  returned logs. `render.py` needs `reportlab` only for `report.pdf`.
  `[pcc:unverified]`.
