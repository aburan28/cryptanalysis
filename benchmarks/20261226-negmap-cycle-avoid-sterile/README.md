# Cycle-avoidance (sterile-only) — corrected redo of closed #3102

Three arms of single-walk full-table Pollard rho on generic prime-order curves
(`base` fold off, `neg` fold on, `avoid` fold on + sterile-collision escape),
1024 instances per size over 16–22 bits, r=32, every recovered log verified
`[recovered]·G == Q` with the group law. Unit `S = group operations / √N`.

## The fix vs #3102

#3102's avoidance fired on any 2-/4-back canonical-point match, which also
dodged **fruitful (solving)** collisions — 26 spurious fires that cost ops and
faked a null. Here the trigger fires **only** when the candidate class is
already in the table with the **same** `b`-coefficient (an imminent *sterile*
collision); a different-`b` candidate is a solve and is always taken. The
`negation_rho_ops_opt` unit test enforces the invariant this guarantees:
`avoid_avoided > 0 ⟹ neg_restarts > 0` (both arms share the rng and walk
identically until the first escape).

## Result

- **Correctness:** 0 spurious fires; avoidance eliminates sterile restarts
  entirely (`avoid_restarts = 0`, vs `neg` 55/95/201/431); all 12288 recovered
  logs (3 arms × 4096) verify `[recovered]·G == Q`.
- **Cost:** pooled paired `neg_ops/avoid_ops` geomean **1.0106 [1.0046,
  1.0167]** (n=4096). The CI **excludes 1.0** — avoidance is a small but
  statistically significant ~1% op-cost reduction. On the 650 instances where
  the arms diverge, the geomean is **1.069** (~7% cheaper there).

This **reverses #3102's "no change"** (1.0046 [0.998, 1.011], CI included 1.0):
that null was an artifact of the bug, whose spurious solve-dodging exactly
cancelled the genuine restart saving.

Consistent with #3099: restarts are not the dominant mechanism of the (small)
√2 shortfall — the √2 is realised to ~98% with or without avoidance — but they
do carry a real ~1% cost that sterile-only avoidance recovers.

## Scope / provenance

Toy-tier 16–22-bit walk-kernel; group additions in the walk only (step-table
build excluded; not wall time); generic random non-M31 curves; warm walk, not
cold rho. Each `data/raw.jsonl` row carries `fp` (curve+target fingerprint; the
run has distinct fp per instance), the three solvers' returned logs, and
censored (`MAX_OPS`) cases if any (this run: 0). `render.py` needs `reportlab`
only for `report.pdf`. `[pcc:unverified]`.
