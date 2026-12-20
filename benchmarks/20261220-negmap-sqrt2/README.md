# negmap √2 ceiling — how much of the √2 the suite's negation-map rho keeps

Pure Pollard rho (`residual_walk::negation_rho_ops`, full-table collision
detection, r=32) on generic prime-order curves, fold off (`Fold::Identity`)
vs on (`Fold::Negation`), 64 instances per size, every solve recovering the
planted `d`. Unit `S = group operations / √N`.

Baseline (fold off) ≈ plain rho; a full √2 would give `S_base/S_neg = 1.414`.
The gap is the fruitless-cycle restarts, which fall only on the negation arm.
See `suite/examples/negmap_sqrt2.rs` and the PR for context.

**Aggregation.** `S` is per instance `ops / √n_i`, so the pooled figure is the
*mean* of per-instance `S` (each normalised by its own order) and the speedup
is the ratio of those means — never a sum-based `Σops_base / Σops_neg`, which
is order-weighted and would not match the `S` columns. `render.py` and the
record metrics both use the mean-based convention.

Needs `reportlab` only for `report.pdf`; `confirm.svg` is written without it.

Raw: `data/raw.jsonl` — one line per (bits, seed) with n, base_ops, neg_ops,
neg_restarts, recovered.
