# negmap √2 ceiling — how much of the √2 the suite's negation-map rho keeps

Pure Pollard rho (`residual_walk::negation_rho_ops`, full-table collision
detection, r=32) on generic prime-order curves, fold off (`Fold::Identity`)
vs on (`Fold::Negation`), 64 instances per size, every solve recovering the
planted `d`. Unit `S = group operations / √N`.

Baseline (fold off) ≈ plain rho; a full √2 would give ratio `S_base/S_neg =
1.414`. The gap is the fruitless-cycle restarts, which fall only on the
negation arm. See `suite/examples/negmap_sqrt2.rs` and the PR for context.

Raw: `data/raw.jsonl` — one line per (bits, seed) with n, base_ops, neg_ops,
neg_restarts, recovered.
