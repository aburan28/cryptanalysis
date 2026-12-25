# negmap √2 ceiling — how much of the √2 the suite's negation-map rho keeps

Pure **single-walk** full-table Pollard rho (`residual_walk::negation_rho_ops`,
r=32) on generic prime-order curves, fold off (`Fold::Identity`) vs on
(`Fold::Negation`), 1024 instances per size over 16–22 bits, every solve
recovering the planted `d`. Unit `S = group operations / √N`.

## Theory (single-walk, not parallel/DP)

The first repeated point of a single full-table walk appears after
`√(πn/2) ≈ 1.2533·√N` steps, so that — **not** `√(π/4) = 0.886`, which is the
parallel / distinguished-point regime — is the baseline `S` target. Folding to
`{P, −P}` halves the space, giving ideal `S_neg = √(πN/4) ≈ 0.8862` and ideal
speedup `√2`. The measured `S_base` (1.34–1.51) sits on `√(π/2)`, as theory
predicts; `S_neg` (0.94–1.09) approaches `0.886`.

## Statistics

Per-instance `S` is near-exponential, so single estimates are noisy. The
reported speedup is the **paired per-instance ratio** `base_ops/neg_ops` (same
instance, both arms), geometric mean, with a **95% bootstrap CI**. `S` columns
are means of per-instance `ops/√nᵢ` (never a sum-based `Σops` ratio).

**Headline (pooled over sizes):** geomean speedup **1.385 [1.353, 1.419] =
98.0% of √2 [95.7%, 100.3%]** (n=4096). The CI includes the full `√2`: the
negation map realises essentially all of its theoretical speedup. The per-size
estimates have overlapping CIs and **do not** resolve a ranking.

## What is *not* the mechanism

An earlier draft attributed the (small) shortfall to fruitless-cycle restarts.
That is wrong: restarts grow 55 → 95 → 201 → 431 across the sizes while the
speedup stays ~√2 (and the earlier anti-monotone per-size pattern was noise at
n=64). The restart counts are recorded per instance but do not drive the
result.

## Scope

This is a **16–22-bit walk-kernel** measurement: `ops` counts group additions
in the walk only — the step table is built before `Curve::reset_ops()`, so
table construction is **excluded**, and these are not wall time or all-stage
counts. Curves are generic random prime-order curves from `generate_instance`,
**not** the fixed M31 curve, and this is a warm walk, **not** cold rho. It is
toy-tier and carries no implication for cryptographic `N` or any other kernel.

## Provenance

Each `data/raw.jsonl` row carries `fp`, a 64-bit fingerprint of the curve and
target, so the corpus is auditable from the rows alone (the run has 4096
distinct `fp`, i.e. 4096 genuinely distinct instances — seed counts are not
assumed to prove this). `base_recovered` / `neg_recovered` are the **solvers'
returned logs** (not the planted witness `inst.d`), so each row is an
independent solve certificate. Censored (`MAX_OPS`) cases are written with
`base_ops: null, censored: true` and counted, not silently dropped (this run:
0 censored). `render.py` excludes censored rows from the statistics; it needs
`reportlab` only for `report.pdf` (`confirm.svg` is written without it).
