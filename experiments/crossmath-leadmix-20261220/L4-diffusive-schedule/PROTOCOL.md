# L4 — Diffusive schedule: driven-diffusion collection scheduler

**Lead**: house-lane L4 (answers/house-lane.md; 2026-12-20)
**Fields mixed**: nonequilibrium statistical mechanics (driven diffusive
systems; KPZ-type scaling of fluctuation curves) x Markov-chain theory
(collision chain over a growing log database) x optimal stopping / convex
optimisation (stopping-time problem as an SDP).
**Status**: `open` — pre-registered, not run

## Claim

Relation collection is a driven particle system: queries arrive, each
annihilates (inserts a relation into the growing database) or passes; the
birthday analysis assumes independent uniform trials and a fixed budget B + eps.
In reality the rank-growth curve R(t) is stochastic, its variance is not
negligible at B ~ r^(1/4), and the optimal stopping time t* — stop when expected
rank reaches B - 1 with a verified-relation buffer — beats the fixed budget by
the variance term. The driven-diffusion / Fokker-Planck calculation gives R(t)
and Var R(t) in closed form (diffusive scaling R(t) ~ B*f(t/B^2)); the
optimal-stopping SDP gives t*. Barrier attacked: setup cost (fewer wasted
queries) and linear-algebra cost (fewer over-collected relations, hence a
smaller matrix). This is a scheduler, not a relation source: it reaps the same
yield faster.

## Cheapest discriminating test

Rust simulation over the `ic_engine.rs` harness: r = 2^22, B in {2^10, 2^12},
m in {2,3}, 200 seeds per cell (frozen seed manifest): empirical R(t) curves;
cumulant fit against the diffusive prediction; realised total cost at
(a) fixed budget B + 10%, (b) SDP optimal stopping. <=8 GB, <=6 CPU-hours.
Signal: optimal stopping saves >=10% of queries at m = 3 (where over-collection
is worst) while the empirical curve stays within 10% of the diffusive
prediction; savings <2% or a failed fit => dead.

## Pre-registered falsifier

Empirical R(t) deviates >10% from the diffusive mean-field prediction at
t = B on >=2 of 4 cells => mean-field model wrong; or optimal-stopping gain
<2% => not worth building. (Either kills.)

## Merge map

Merges with L3 (expander strides change the diffusion constant; the scheduler
must be stride-aware) and with SUBEXP-3/C4 (correlated strides enter as a drift
term).

## Prior-art check

Prior batch: GM-3 gives expected cost, not the distribution or a schedule; SCB
(Card A) gives expected trial counts, no stopping rule; DG/M2 yield thresholds,
no scheduling. Heatmap: CL-B12 (early abort of hopeless targets, engineering) is
per-target abort — this is a global schedule; "residual/large-prime partials"
(refuted) and "decomposition probability audit" (refuted) are different classes;
"driven", "KPZ", "stopping": 0 hits (verified 2026-12-20).

## Cost and hardware

<=8 GB, <=6 CPU-hours, `exp compute`. Rust-first: simulation module on the
existing harness; diffusive scaling and optimal stopping are heuristic — label
as engineering unless variance compounds across stages (then an advance).

## Launch

1. Freeze the seed manifest (200 seeds x 4 cells) before any run.
2. Implement the R(t) recorder and the two cost arms.
3. Apply the pre-registered decision; report as engineering unless an exponent
   effect is measured.

## Artifacts and evidence

- `answers/house-lane.md` §Lead 4.
- RESULT.md (pending — create when run).
