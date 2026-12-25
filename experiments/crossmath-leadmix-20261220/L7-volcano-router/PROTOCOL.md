# L7 — Volcano router: isogeny-route descent scheduler

**Lead**: house-lane L7 (answers/house-lane.md; 2026-12-20)
**Fields mixed**: arithmetic geometry of isogeny volcanoes (canonical heights,
volcano levels, endomorphism conductors) x graph algorithms (Dijkstra shortest
path on the isogeny graph) x transfer economics (ecdb priced DLP transfers).
**Status**: `open` — pre-registered, not run

## Claim

Target descent (the TD stage) is the most target-dependent IC phase, and
descent-tree depth depends on the curve the target is decomposed on: yield is
isogeny-invariant (refuted record LEAD-ICP-isogeny-transported-relation-yield),
but the shape of the descent tree — branching driven by torsion and
endomorphism structure — has never been tested for invariance ("descent tree":
0 heatmap hits). ecdb records isogeny classes with kernel polynomials,
endomorphism data and priced transfers; canonical height scales by isogeny
degree, h(phi(P)) = deg(phi)*h(P), so a route to a class member with richer
relation structure (special j, small endomorphism conductor — the two live
engineering leads) should shallow the descent tree. Mechanism: route the target
along the isogeny graph by shortest priced path (Dijkstra over the ecdb graph)
to the class member minimising expected descent depth, charging the ISO1 route
cost explicitly. Barrier attacked: target-descent cost — a stage no current lane
prices.

## Cheapest discriminating test

Query ecdb (MCP `ecdb_search_curves`, then `ecdb_curve_detail` parts
isogenies/traits/endomorphisms) for 3-5 prime-order toy curves with
isogeny_count > 0, p < 2^32; for each class member run the toy PDP (m = 3,
small factor base, `semaev_decomp.rs`/`semaev_higher.rs`) on 10 targets and
measure descent-tree depth; correlate depth with the ecdb transfer price and
endomorphism conductor; test whether Dijkstra on the priced graph finds the
depth-minimising member within one edge of optimal. Cost: ecdb queries + toy
PDPs, <=8 GB, <=6 CPU-hours. Signal: depth varies >=2x across a class with a
predictable correlate (price or conductor) => routing is a real lever; depth
invariant within 2x => dead.

## Pre-registered falsifier

Descent-tree depth invariant within 2x across the whole isogeny class on >=2
classes => the route choice does not matter: dead (this also closes the
"isogenous model with cheapest IC" hope at the descent stage with a measured
reason).

## Merge map

Merges isogenous model with cheapest IC and Semaev special-j IC (both live
engineering) with the ecdb pricing infrastructure; extends B5 (Vélu kernel
characterisation) as a route-selection criterion.

## Prior-art check

Refuted, not duplicated: LEAD-ICP-isogeny-transported-relation-yield (yield —
different quantity), LEAD-STR-isogeny-class-generic-invariance (rho/BSGS
invariance — not IC descent), LEAD-STR-isogeny-walk-weak-neighbour (rho),
LEAD-TRF-teske-secret-isogeny-trapdoor (rho), LEAD-STR-isogeny-transport-
preprocessing (transport, not depth). Prior batch: twist-covers exhaust
relation supply, not descent routing.

## Cost and hardware

<=8 GB, <=6 CPU-hours, `exp compute` + ecdb queries. ecdb transfer prices are
formula estimates, not measured speedups (ecdb contract). Rust-first: toy PDPs
via the existing `semaev_decomp.rs`/`semaev_higher.rs` modules.

## Launch

1. ecdb lookup (look up before computing): 3-5 prime-order toy curves with
   isogeny_count > 0, p < 2^32.
2. Toy PDP on 10 targets per class member; measure descent-tree depth.
3. Correlate with price/conductor; Dijkstra near-optimality test.

## Artifacts and evidence

- `answers/house-lane.md` §Lead 7.
- RESULT.md (pending — create when run).
