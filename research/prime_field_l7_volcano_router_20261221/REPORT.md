# Priced Isogeny-Volcano Routing for Target-Stage `m = 3` Semaev Descent (`L7-VOLCANO-ROUTER-20261221`)

## Executive summary

We executed pre-registered experiment `L7-VOLCANO-ROUTER-20261221` (`crossmath-leadmix-20261220/L7-volcano-router` and `LEAD-STR-class-representative-ic-selection`) to test whether routing a discrete-logarithm challenge `(G_0, Q_0)` across an `F_p`-rational `{2, 3, 5, 7}` Vélu–Kohel isogeny volcano lowers online `m = 3` Semaev large-prime target-descent tree depth or total priced `F_p` operations by `>= 2.0x` `[pcc:unverified]`. Across all `5` ordinary `F_p`-isogeny classes (`p in [67979, 280603]`, `35` curves, `147` directed rational isogeny edges, `700` primary blind solves plus `700` A/A replicate blind solves), **the falsifier did not fire (`0 / 5` classes reached `2.0x` depth variation; verdict: `negative-for-this-protocol-stage-closed`)** `[pcc:unverified]`.

- **Exact rational volcano construction and `100%` blind DLP transport parity (P1 confirmed):** Factoring `l`-division polynomials (`deg = 3, 4, 12, 24` for `l = 2, 3, 5, 7`) via Cantor–Zassenhaus and constructing normalized Kohel–Vélu rational maps `(phi_x, phi_y)` over `F_p` recovered all `35` theoretical Deuring–Kohel `F_p`-isomorphism classes (`8, 10, 5, 5, 7` vertices; `0` count or Weierstrass-identity mismatches), including prime-order `#E(F_p) = r` multi-level `3`-, `5`-, and `7`-volcanoes (`C3, C4, C5`), `j = 1728` (`C1`), `j = 0` (`C3`), and canonical minimal-`|a|` models (`|a| <= 5` on `35 / 35` curves, `|a| <= 1` on `28 / 35` curves) `[pcc:unverified]`. Every blind `m = 3` Semaev descent recovered `k_s mod r` (`1400 / 1400` exact recoveries, `0` failures) `[pcc:unverified]`.
- **Target-descent tree depth invariance across the volcano (P2 confirmed):** Per-vertex mean `m = 3` Semaev descent-tree depth varied by only `1.125x` to `1.444x` (`max_v depth(v) / min_v depth(v) < 2.0` on `5 / 5` classes, inside the pre-registered `[1.00, 1.65]` band on `5 / 5` classes) `[pcc:unverified]`.
- **No `>= 2.0x` priced `F_p` operation gain or monotonic conductor gradient (P3 confirmed):** Unrouted floor cost over the empirical best vertex `cost(v_0) / min_v cost(v)` ranged from `1.000x` to `1.662x` (`< 2.0x` on `5 / 5` classes), while routing from floor `v_0` (`f = f_max`) to the crater (`f = 1`) gave `cost(v_0) / cost(crater)` in `[0.620x, 1.136x]` (pooled crater routing changed charged `F_p` ops by `-133799 ppm`, i.e., `+13.38%` higher cost, and A/A-calibrated cross-validated Dijkstra routing changed pooled `F_p` ops by `-50043 ppm`) `[pcc:unverified]`. Spearman rank correlation `rho(depth, conductor_f)` was `|rho| < 0.5` on `3 / 5` classes (`-0.168, -0.224, 0.000`) and had opposite signs on the remaining two (`-0.569` on `C2` vs `+0.612` on `C5`) `[pcc:unverified]`.
- **Negative A/A and positive `planted_weighted_volcano` controls (P4 confirmed):** Pooled unrouted `v_0` drift between primary (`4936165` `F_p` ops) and disjoint A/A (`4872514` `F_p` ops) splits was `12894 ppm` (`1.29% <= 20%` threshold) `[pcc:unverified]`. On `planted_weighted_volcano` (`tau(v) = 20000 · f(E_v)`), the Dijkstra router selected the exact global crater optimum (`0` edge error on `5 / 5` classes), cutting total cost by `4.983x` to `8.951x` (`+856415 ppm` pooled reduction) `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before closing benchmark record `20261221T1808Z-prime-l7-volcano-router` `[pcc:unverified]`. This closes `"isogenous model with cheapest IC"` at the coordinate-ordered `m = 3` Semaev target-descent stage `[pcc:unverified]`.

![Volcano target-descent invariance versus planted-volcano Dijkstra routing across five ordinary classes](REPORT.svg)

## Class-level volcano invariants and routing summary

| Class ID | `p` (`#E = h · r`) | `(D_0, f_max)` | `V` (`E`) | Depth `max/min` | `v_0 / best` ops | `v_0 / crater` ops | `rho(depth, f)` | CV hop err | Planted gain (err) |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `C1_2vol_j1728_d3` | `91873` (`4 · 22817`) | `(-4, 8)` | `8` (`32`) | `1.444x` | `1.261x` | `0.700x` | `-0.168` | `3` | `7.943x` (`0`) |
| `C2_23vol_mixed_d2` | `115663` (`8 · 14543`) | `(-7, 6)` | `10` (`46`) | `1.375x` | `1.662x` | `1.034x` | `-0.569` | `2` | `5.969x` (`0`) |
| `C3_3vol_j0_d2_prime` | `114643` (`1 · 115321`) | `(-3, 9)` | `5` (`21`) | `1.125x` | `1.000x` | `0.620x` | `-0.224` | `1` | `8.951x` (`0`) |
| `C4_5vol_d1_prime` | `67979` (`1 · 68501`) | `(-19, 5)` | `5` (`20`) | `1.253x` | `1.277x` | `0.927x` | `0.000` | `0` | `4.983x` (`0`) |
| `C5_7vol_d1_prime` | `280603` (`1 · 281663`) | `(-19, 7)` | `7` (`28`) | `1.333x` | `1.155x` | `1.136x` | `+0.612` | `1` | `6.971x` (`0`) |

All table metrics come from `results-summary.json` (`0.535 s` single-thread release run; `20` primary + `20` A/A targets per class; `mul = 1, sqr = 1, inv = 12`) `[pcc:unverified]`.

### Representative volcano level profiles (`C1` depth-`3` `2`-volcano and `C3` prime-order `3`-volcano)

| Class | Conductor `f` (role) | Vertices (`j` or `signed_a`) | `ISO1` price from `v_0` | Mean depth (median) | Mean tree nodes | Mean `S_3` calls | Mean charged `F_p` ops |
|---|---|---|---:|---:|---:|---:|---:|
| `C1` | `f = 1` (`j = 1728` crater) | `1` (`j = 1728, a = 3`) | `144` (`3` hops, deg `8`) | `4.900` (`5.0`) | `10.10` | `3123.1` | `33769.8` |
| `C1` | `f = 2` (depth `1`) | `1` (`a = 3`) | `96` (`2` hops, deg `4`) | `4.650` (`5.0`) | `8.70` | `2778.8` | `29875.3` |
| `C1` | `f = 4` (depth `2`) | `2` (`a in {1, 3}`) | `48..117` | `4.500..4.650` (`5.0`) | `8.10..8.65` | `2178.8..2676.7` | `23894.5..28844.0` |
| `C1` | `f = 8` (depth `3` floor) | `4` (`a in {1, 3, 5}`) | `0..96` (incl. `5`-iso hops) | `3.600..5.200` (`3.0..5.0`) | `5.75..10.60` | `1734.0..3317.3` | `18740.2..35847.2` |
| `C3` | `f = 1` (`j = 0` crater) | `1` (`j = 0, a = 0`) | `110` (`2` hops, deg `9`) | `4.950` (`4.5`) | `12.20` | `8534.6` | `84597.3` |
| `C3` | `f = 3` (depth `1`) | `1` (`a = 1`) | `55` (`1` hop, deg `3`) | `4.400` (`4.5`) | `8.40` | `5675.5` | `56317.1` |
| `C3` | `f = 9` (depth `2` floor) | `3` (`a in {-1, 1}`) | `0..83` (incl. `7`-iso hops) | `4.500..4.750` (`4.0..5.0`) | `7.65..9.55` | `5302.1..6519.6` | `52425.9..64549.6` |

In `C1`, the entire inter-class spread (`3.600` to `5.200`) already occurs **within** the four `f = 8` floor curves (`v = 3` vs `v = 5`), confirming that vertex-to-vertex differences reflect finite-sample `N = 20` variance of `log_{G_v}(F(E_v) U L_LP(E_v)) subset Z/rZ` rather than endomorphism conductor `f(E_v)` or special `j in {0, 1728}` `[pcc:unverified]`.

## Core Lean 4 formalization (`lean/VolcanoRouting.lean`) and Otto audit

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` exit `0`, `0 sorry`, `#print axioms` uses only `[propext, Quot.sound]`) `[pcc:unverified]`:

1. **DLP transport & prime-to-`r` injectivity (`GroupHom.map_nsmul`, `isogeny_injective_on_r_torsion`, `isogeny_dlp_iff`, `coprime_witness_mul`):** Establishes `phi([k] G) = [k] phi(G)` and exact equivalence `[k] phi(G) = phi(Q) <-> [k] G = Q` on `E_1[r]` whenever `hat_phi(phi(P)) = [d] P` and `u · d = 1 + v · r`, plus multiplicative composition of coprimality witnesses along multi-hop volcano paths `[pcc:unverified]`.
2. **Canonical-height degree scaling (`HeightIsogeny.comp_deg`, `pathDegree_append`, `volcano_path_height_scaling`, `dual_roundtrip_quadratic_height`):** Establishes degree multiplicativity `deg(psi o phi) = deg(psi) · deg(phi)` and `h_hat(phi_P(X)) = deg(P) · h_hat(X)` along arbitrary volcano paths (with round-trip dual `[D]` scaling `D^2 · h_hat(X)`) `[pcc:unverified]`.
3. **Dijkstra volcano routing optimality (`dijkstra_dist_le_route_cost`, `dijkstra_router_globally_optimal`, `planted_volcano_strict_improvement`):** Establishes that selecting `v^*` minimizing `dist(w) + tau(w)` over a Bellman–Dijkstra shortest-path table globally minimizes `routeTransferCost(P) + tau(dst(P))` over all valid paths `P` `[pcc:unverified]`.

In `otto_lab/` (`413` ledger entries), Otto ran all `400` pre-registered runs (`100` seeds across `4` arms), judged the `>= 2.0x` crater-routing hypothesis `refuted` with passing negative (`12894 ppm`) and positive (`+856415 ppm`) controls, verified both the `V0-certificate` (`lake build` + `1400 / 1400` blind DLP recoveries) and `V1-lean` (`dijkstra_router_globally_optimal`) claims as `accept`, distilled the settled facts, and passed `otto audit --reverify` (`exit 0`) `[pcc:unverified]`.

## Scope limits

Measurements cover toy ordinary prime fields `p in [67979, 280603]` (`r in [14543, 281663]`) with coordinate-ordered `m = 3` Semaev large-prime target descent and rational `{2, 3, 5, 7}` Vélu–Kohel edges `[pcc:unverified]`. No statement is made about cryptographic field sizes, non-coordinate algebraic factor bases, or sub-rho ECDLP complexity, and zero `PCC-*` claims are minted.
