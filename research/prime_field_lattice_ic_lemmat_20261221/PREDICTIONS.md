# Predictions: LATTICE-IC-LEMMA-T-20261221

Frozen at Commit 1 before any Rust/Lean implementation or measurement.

| ID | Metric / Statement | Expected Direction | Kill / Falsifier Threshold |
|---|---|---|---|
| P1 | Lean 4 `LemmaTFloor.lean` (`lemma_t_am_gm_nat` and `lemma_t_quadratic_la_nat`) | Compiles with exit 0, `0 sorry`, standard axioms only | Any proof failure, `sorry`, or non-standard axiom |
| P2 | Core `F_{43}, F_{97}, F_{101}` independent-relation density per charged op (`gauss_lll_sv` vs `native_s3_pure_ic`) | `gauss_lll_sv` <= `native_s3_pure_ic` (LLL overhead reduces density) | `gauss_lll_sv` > `native_s3_pure_ic` on `F_{43}, F_{97}, F_{101}` |
| P3 | Core `F_{43}, F_{97}, F_{101}` independent-relation density per charged op (`newton_shift` vs `native_s3_pure_ic`) | `newton_shift` <= `native_s3_pure_ic` (perturbations do not beat direct small-`x` sampling) | `newton_shift` > `native_s3_pure_ic` on `F_{43}, F_{97}, F_{101}` |
| P4 | Scaling `p in {1009, 4099, 16411, 65537}` full cold DLP total charged ops (`gauss_lll_sv` and `newton_shift` vs `cyclefree_pollard_rho`) | `cyclefree_pollard_rho` strictly cheaper as `p` grows | Either lattice/Newton constructor strictly cheaper than `cyclefree_pollard_rho` |
| P5 | Empirical Lemma T floor check (`4*r <= (B+T)^2` and `r^2 <= (B^2+T)^3`) across all measured runs | `100%` of measured `(r, B, T)` runs satisfy both bounds | Any certified counterexample |
| P6 | Rank-2 negative control `E(F_{25}) ~= Z/d_1 x Z/d_2` (`d_1 > 1`) | Non-cyclic group rejected by gate; `0` false solves | Any false scalar-log solve emitted on a non-cyclic curve |
| P7 | Planted positive control & A/A replicate control | Planted control recovers exact `x_planted` on `100%` of curves; A/A ratio near `1.0` | Any planted control failure |
