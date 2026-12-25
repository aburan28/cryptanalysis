# Target-dependent nonconvex tropical Semaev shifts (`TROPICAL-SEMAEV-20261223`)

## Decision: exact nonconvex ideal shifts, but no target-dependent valuation effect or realized-matrix gain

The implemented construction produces an exact nonconvex shift ideal and smaller pre-elimination inputs. It does not satisfy the requested escalation condition. On the frozen r2 panel, all 21 direct/screen cells and all seven full/tropical/null F4 cells returned identical canonical relation maps with clean independent group replay. The selected set has a midpoint hole on every one of 42 left pairs, but the valid target mutation leaves every selection unchanged and the p-adic and all-zero-valuation null arms select identical node vectors on every pair. Thus the panel demonstrates support-driven nonconvexity, not a target-dependent p-adic pruning effect. Every F4 arm forms zero realized matrices, so no realized-matrix reduction can be claimed. [pcc:unverified]

R2 passes the repaired planted, off-curve, wrong-curve, wrong-field, valuation-mutation, null, and replay controls. R1's mathematical outputs and all non-timing counters match r2 exactly. R3 adds the minimal unshifted arm and matched null nonconvexity accounting. R5 executes the full evaluator afresh in a new clean Cargo target under a new record; its record interval is 191.698 seconds and its raw bytes match r3 with zero Rust comparison mismatches. R4 is preserved as a historical byte-identical object but is not used as replay evidence. The unshifted arm is exact on 7/7 cells and has smaller input arrays and declared work than every shifted arm. Escalation is false. This is a public-toy construction and negative input/preprocessing diagnostic, with no Macaulay-elimination, valuation-specific, wall-time, RSS, end-to-end DLP, or sub-rho claim. [pcc:unverified]

## Construction

For each left pair, the r5 frontend specializes S5 to `f(z,w)`. The integral lift includes every exponent in the total-degree box: a nonzero coefficient `c` has valuation zero; a zero coefficient is lifted to `p` with valuation one. At weight `u`, the implementation computes

`m(u) = min_a (v_p(c_a) + a.u)` and `in_u(F) = {a : v_p(c_a) + a.u = m(u)}`.

The shift graph is `G_2={(i,j):i,j>=0,i+j<=2}`. Retain `u` exactly when `|in_u(F)|>=2`; always retain `(0,0)`. Each retained node contributes the full polynomial `z^(u_z)w^(u_w)f`, not just its initial form. Both membership polynomials are added, and the same grevlex degree-12 F4 solver with a five-second per-left-pair deadline is used in all arms. Every returned root is checked against the original equations and every selected shift before sign extraction and independent replay.

On every left pair the selected set is `{(0,0),(0,1),(0,2),(1,0),(2,0)}`. The omitted midpoint `(1,1)` of retained `(0,2)` and `(2,0)` is the nonconvexity witness. The full arm uses all six nodes. The null arm uses the same algorithm with every valuation forced to zero. [pcc:unverified]

**Structural closure:** for `D>=1`, the axis nodes `(1,0)` and `(2,0)` are retained exactly when the number of nonzero coefficients on the `i=0` axis differs from one; the other axis is symmetric. Node `(1,1)` is retained exactly when the constant is zero and a linear coefficient is nonzero. Null always retains both axis pairs and rejects `(1,1)`. Since each axis pair must agree and the origin is retained, any midpoint hole forces both axis pairs present and `(1,1)` absent: exactly the null set. `lean/TropicalSemaev.lean::midpoint_hole_forces_null` proves this finite statement using only `propext`. New targets cannot produce a midpoint-hole, null-distinct selection under this selector; a successor requires a changed selector or lift `[pcc:unverified]`.

The source is `suite/src/cryptanalysis/semaev_cp_evaluator/tropical.rs`; charged execution is `suite/examples/tropical_semaev.rs`. The construction was frozen in `ba3cb8f6fc`; r1 used `9524ac6db0`; A1/r2 used `c1870689bc`. Seed manifest SHA-256 is `b1c60ed1bf43cf26800a09b9f58e128b6b2d2d9bd8939d34ff8e04c46ba33527`.

## Exact outcomes and controls

- Direct grid and the diagnostic tropical cell screen agree on all 21/21 cells and all 1,526 emitted relations. The screen skips 0 of 19,131 direct evaluations, so it performs no pruning and cannot establish a valued-lift root filter. [pcc:unverified]
- Full, tropical, and null F4 each agree with direct grid on all 7/7 B=3 cells and all 33 relations in that subpanel. The prospective unshifted arm in r3/r4 also agrees on 7/7 cells and 33 relations. There are no censored or timed-out cells. [pcc:unverified]
- Planted key `[2,3,19,19]` is retained by direct, full, tropical, and null arms. Off-curve target, same-field wrong curve, wrong field, and invalid lifted valuation are rejected. The synthetic singleton-minimum and midpoint-hole controls are decided. [pcc:unverified]
- The distinct valid planted target leaves all six natural-target selections unchanged (`target_selection_changed=false`). Tropical/null selected-node mismatch count is zero on all seven cells. [pcc:unverified]
- R1's positive control was invalid because its fixture had no natural relation to plant. A1 repaired the fixture without changing the construction or gates. R2 passes that control and replays every r1 instance, arm output, exactness value, matrix gate, non-timing counter, and replay error field with zero mismatches. [pcc:unverified]

Raw SHA-256 values are `d469aa858e8d3b767d6621c65310fcd2984996f1fadbcaf3544fe6cd0b27c799` (r1), `2882802d12c80d1bcf90389ac926792396a8568d68c240efd6953f288a51cf32` (r2), and `8c7bedac8be032a66cc6876e2ac1fa0428742f81cd0f7cde6d3d6c5cfb359d71` (r3, historical r4, and fresh r5). `replay-summary-r2.json` compares r1/r2; `replay-summary-r4.json` is retained but no longer establishes execution; `replay-summary-r5.json` compares r3 with the fresh full r5 process. R5 record `20261225T1340Z-tropical-semaev-r5` records the absent-output/target guards, clean-target compilation, full evaluator invocation, exit zero, and 191.698-second interval. [pcc:unverified]

## Input-array size and declared preprocessing work

The maximum **input-generator × monomial-union array** falls from 944 to 819 elements, a 13.2415% reduction. This input array is not an F4 matrix. Total input rows fall from 336 to 294, columns from 4,931 to 4,892, and nonzeros from 20,508 to 17,146. Declared charged work falls from 4,362,458 to 4,204,717, ratio 0.963841256466 (3.6159% lower); per-cell tropical/full ratios range from 0.963300913 to 0.964363666. These are input-size and generator-handling/normalization reductions under the frozen counter model. Null accounts for about 97.5% of tropical's absolute work reduction and has identical input arrays. [pcc:unverified]

They do not meet the escalation gate: every arm's realized maximum matrix is `0 × 0`, so there are zero both-nonzero comparison cells. The corrected gate rejects one-sided cells and admits only both-nonzero cells satisfying the size and work bounds. Tropical logical memory is also higher than full-shift memory. [pcc:unverified]

**Solver mechanism and missing baseline:** the solver retains maximum pair degree 12. Higher-degree shifted-S5 critical pairs are discarded above that bound, while coprime cubic membership leading monomials lead to univariate root enumeration and substitution, followed by original-equation filtering. These cells therefore do not exercise Macaulay elimination. R1/r2 also omitted the minimal `{f,membership_z,membership_w}` arm, so those records cannot distinguish tropical selection from simply deleting all redundant shifts. A2 adds that unshifted baseline prospectively in r3/r4 without rewriting r1/r2. [pcc:unverified]

The declared model includes the listed r5 field/map work and tropical integer operations, including normalization maps, but excludes generic `f4_fp` `FxSet`, `FxMap`, and per-basis `HashSet` operations. It is not a claim to count every generic solver operation. R1/r2 also omitted null nonconvexity testing; A2/r3 charges it symmetrically under a new record. [pcc:unverified]

| R1/r2 declared quantity (42 left pairs) | Full shift | Tropical shift | Null valuation |
|---|---:|---:|---:|
| Declared charged work | 4,362,458 | 4,204,717 | 4,208,652 |
| r5 field/map/candidate work | 4,340,942 | 4,016,795 | 4,016,795 |
| Tropical integer operations | 21,516 | 187,922 | 191,857 |
| Graph nodes / edges | 252 / 252 | 252 / 252 | 252 / 252 |
| Retained shift nodes | 252 | 210 | 210 |
| Lifted support terms | 0 | 6,327 | 6,327 |
| Shifted polynomial terms | 20,172 | 16,810 | 16,810 |
| Input-array rows | 336 | 294 | 294 |
| Input-array columns | 4,931 | 4,892 | 4,892 |
| Input-array nonzeros | 20,508 | 17,146 | 17,146 |
| Maximum input-array elements | 944 | 819 | 819 |
| F4 runs | 168 | 168 | 168 |
| F4 candidates / original-equation rejections | 378 / 324 | 378 / 324 | 378 / 324 |
| Saturation checks / rejections | 3,024 / 324 | 2,646 / 324 | 2,646 / 324 |
| Realized matrix rows / maximum elements | 0 / 0 | 0 / 0 | 0 / 0 |
| Sign trials / group additions | 864 / 2,691 | 864 / 2,691 | 864 / 2,691 |
| Relations / verifications | 33 / 33 | 33 / 33 | 33 / 33 |
| Logical retained bytes (range) | 13,488..14,352 | 17,144..18,008 | 17,144..18,008 |

The prospective r3/r5 comparison, generated by the Rust analysis pipeline, is:

| R3/r5 declared quantity (42 left pairs) | Unshifted | Full shift | Tropical shift | Null valuation |
|---|---:|---:|---:|---:|
| Exact cells / relations | 7 / 33 | 7 / 33 | 7 / 33 | 7 / 33 |
| Declared charged work | 2,728,122 | 4,362,458 | 4,204,717 | 4,209,030 |
| r5 field/map/candidate work | 2,724,424 | 4,340,942 | 4,016,795 | 4,016,795 |
| Tropical integer operations | 3,698 | 21,516 | 187,922 | 192,235 |
| Graph nodes / edges | 0 / 0 | 252 / 252 | 252 / 252 | 252 / 252 |
| Input generators over all pairs | 42 | 252 | 210 | 210 |
| Input-array rows | 126 | 336 | 294 | 294 |
| Input-array columns | 3,373 | 4,931 | 4,892 | 4,892 |
| Input-array nonzeros | 3,698 | 20,508 | 17,146 | 17,146 |
| Maximum input-array elements | 243 | 944 | 819 | 819 |
| Realized matrix elements / one-sided cells | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| Nonconvexity tests | 0 | 0 | 378 | 378 |
| Saturation checks / rejections | 1,134 / 324 | 3,024 / 324 | 2,646 / 324 | 2,646 / 324 |
| Logical retained bytes (range) | 13,200..14,064 | 13,488..14,352 | 17,144..18,008 | 17,144..18,008 |

The unshifted baseline has both the smallest input array and lowest declared work. Deleting redundant shifts therefore explains the available input/preprocessing reduction; tropical selection provides no advantage over the minimal ideal-equivalent system on this panel. R3 and fresh r5 are byte-identical and have zero comparison mismatches; r5 supplies the independent process evidence, while r4 is not cited for replay. [pcc:unverified]

The direct-grid total over all 21 cells is 4,144,393 charged work and 19,131 grid cells. The screen costs 23,941,769 complete work, including 1,146,090 tropical integer operations, and has logical memory 17,336..30,608 bytes. Its exactness comes from evaluating every direct cell, not from pruning. [pcc:unverified]

## Logical-memory model and proof map

Logical retained memory prices lifted terms at 24 bytes, graph nodes/edges and retained exponents at 16, live field coefficients and matrix elements at 8, point records at 24, and relation entries at 64. It takes maxima over left pairs and simultaneously live states, including S4/S5 construction, normalized inputs, parent+child recursion bases, candidates, matrices, and graph data. The full-box lifted support has at least as many terms as the transient coefficient map at the same 24-byte rate; the expanded-S5 construction payload dominates the fixed-size direct-resultant/GCD temporaries. These are upper-bound logical payloads, not allocator sizes or RSS. No wall-time or RSS comparison was run. [pcc:unverified]

`research/tropical_semaev_20261223/lean/TropicalSemaev.lean::shift_system_root_preservation` formalizes the central pointwise argument: if every additional shift is a multiple of `f`, simultaneous vanishing of `f`, both membership polynomials, and all shifts is equivalent to vanishing of the original three equations. `lake build && lean TropicalSemaev.lean` succeeds and `#print axioms` reports only `propext`, `Classical.choice`, and `Quot.sound`. The theorem does not assert F4 completeness, target dependence, matrix reduction, or cell-screen soundness. `midpoint_hole_forces_null` separately proves the selector's finite structural closure and reports only `propext` `[pcc:unverified]`.

## Construction barrier and next discriminating step

There are three distinct barriers in this experiment:

1. **Proved selector closure:** target mutation changes no selection, null valuations select the same nodes, and the finite Lean theorem proves that midpoint-hole selection necessarily equals null under this selector. The midpoint hole cannot be marketed as a p-adic improvement, and new targets cannot evade the closure `[pcc:unverified]`.
2. **No realized elimination:** the membership-specialized systems generate and filter candidates without an F4 matrix. Removing one input shift per pair cannot establish a Macaulay elimination gain when no elimination matrix exists.
3. **No finite-field lift theorem for cell rejection:** tropical compatibility of an integral lift constrains roots in the corresponding valued lift domain; it does not by itself certify rejection of an arbitrary finite-field root. The current screen avoids that soundness issue only by skipping nothing. No root loss was observed, and no global nonexistence claim follows from the bounded shift/weight panel.

`problems/tropical-semaev-valued-lift-and-zero-matrix.md` records the reopening conditions. The next discriminating construction must change the selector or lift, include the unshifted baseline, leave genuine residual Macaulay elimination, and satisfy the frozen matrix-plus-work gate. A cell-rejection alternative needs a root-lift theorem covering every finite-field root in the declared box and nonzero exact skips. This bounded negative result closes the current construction, not all nonconvex tropical mathematics.

## Records, artifacts, and validation

- Protocol, predictions, and seeds were committed before outcomes in `ba3cb8f6fc`; A1 preserves r1 and defines the corrected-control replay in `AMENDMENT-A1-20261223.md`. A2 defines the review repairs and prospective r3/r4 in `AMENDMENT-A2-20261224.md`. A3 freezes the fresh clean-target r5 execution in `AMENDMENT-A3-20261225.md` and withdraws r4 as replay support.
- `PROVENANCE-ERRATUM.md` links each immutable raw hash and stale record-initialization field to the actual source commit and launch/active checkpoints. The closed r1/r2 records are not edited.
- R1 record `20261223T0632Z-tropical-semaev-r1`: measured diagnostic with invalid planted fixture. R2 record `20261223T0657Z-tropical-semaev-r2`: corrected-control measured replay. R3/r4 records are `20261224T2126Z-tropical-semaev-r3` and `20261224T2126Z-tropical-semaev-r4`; r4 remains immutable but its execution provenance is unresolved and it no longer supports replay claims. Fresh r5 record is `20261225T1340Z-tropical-semaev-r5`.
- R1 launch checkpoint `snapshots/20261223T063407Z-9524ac6db016/`; r2 launch checkpoint `snapshots/20261223T065922Z-c1870689bc74/`; r3/r4 launch checkpoints `snapshots/20261224T212657Z-5cca7172f2cc/` and `snapshots/20261224T213507Z-5cca7172f2cc/`; r5 launch checkpoint `snapshots/20261225T134052Z-d45a71623e2f/`.
- S3 artifact upload failed `NoCredentials`. Raw r1/r2, analyses, replay summary, and study manifest are preserved in content-addressed `isogeny-labs/artifacts` merged PR #20 (merge commit `82fe560abdc8c6e8fc5386cf8c74a98743360a297d1bd601a25757473f56f037`). Main-worktree `.artifacts.json` was generated by the artifact tool through its `file://` route. R3/r4 raw objects, Rust analyses, replay, hardware manifest, and r2 figure are in merged artifacts PR #26, merge commit `4d327e337029ef5f4192690ff8fbfdf04e01c81fb35da54c40ab8c611b7076a9`. R5 raw object, Rust analysis, and r3/r5 replay are in merged artifacts PR #27, merge commit `41c8548bf6b35110058fba39bcae716897f0789baeb0f0f34c1c5ebda1ae9848`. CI S3 verification may still require owner synchronization.

```sh
rustfmt --edition 2021 --check \
  suite/src/cryptanalysis/semaev_cp_evaluator.rs \
  suite/src/cryptanalysis/semaev_cp_evaluator/tropical.rs \
  suite/src/cryptanalysis/semaev_cp_evaluator/tropical/analysis.rs \
  suite/examples/tropical_semaev.rs \
  suite/examples/tropical_semaev_analysis.rs
cd suite
CARGO_PROFILE_RELEASE_LTO=false cargo test --release --lib semaev_cp_evaluator
CARGO_PROFILE_RELEASE_LTO=false cargo check --release --example tropical_semaev \
  --example tropical_semaev_analysis
CARGO_PROFILE_RELEASE_LTO=false cargo run --release --example tropical_semaev_analysis -- \
  analyze ../research/tropical_semaev_20261223/results-all-r5.json r5 \
  ../research/tropical_semaev_20261223
CARGO_PROFILE_RELEASE_LTO=false cargo run --release --example tropical_semaev_analysis -- \
  replay ../research/tropical_semaev_20261223/results-all-r3.json \
  ../research/tropical_semaev_20261223/results-all-r5.json \
  ../research/tropical_semaev_20261223/replay-summary-r5.json
CARGO_PROFILE_RELEASE_LTO=false cargo run --release --example tropical_semaev_analysis -- \
  render ../research/tropical_semaev_20261223/REPORT.md \
  ../research/tropical_semaev_20261223/TABLES.md \
  ../research/tropical_semaev_20261223/analysis-summary-r5.json \
  ../research/tropical_semaev_20261223/REPORT.pdf
CARGO_PROFILE_RELEASE_LTO=false cargo clippy --release \
  --lib --bin ca-icx --test icx -- -D warnings
cd ../research/tropical_semaev_20261223/lean
lake build && lean TropicalSemaev.lean
```

All 20 Semaev evaluator tests pass, both examples compile, scoped rustfmt and the Lean axiom audit pass. The lane-introduced Python analysis/replay/render files are removed; `tropical::analysis` and `tropical_semaev_analysis.rs` generate analysis JSON, tables, SVG, replay summaries, and the PDF in Rust, with mismatch and PDF-structure controls. The final strict-Clippy run under `rustc 1.101.0` reports 42 errors in unrelated existing files and no tropical-lane findings; the original run manifest records the earlier `rustc 1.99.1` execution toolchain. The full checkout's benchrec gate passed with 177 historical records before the new runs. [pcc:unverified]

## Remaining limits

`docs/ACTIVE.md` remains untouched under the user's T-948 reservation and the current T-952 conductor conflict; its task-line/PR annotation is unresolved. Lead-atlas CLI lacked `orchestration.fast_yaml` and research-KB had no executable; the atlas entry and r5 primary sources were read directly. No external signed verifier, wall/RSS measurement, realized-matrix comparison, target-dependent selection effect, or general performance result exists. All statements remain `[pcc:unverified]`.
