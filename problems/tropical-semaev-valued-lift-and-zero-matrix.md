# Tropical Semaev shifts: valuation-independent selection and zero realized F4 matrices

- **Status:** `open`
- **Kind:** empirical bottleneck; proof gap
- **Affected work:** `research/tropical_semaev_20261223/PROTOCOL.md`, PR #3422, `LEAD-ICP-coppersmith-smallroot-semaev`
- **Next action owner:** unassigned; a successor protocol must force nontrivial elimination and demonstrate valuation dependence
- **Last updated:** 2026-12-23

## Problem

The implemented root-safe nonconvex shift ideal has not established target-dependent p-adic pruning of a realized Macaulay block. On the frozen r1 public-toy panel, the tropical and all-zero-valuation null arms selected identical node vectors, every F4 arm formed zero realized matrices, and the diagnostic cell screen skipped zero direct evaluations. This blocks the requested exact, materially smaller-matrix and lower-complete-work conclusion under the frozen acceptance gate. [pcc:unverified]

The construction is the full-degree-box integral lift of each specialized two-variable S5 polynomial: nonzero finite-field coefficients receive valuation zero and zero coefficients receive valuation one. A shift node in `G_2` is retained when the minimum weighted valuation is attained at least twice. All selected generators are full polynomial multiples of the unshifted S5 equation, which is always retained. The compared instances are the 21 inherited r5 cells at `p=101,103,107`, `B in {3,5,8}`, with seven `B=3` F4 cells.

## Evidence and uncertainty

- **Observed:** r1 source `9524ac6db0`, raw SHA-256 `d469aa858e8d3b767d6621c65310fcd2984996f1fadbcaf3544fe6cd0b27c799`, record `20261223T0632Z-tropical-semaev-r1`. All 21 direct/screen and seven full/tropical/null F4 cells returned exact maps with clean independent replay. Each arm generated all 19,131 direct-grid candidates and formed zero F4 matrices. The full/tropical/null selected totals were 252/210/210 over 42 left pairs, with midpoint holes on 42/42 tropical selections; tropical and null selected identical vectors. Maximum pre-elimination elements were 944/819/819 and complete-work totals 4,362,458/4,204,717/4,208,652. The screen performed 19,131/19,131 direct evaluations and lost zero relations. R1's planted control was invalid and is repaired by A1/r2; that control defect does not alter the zero-matrix or null-selection observations. [pcc:unverified]
- **Derived or proved:** `research/tropical_semaev_20261223/lean/TropicalSemaev.lean::shift_system_root_preservation` proves pointwise root preservation when every extra generator is a multiple of the unshifted equation. It uses only standard Lean foundations. This proves ideal-level preservation, not F4 extraction completeness or a matrix reduction.
- **Suspected explanation:** the zero-dimensional factor-base membership equations let the existing solver enumerate and filter candidates without forming a nontrivial F4 matrix. The selected nonconvexity comes from ordinary exponent support in this panel; the p-adic holes do not change any selected node. These explanations are scoped to the observed implementation and cells.
- **Missing capability:** a target/valuation family whose selected nodes differ from its null arm, a system that actually exercises Macaulay elimination, and a proof or exact certificate connecting any stronger tropical cell rejection to all finite-field roots.
- **What this evidence does not establish:** no general impossibility result for nonconvex tropical geometry, no absence of a valued lift for arbitrary finite-field roots, no speedup, and no behavior beyond public synthetic toys. Zero skips refute pruning on this panel, not the soundness of every other cell screen. A bounded weight/shift panel proves no global tropical nonexistence statement.

## What would unblock it

- [ ] On a new frozen panel, produce at least one exact selected-node difference between the p-adic and all-zero-valuation null arms while retaining a midpoint-hole nonconvexity witness and exact relation maps.
- [ ] Form realized F4 matrices in both full and tropical arms and satisfy the existing gate: tropical matrix elements at most 0.90 of full and strictly lower complete charged work on every realized-matrix cell, with independent replay on both held-out replicates.
- [ ] If using cell-level tropical rejection instead, supply a lift/root theorem covering every finite-field root in the declared box and demonstrate nonzero skips with exact root-set equality and lower complete work.

The first two conditions are necessary for the current shift evaluator to escalate; they are sufficient only for this toy stage diagnostic, not an end-to-end DLP improvement `[pcc:unverified]`. The third is an alternative research route and would still need full graph, shift, saturation, extraction, and memory accounting.

## Next discriminating step

- **Action or proof obligation:** design a successor system in which membership specialization leaves a genuine residual Macaulay elimination, then compare full and valuation-selected nonconvex shifts against direct enumeration and the all-zero-valuation null.
- **Inputs and controls:** inherited public cells plus planted relations, distinct valid targets, wrong-curve/field rejection, null valuations, held-out replicates, and exact independent group replay.
- **Execution limits and stop condition:** use a newly frozen protocol and supported checkpoint; do not relabel candidate enumeration or pre-elimination row removal as a realized matrix gain. Stop if no nontrivial matrices form or if any exact root is lost.
- **Outcomes and next actions:** a valuation-dependent exact matrix/work win would reopen the lane; another zero-matrix panel would close the revised system; a null-equal selection would leave the p-adic mechanism unsupported; any root mismatch would invalidate the proposed filter.
- **Recheck trigger:** a solver path that forces nontrivial elimination or a new root-lift theorem.

A planned step is not a completed experiment. Apply the existing execution, review, budget, and archival rules before acting on it.

## Resolution and history

- 2026-12-23 r1: recorded the exact/nonconvex but zero-matrix, null-selection-equal outcome. A1 preserves r1 and repairs its invalid planted fixture for r2. [pcc:unverified]
- 2026-12-23 r2 (`c1870689bc`, raw SHA-256 `2882802d12c80d1bcf90389ac926792396a8568d68c240efd6953f288a51cf32`): corrected planted/off-curve/wrong-curve/wrong-field controls pass; all mathematical outputs and non-timing counters replay r1 exactly. The distinct valid target mutation leaves every selection unchanged, and tropical/null mismatch count is zero. Unresolved. [pcc:unverified]
