# Tropical Semaev shifts: valuation-independent selection and zero realized F4 matrices

- **Status:** `open`
- **Kind:** empirical bottleneck; proof gap
- **Affected work:** `research/tropical_semaev_20261223/PROTOCOL.md`, PR #3422, `LEAD-ICP-coppersmith-smallroot-semaev`
- **Next action owner:** unassigned; a successor protocol must force nontrivial elimination and demonstrate valuation dependence
- **Last updated:** 2026-12-24

## Problem

The implemented root-safe nonconvex shift ideal has not established target-dependent p-adic pruning of a realized Macaulay block. On the frozen r1 public-toy panel, the tropical and all-zero-valuation null arms selected identical node vectors, every F4 arm formed zero realized matrices, and the diagnostic cell screen skipped zero direct evaluations. This blocks the requested exact, materially smaller-matrix and lower-complete-work conclusion under the frozen acceptance gate. [pcc:unverified]

The construction is the full-degree-box integral lift of each specialized two-variable S5 polynomial: nonzero finite-field coefficients receive valuation zero and zero coefficients receive valuation one. A shift node in `G_2` is retained when the minimum weighted valuation is attained at least twice. All selected generators are full polynomial multiples of the unshifted S5 equation, which is always retained. The compared instances are the 21 inherited r5 cells at `p=101,103,107`, `B in {3,5,8}`, with seven `B=3` F4 cells.

## Evidence and uncertainty

- **Observed:** r1 source `9524ac6db0`, raw SHA-256 `d469aa858e8d3b767d6621c65310fcd2984996f1fadbcaf3544fe6cd0b27c799`, record `20261223T0632Z-tropical-semaev-r1`. All 21 direct/screen and seven full/tropical/null F4 cells returned exact maps with clean independent replay. Each arm generated all 19,131 direct-grid candidates and formed zero F4 matrices. The full/tropical/null selected totals were 252/210/210 over 42 left pairs, with midpoint holes on 42/42 tropical selections; tropical and null selected identical vectors. Maximum input-array elements were 944/819/819 and declared-work totals 4,362,458/4,204,717/4,208,652. The screen performed 19,131/19,131 direct evaluations and lost zero relations. R1's planted control was invalid and is repaired by A1/r2; that control defect does not alter the zero-matrix or null-selection observations. [pcc:unverified]
- **Derived or proved:** `research/tropical_semaev_20261223/lean/TropicalSemaev.lean::shift_system_root_preservation` proves pointwise root preservation when every extra generator is a multiple of the unshifted equation. `midpoint_hole_forces_null` proves that under the selector's axis-pair equalities and retained origin, every midpoint hole forces both axis pairs present and `(1,1)` absent—exactly the null set. Consequently, no target panel can satisfy both midpoint-hole and null-distinct requirements under this selector. The successor must change the selector or lift. These theorems do not prove F4 extraction completeness or a matrix reduction.
- **Solver mechanism:** the degree-12 bound discards higher-degree critical pairs, and coprime cubic membership leading monomials let the solver enumerate univariate roots and substitute them before candidate filtering. The measured input array is not an F4 matrix. The r1/r2 omission of the minimal unshifted arm prevents attribution of the reduction to tropical selection rather than deleting redundant shifts.
- **Missing capability:** a changed selector/lift capable of producing null-distinct exact nonconvex selections, a system that actually exercises Macaulay elimination, the minimal unshifted baseline (added prospectively in A2/r3), and a proof or exact certificate connecting any stronger tropical cell rejection to all finite-field roots.
- **What this evidence does not establish:** no general impossibility result for nonconvex tropical geometry, no absence of a valued lift for arbitrary finite-field roots, no speedup, and no behavior beyond public synthetic toys. Zero skips refute pruning on this panel, not the soundness of every other cell screen. A bounded weight/shift panel proves no global tropical nonexistence statement.

## What would unblock it

- [ ] Change the selector or lift so that an exact selected-node difference between the p-adic and all-zero-valuation null arms is compatible with nonconvexity; do not merely choose new targets under the closed selector.
- [ ] Form realized F4 matrices in both full and tropical arms and satisfy the existing gate: tropical matrix elements at most 0.90 of full and strictly lower complete charged work on every realized-matrix cell, with independent replay on both held-out replicates.
- [ ] If using cell-level tropical rejection instead, supply a lift/root theorem covering every finite-field root in the declared box and demonstrate nonzero skips with exact root-set equality and lower complete work.

The current selector cannot satisfy the first two conditions simultaneously; a changed selector/lift is necessary. Meeting them in a successor would establish only a toy stage diagnostic, not an end-to-end DLP improvement `[pcc:unverified]`. The third is an alternative research route and would still need full graph, shift, saturation, extraction, and memory accounting.

## Next discriminating step

- **Action or proof obligation:** change the selector/lift and design a successor system in which membership specialization leaves a genuine residual Macaulay elimination; compare unshifted, full, valuation-selected, and null arms against direct enumeration.
- **Inputs and controls:** inherited public cells plus planted relations, distinct valid targets, wrong-curve/field rejection, null valuations, held-out replicates, and exact independent group replay.
- **Execution limits and stop condition:** use a newly frozen protocol and supported checkpoint; do not relabel candidate enumeration or pre-elimination row removal as a realized matrix gain. Stop if no nontrivial matrices form or if any exact root is lost.
- **Outcomes and next actions:** a valuation-dependent exact matrix/work win would reopen the lane; another zero-matrix panel would close the revised system; a null-equal selection would leave the p-adic mechanism unsupported; any root mismatch would invalidate the proposed filter.
- **Recheck trigger:** a solver path that forces nontrivial elimination or a new root-lift theorem.

A planned step is not a completed experiment. Apply the existing execution, review, budget, and archival rules before acting on it.

## Resolution and history

- 2026-12-23 r1: recorded the exact/nonconvex but zero-matrix, null-selection-equal outcome. A1 preserves r1 and repairs its invalid planted fixture for r2. [pcc:unverified]
- 2026-12-23 r2 (`c1870689bc`, raw SHA-256 `2882802d12c80d1bcf90389ac926792396a8568d68c240efd6953f288a51cf32`): corrected planted/off-curve/wrong-curve/wrong-field controls pass; all mathematical outputs and non-timing counters replay r1 exactly. The distinct valid target mutation leaves every selection unchanged, and tropical/null mismatch count is zero. [pcc:unverified]
- 2026-12-24 A2: documented the proved selector closure, degree-12/univariate-substitution mechanism, missing r1/r2 unshifted baseline, and generic solver set/map exclusions. Added the unshifted arm prospectively for r3/r4. [pcc:unverified]
- 2026-12-24 r3/r4 (`5cca7172f2`, shared raw SHA-256 `8c7bedac8be032a66cc6876e2ac1fa0428742f81cd0f7cde6d3d6c5cfb359d71`): unshifted/full/tropical/null are exact on 7/7 cells. Maximum input arrays are 243/944/819/819 and declared work is 2,728,122/4,362,458/4,204,717/4,209,030. The unshifted baseline dominates the shifted arms, zero matrices occur, r4 is byte-identical to r3, and escalation remains false. Unresolved for a changed selector/lift. [pcc:unverified]
