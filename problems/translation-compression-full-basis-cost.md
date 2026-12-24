# Coordinate translation compression requires full-basis work in the tested representations

- **Status:** `open`
- **Kind:** empirical bottleneck; missing construction; access/tool limit for S3 artifact upload
- **Affected work:** exotic lane 10, PR #3416, `research/translation_compression_20261223/PROTOCOL.json`
- **Next action owner:** future exotic-lane researcher; `T-948-reserved ACTIVE` remains untouched and overlapping escalation requires its owner's release
- **Last updated:** 2026-12-24

## Problem

No tested coordinate-aware representation of translation by `G` constructs and certifies the exact action and recovers `d` from `Q=[d]G` in total work strictly below `sqrt(r)`. The on-the-fly affine group law stores only `E,G`, but the exact full-basis certificate and spectral target extraction still enumerate the orbit. This prevents escalation under the frozen `charged_total^2 < r` rule. `[pcc:unverified]`

The tested basis is `delta_O` plus all affine `delta_(x,y)` in lexicographic coordinate order on two public prime-order toys: `r=199` and `r=10039`. Dense `r x r` materialization is a charged `r=199` control only. Generic cyclic spectral diagonalization plus multiplicative BSGS is an extraction control, not a proposed coordinate solver.

## Evidence and uncertainty

- **Observed:** the accepted panel at source `b209f42095` reports exact rank 199 for the 199-by-199 control, certificate work 8,290 and 673,391, and complete recovery work ranges 11,113–11,197 and 893,437–893,565. The corresponding floors of `sqrt(r)` are 14 and 100. All 202 targets recovered, all 202 nonzero wrong-d nulls rejected, both random permutations were refused, and independent canonical replay matched. Raw evidence is in Git checkpoint `20261224T205357Z-b209f4209535`, with hashes in `research/translation_compression_20261223/README.md`. `[pcc:unverified]`
- **Derived or proved:** every translation matrix is a permutation matrix and therefore has exact rank `r` over the coordinate field. The executable dense control agrees at `r=199`. No universal lower bound for other coordinate representations is proved.
- **Suspected explanation:** a constant-size group-law formula describes each entry but does not identify the target character component without constructing enough of the orbit to locate it. This is an interpretation of the tested paths, not a theorem about all possible extractors.
- **Missing capability:** a coordinate-structure construction/evaluator and target extractor whose full setup, exact certificates, scalar recovery, and verification jointly satisfy `charged_total^2 < r`, with independent replay and nulls.
- **What this evidence does not establish:** it does not prove that tensor networks, other function bases, or non-spectral algebraic mechanisms cannot succeed. Two public toys do not establish scaling or production-curve security.
- **Access limit:** S3 artifact upload has no usable credentials; the raw accepted and invalid pairs are preserved in the named Git checkpoint instead.

## What would unblock it

- [ ] Supply an on-the-fly coordinate-structure candidate with an exact operator certificate and an actual target-to-scalar extractor.
- [ ] On the same frozen control curve, evaluate every nonzero `d`, reject every nonzero wrong-d null and the frozen random permutations, and independently replay exact mathematical outputs.
- [ ] Demonstrate at least one complete recovery with `charged_total^2 < r`, charging all setup, basis/orbit construction, certification, extraction, and verification.

Meeting these conditions would justify escalation of that candidate only. Matched same-target Pollard-rho cost, growing-instance evidence, and independent review would still be required for a solver or speedup claim. `[pcc:unverified]`

## Next discriminating step

- **Action or proof obligation:** construct a coordinate-aware target eigencomponent or algebraic scalar relation that can be evaluated and certified without materializing the full `G`-orbit; replay it through the frozen evaluator.
- **Inputs and controls:** the frozen `r=199` exhaustive control, `r=10039` no-dense path, seed manifest, nonzero wrong-d nulls, random-permutation nulls, and independent scalar-multiplication replay.
- **Execution limits and stop condition:** dense `r x r` materialization remains control-only; stop and kill the candidate if its complete charged work fails `charged_total^2 < r` or any null is accepted.
- **Outcomes and next actions:** a certified sub-threshold recovery justifies charged rho comparison and independent review; a full-cost/full-rank result narrows the tested representation; an infrastructure failure preserves the mathematical question as unresolved.
- **Recheck trigger:** a new coordinate structure, exact sublinear certificate, or release of the T-948 reservation for overlapping work.

## Resolution and history

Unresolved. The 2026-12-24 accepted panel closes the tested full-rank/full-cost representations under the frozen rule; it does not resolve the general construction problem. `[pcc:unverified]`
