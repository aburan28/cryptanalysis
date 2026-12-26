# Multi-pair certificate study • PR #2931

Frozen before experiments. [pcc:unverified] Public synthetic data only.

## Ranked hypotheses and decision

1. Replace the singleton guards of #2749 by arbitrary sets of pairs injective modulo h in both coordinates jointly. This permits h² exclusions in one step, including Cartesian windows, coupled shear strips and nonlinear residue-dependent lifts with unbounded spatial extent. Test an exact adaptive optimum by packing and tiling.
2. Remove residue injectivity but retain a cap on the increasing chain length. Rows, antidiagonals and decreasing staircases can contain order B entries. Consecutive triples suggest a linear certificate count. Use as a boundary control.
3. Remove both restrictions. A universal pair rectangle then covers all triples in one step. A lower bound would need semantics or verifier cost. Use this to falsify overbroad interpretations.

The sparse-jet campaign (crypto #7752) and the shared membership study (cryptanalysis #2749, 57b391cdf) motivate testing structural limits before any new solver claim. Neither study proves the following conjecture.

## Primary conjecture

For B ≥ 3 and h ≥ 1, normalize i < j < k < B to x=i, y=j−1, z=k−2. Thus 0 ≤ x ≤ y ≤ z ≤ B−3. Choose any of XY, XZ, YZ per guard. Within its pair set, no two distinct points agree on both residues modulo h. The cost is the number of guards in a cover of every triple. Put n = floor((B−3)/h)+1. Predict an exact minimum floor((n+1)²/4). A single counterexample rejects the formula. Require machine-checked lower and matching upper bounds for arbitrary h and B. No claim that checking a guard costs one field operation.

## Frozen checks

- Exhaustively compare all increasing triples and normalized triples for B=3..9 and h=1..4. Search all six slot permutations and all n+1 cut positions for the block construction. Compare with singleton and row controls. Test three multi-pair mechanisms, including a coupled affine strip and nonlinear residue lift. Independently reconstruct the packing lower bound and verify every incidence. Reject missing guard, duplicate residue and reversed index mutations. Test the unrestricted counterexample.
- Synthetic predicate control on y²=x³+3 over F7, sorted x prefixes 3..6, all 12 finite targets and all signs. Compare exact witness sets with independent arithmetic and reject any certificate hiding a witness. No candidate sees prior panels.
- After tiny validation use fresh combinatorial checks at (B,h)=(13,2),(19,3),(27,4), including incomplete blocks. Fully deterministic, lexicographic enumeration, no RNG or seed. No #2749 holdout data.
- Record incidence counts, maximum factor arity, exact bit precision, cut rank over F2, memory and operation counts for construction, search, extraction and verification. Search is structural. Field evaluation is a separate tiny control. No extrapolation to solving or runtime.
- Local limits per run 120 seconds and 512 MiB for the finite checkers, 600 seconds and 4 GiB for Lean. Preserve censored runs and all negative results. Git only. Independent verification requires separate code and fresh kernel replay. Publish proof assumptions and limits.
