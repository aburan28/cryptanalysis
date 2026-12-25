# Resume: fixed-genus prime-field inversion research

## Goal
Establish a classical generic fixed-genus g>=2 prime-field DLP/index-calculus algorithm with expected p^{o(1)} total work, including setup, relation collection, linear algebra and verification. Keep the goal active until a full proof or user stop. No such proof exists.

## Lead / hypothesis
The target-conditioned AG evaluation code in experiments/prime-field-subexponential/unique_thinned_longsum_representation.md has a rare rank-deficient m-subset exactly when the thinned base represents the target. Random extension-field weights make the determinant of a sum of rank-one matrices a simultaneous rank test for all subsets, with p^(-1+o(1)) false-zero risk at the unique-witness scale. A material correction now identifies the effective additive matrix span as D=h^0(L^2)=2m-g+1=O(m), due normal generation and the curve's Schur-square compression; the earlier Theta(d^2) ambient count was an overestimate. The remaining question is whether a nonlinear determinant-aware or bit-level filtration on this O(m)-coordinate additive state can find the witness or certify emptiness in p^o(1) total work.

## Spec
Main note: experiments/prime-field-subexponential/unique_thinned_longsum_representation.md. Fixed schedule K=Theta((log p)^2), m=(g+o(1))*log(p)/loglog(p), d=m-g+1, binom(K,m)=p^(g+o(1)). The reduction uses independent uniform weights in F_(p^(g+1)); no experiment or random panel has been run for it. Its proofs remain prose-marked [pcc:unverified], not Lean-formalized. Any future measurement requires a frozen protocol, seed manifest if randomized, pushed source and a pre-run Git checkpoint gate. Prior F_31 pair-to-pencil, feedback graph and exact quotient controls are frozen with raw artifacts and replays on this branch.

## State
Worktree /workspace/fixed-genus-unique-thinning-20261225, branch codex/hasse-multiplicity-followon-20261225, draft PR #3485 at https://github.com/isogeny-labs/cryptanalysis/pull/3485, stacked on PR #3447. The determinant reduction and proper-principal-minor screen were pushed at 680fb2e81c and 15fbf55f98. The additive-span correction was pushed at 16c58b353b and added to draft PR #3485. A new implicit-output extraction lemma now shows that a regular true witness weighted matrix has corank exactly one with probability at least 1-(d-1)/p^(g+1); its kernel section and base-point scan recover the witness from the matrix sum alone. This lemma passes focused prose lint and the local research gate but has not yet been committed or pushed. This still supplies no positive-and-empty subset-search algorithm.

## Next steps
1. Commit and push the implicit-output extraction lemma and this handoff. Update draft PR #3485 with its assumptions and limits, then push a final Git checkpoint.
2. Pursue a determinant-aware filter or joint kernel/subset solver on the O(m)-coordinate additive state. The solver may return only a singular matrix sum; extraction from its kernel is cheap. Account for target-conditioned Riemann--Roch setup, all list creation and filtering, and empty certification. Exact linear buckets have index at least p and are too coarse for p^o lists; bit predicates and adaptive algebraic filters remain open.
3. Continue the full generic prime-field fixed-genus goal. Do not claim a subexponential algorithm from the compressed state.

## Runs in flight
None. No experiment was launched for the additive-span correction.

## Stop and success conditions
Success requires a complete proof of expected p^{o(1)} end-to-end work for generic fixed genus over growing prime fields. A compact state representation, toy graph result or local test does not satisfy this. Keep the goal active.
