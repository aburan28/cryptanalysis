# Resume: fixed-genus prime-field inversion research

## Goal
Establish a classical generic fixed-genus g>=2 prime-field DLP/index-calculus algorithm with expected p^{o(1)} total work, including setup, relation collection, linear algebra and verification. Keep the goal active until a full proof or user stop. No such proof exists.

## Lead / hypothesis
The target-conditioned AG evaluation code in experiments/prime-field-subexponential/unique_thinned_longsum_representation.md has a rare rank-deficient m-subset exactly when the thinned base represents the target. Random extension-field weights and O_g(log p) prime-field signed panels make simultaneous rank classifiers, but do not search. The fixed genus gap m-d=g-1 gives a full proper rank-drop ladder: for size s=d+a, 0<=a<=g-2, the new planted-model second moment gives p^(g-1-a+o(1)) rank-deficient subsets disjoint from the unique witness with high probability. Even size m-1 has p^(1+o(1)) false survivors. The additive matrix span is D=h^0(L^2)=2m-g+1=O(m). The remaining question is whether a target-conditioned collective circuit can jump to the final layer or certify emptiness in p^o(1) total work.

## Spec
Main note: experiments/prime-field-subexponential/unique_thinned_longsum_representation.md. Fixed schedule K=Theta((log p)^2), m=(g+o(1))*log(p)/loglog(p), d=m-g+1, binom(K,m)=p^(g+o(1)). The reduction uses independent uniform weights in F_(p^(g+1)); no experiment or random panel has been run for it. Its proofs remain prose-marked [pcc:unverified], not Lean-formalized. Any future measurement requires a frozen protocol, seed manifest if randomized, pushed source and a pre-run Git checkpoint gate. Prior F_31 pair-to-pencil, feedback graph and exact quotient controls are frozen with raw artifacts and replays on this branch.

## State
Worktree /workspace/fixed-genus-unique-thinning-20261225, branch codex/hasse-multiplicity-followon-20261225, draft PR #3485 at https://github.com/isogeny-labs/cryptanalysis/pull/3485, stacked on PR #3447. The determinant and incidence results were pushed through 183e054fe8; false-seed screens at 7f9d709a2b and 2d7d86a795; Hasse-jet screen at 546f01e7ac; signed-panel classifier at d18654c910 and its O_g(log p) improvement at caeb3c6d2f. The current edit extends positive-instance false-seed concentration to all proper rank-drop levels s=d+a, 0<=a<=g-2, and notes the same signed panels classify all those layers. Focused prose lint, diff check, and local research gate pass; edit not yet committed. No positive-and-empty subset-search algorithm is known. All new mathematical statements are prose-marked unverified, not Lean-formalized.

## Next steps
1. Pursue lead 1: a target-conditioned compact join of partial sums against the union of kernel fibers, including an empty-case certificate. It must beat the p^(-(g-1)+o(1)) good-seed precision of an incidence-uniform seed oracle, as well as the p^(g+o(1)) direct d-subset frontier. Charge Riemann--Roch setup, list creation, filtering, and verification. Exact linear buckets have index at least p and are too coarse for p^o lists.
2. Commit and push the proper rank-drop ladder, update draft PR #3485, and checkpoint. Then test whether O_g(log p) random binary panels support a collective jump from the p^(1+o(1)) penultimate layer to the final witness without enumerating it. The full tD state and exact linear buckets do not suffice; the deterministic family reveals support. Explore the fixed-degree complement/Plucker vector, charging every transition and empty-case certification. If an experiment is needed, freeze and push protocol, code, seed manifest, and pre-run checkpoint first.
3. Continue the full generic prime-field fixed-genus goal. Do not claim a subexponential algorithm from incidence geometry alone.

## Runs in flight
None. No experiment was launched for the additive-span correction.

## Stop and success conditions
Success requires a complete proof of expected p^{o(1)} end-to-end work for generic fixed genus over growing prime fields. A compact state representation, toy graph result or local test does not satisfy this. Keep the goal active.
