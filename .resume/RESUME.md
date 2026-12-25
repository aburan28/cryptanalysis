# Resume: fixed-genus prime-field inversion research

## Goal
Establish a classical generic fixed-genus g>=2 prime-field DLP/index-calculus algorithm with expected p^{o(1)} total work, including setup, relation collection, linear algebra and verification. Keep the goal active until a full proof or user stop. No such proof exists.

## Lead / hypothesis
The target-conditioned AG evaluation code in experiments/prime-field-subexponential/unique_thinned_longsum_representation.md has a rare rank-deficient m-subset exactly when the thinned base represents the target. Random extension-field weights make the determinant of a sum of rank-one matrices a simultaneous rank test for all subsets, with p^(-1+o(1)) false-zero risk at the unique-witness scale. A new prime-field-only alternative uses t=Theta(2^d log p)=p^o(1) independent signed panels; the Boolean-cube support bound makes their joint false-zero risk p^(-2+o(1)) uniformly over all candidate subsets. The effective additive matrix span is D=h^0(L^2)=2m-g+1=O(m), but the signed joint state has tD coordinates. The kernel-incidence resolution, planted false-seed screen, and Hasse-jet self-reduction constrain simple search routes. The remaining question is whether a target-conditioned collective circuit can select useful fibers or certify emptiness in p^o(1) total work.

## Spec
Main note: experiments/prime-field-subexponential/unique_thinned_longsum_representation.md. Fixed schedule K=Theta((log p)^2), m=(g+o(1))*log(p)/loglog(p), d=m-g+1, binom(K,m)=p^(g+o(1)). The reduction uses independent uniform weights in F_(p^(g+1)); no experiment or random panel has been run for it. Its proofs remain prose-marked [pcc:unverified], not Lean-formalized. Any future measurement requires a frozen protocol, seed manifest if randomized, pushed source and a pre-run Git checkpoint gate. Prior F_31 pair-to-pencil, feedback graph and exact quotient controls are frozen with raw artifacts and replays on this branch.

## State
Worktree /workspace/fixed-genus-unique-thinning-20261225, branch codex/hasse-multiplicity-followon-20261225, draft PR #3485 at https://github.com/isogeny-labs/cryptanalysis/pull/3485, stacked on PR #3447. The determinant reduction, proper-principal-minor screen, additive-span correction, and implicit-output extraction lemma were pushed through cff11c60df. The projective kernel-incidence resolution, its Gauss normal s^2 and geometric irreducibility, first nontrivial dependent-d-subset frontier, and ten incidence-derived solver leads were pushed at 183e054fe8. An incidence-uniform false-seed precision bound was pushed at 7f9d709a2b. The high-probability false-seed result on random positive unique instances was pushed at 2d7d86a795. The exact Gauss-gradient and Hasse-jet screen was pushed at 546f01e7ac. The prime-field signed-panel classifier with t=Theta(2^d log p) panels and its enlarged-state limit were pushed at d18654c910 and appended to draft PR #3485. Focused prose lint, diff check, and local research gate passed. No positive-and-empty subset-search algorithm is known. All new mathematical statements are prose-marked unverified, not Lean-formalized.

## Next steps
1. Pursue lead 1: a target-conditioned compact join of partial sums against the union of kernel fibers, including an empty-case certificate. It must beat the p^(-(g-1)+o(1)) good-seed precision of an incidence-uniform seed oracle, as well as the p^(g+o(1)) direct d-subset frontier. Charge Riemann--Roch setup, list creation, filtering, and verification. Exact linear buckets have index at least p and are too coarse for p^o lists.
2. Test whether binary panels support a determinant-aware merge rule whose state remains p^o(1) and whose filtering retains the planted witness. The tD full state and exact linear buckets do not suffice. Compare any proposed merge against the original one-panel extension-field construction, charging every panel. If an experiment is needed, freeze and push protocol, code, seed manifest, and pre-run checkpoint first.
3. Continue the full generic prime-field fixed-genus goal. Do not claim a subexponential algorithm from incidence geometry alone.

## Runs in flight
None. No experiment was launched for the additive-span correction.

## Stop and success conditions
Success requires a complete proof of expected p^{o(1)} end-to-end work for generic fixed genus over growing prime fields. A compact state representation, toy graph result or local test does not satisfy this. Keep the goal active.
