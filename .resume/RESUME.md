# Resume: fixed-genus prime-field inversion research

## Goal
Establish a classical generic fixed-genus g>=2 prime-field DLP/index-calculus algorithm with expected p^{o(1)} total work, including setup, relation collection, linear algebra and verification. Keep the goal active until a full proof or user stop. No such proof exists.

## Lead / hypothesis
The target-conditioned AG evaluation code in experiments/prime-field-subexponential/unique_thinned_longsum_representation.md has a rare rank-deficient m-subset exactly when the thinned base represents the target. Random extension-field weights make the determinant of a sum of rank-one matrices a simultaneous rank test for all subsets, with p^(-1+o(1)) false-zero risk at the unique-witness scale. A material signed-panel improvement uses the fixed genus gap m-d=g-1: complementing the degree-d determinant on the sign cube yields a degree-(g-1) polynomial. Thus O_g(log p) random prime-field signed panels jointly classify all candidate subsets with false-zero risk p^(-2+o(1)); a deterministic family of O_g(K^(g-1)) panels classifies them exactly but explicitly reveals support through singleton flips. The additive matrix span is D=h^0(L^2)=2m-g+1=O(m), while the joint panel state has tD coordinates. The remaining question is whether a target-conditioned collective circuit can search or certify emptiness in p^o(1) total work.

## Spec
Main note: experiments/prime-field-subexponential/unique_thinned_longsum_representation.md. Fixed schedule K=Theta((log p)^2), m=(g+o(1))*log(p)/loglog(p), d=m-g+1, binom(K,m)=p^(g+o(1)). The reduction uses independent uniform weights in F_(p^(g+1)); no experiment or random panel has been run for it. Its proofs remain prose-marked [pcc:unverified], not Lean-formalized. Any future measurement requires a frozen protocol, seed manifest if randomized, pushed source and a pre-run Git checkpoint gate. Prior F_31 pair-to-pencil, feedback graph and exact quotient controls are frozen with raw artifacts and replays on this branch.

## State
Worktree /workspace/fixed-genus-unique-thinning-20261225, branch codex/hasse-multiplicity-followon-20261225, draft PR #3485 at https://github.com/isogeny-labs/cryptanalysis/pull/3485, stacked on PR #3447. The determinant reduction, proper-principal-minor screen, additive-span correction, and implicit-output extraction lemma were pushed through cff11c60df. The projective kernel-incidence resolution and ten incidence-derived solver leads were pushed at 183e054fe8. The false-seed screens were pushed at 7f9d709a2b and 2d7d86a795. The exact Gauss-gradient and Hasse-jet screen was pushed at 546f01e7ac. The original prime-field signed-panel classifier with t=Theta(2^d log p) panels was pushed at d18654c910. The current edit tightens this to O_g(log p) random panels using complement degree g-1 and adds a deterministic O_g(K^(g-1)) panel family with an explicit support-leakage limit. Focused prose lint, diff check, and local research gate pass; the edit is not yet committed. No positive-and-empty subset-search algorithm is known. All new mathematical statements are prose-marked unverified, not Lean-formalized.

## Next steps
1. Pursue lead 1: a target-conditioned compact join of partial sums against the union of kernel fibers, including an empty-case certificate. It must beat the p^(-(g-1)+o(1)) good-seed precision of an incidence-uniform seed oracle, as well as the p^(g+o(1)) direct d-subset frontier. Charge Riemann--Roch setup, list creation, filtering, and verification. Exact linear buckets have index at least p and are too coarse for p^o lists.
2. Commit and push the constant-detection signed-panel improvement and deterministic family, update draft PR #3485, then checkpoint. Next test whether O_g(log p) random binary panels support a determinant-aware merge whose filtering retains the planted witness. The full tD state and exact linear buckets do not suffice; the deterministic family also reveals support. Compare against the one-panel extension-field construction, charging every panel. If an experiment is needed, freeze and push protocol, code, seed manifest, and pre-run checkpoint first.
3. Continue the full generic prime-field fixed-genus goal. Do not claim a subexponential algorithm from incidence geometry alone.

## Runs in flight
None. No experiment was launched for the additive-span correction.

## Stop and success conditions
Success requires a complete proof of expected p^{o(1)} end-to-end work for generic fixed genus over growing prime fields. A compact state representation, toy graph result or local test does not satisfy this. Keep the goal active.
