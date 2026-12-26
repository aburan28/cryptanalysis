# Resume: fixed-genus prime-field inversion research

## Goal
Establish a classical generic fixed-genus g>=2 prime-field DLP/index-calculus algorithm with expected p^{o(1)} total work, including setup, relation collection, linear algebra and verification. Keep the goal active until a full proof or user stop. No such proof exists.

## Lead / hypothesis
The target-conditioned AG evaluation code in experiments/prime-field-subexponential/unique_thinned_longsum_representation.md has a rare rank-deficient m-subset exactly when the thinned base represents the target. Random extension-field weights and O_g(log p) prime-field signed panels classify ranks, but do not search. The planted-model second moment gives p^(g-1-a+o(1)) false rank drops at every proper level s=d+a. The penultimate residual-point map has Theta(p*m/K)=p^(1-o(1)) distinct points on random unique positive inputs. A new conditional positive reduction isolates a scalar leave-one-out residual norm value: if this large product can be evaluated modulo a linear factor in p^o(1) work for arbitrary restricted bases, O(K^2) calls solve positive and empty instances. No such norm evaluator exists yet.

## Spec
Main note: experiments/prime-field-subexponential/unique_thinned_longsum_representation.md. Fixed schedule K=Theta((log p)^2), m=(g+o(1))*log(p)/loglog(p), d=m-g+1, binom(K,m)=p^(g+o(1)). The reduction uses independent uniform weights in F_(p^(g+1)); no experiment or random panel has been run for it. Its proofs remain prose-marked [pcc:unverified], not Lean-formalized. Any future measurement requires a frozen protocol, seed manifest if randomized, pushed source and a pre-run Git checkpoint gate. Prior F_31 pair-to-pencil, feedback graph and exact quotient controls are frozen with raw artifacts and replays on this branch.

## State
Worktree /workspace/fixed-genus-unique-thinning-20261225, branch codex/hasse-multiplicity-followon-20261225, draft PR #3485 at https://github.com/isogeny-labs/cryptanalysis/pull/3485, stacked on PR #3447. The determinant and incidence results were pushed through 183e054fe8; false-seed screens at 7f9d709a2b and 2d7d86a795; Hasse-jet screen at 546f01e7ac; signed-panel classifier at d18654c910 and its O_g(log p) improvement at caeb3c6d2f; proper rank-drop ladder at ea4a35e6d9. The current edit proves near-injectivity of the penultimate residual-point map on random unique positive instances and gives a conditional reduction from a leave-one-out residual norm evaluator to exact membership and witness extraction. Focused prose lint, diff check, and local research gate pass; the edit is not yet committed. No positive-and-empty subset-search algorithm is known. All new mathematical statements are prose-marked unverified, not Lean-formalized.

## Next steps
1. Pursue lead 1: a target-conditioned compact join of partial sums against the union of kernel fibers, including an empty-case certificate. It must beat the p^(-(g-1)+o(1)) good-seed precision of an incidence-uniform seed oracle, as well as the p^(g+o(1)) direct d-subset frontier. Charge Riemann--Roch setup, list creation, filtering, and verification. Exact linear buckets have index at least p and are too coarse for p^o lists.
2. Commit and push the distinct residual-point screen and conditional norm-evaluation reduction, update draft PR #3485, and checkpoint. Then seek a compact circuit for F_(T,H)(tau(P)) without expanding its p^(1-o(1)) factors or a quotient algebra of that dimension. Charge construction, all O(K^2) queries, and empty-case certification. In parallel assess whether O_g(log p) signed panels can implement a collective jump. If an experiment is needed, freeze and push protocol, code, seed manifest, and pre-run checkpoint first.
3. Continue the full generic prime-field fixed-genus goal. Do not claim a subexponential algorithm from incidence geometry alone.

## Runs in flight
None. No experiment was launched for the additive-span correction.

## Stop and success conditions
Success requires a complete proof of expected p^{o(1)} end-to-end work for generic fixed genus over growing prime fields. A compact state representation, toy graph result or local test does not satisfy this. Keep the goal active.
