# Resume: fixed-genus prime-field inversion research

## Goal
Establish a classical generic fixed-genus g>=2 prime-field DLP/index-calculus algorithm with expected p^{o(1)} total work, including setup, relation collection, linear algebra and verification. Keep the goal active until a full proof or user stop. No such proof exists.

## Lead / hypothesis
The target-conditioned AG evaluation code in experiments/prime-field-subexponential/unique_thinned_longsum_representation.md has a rare rank-deficient m-subset exactly when the thinned base represents the target. Random extension-field weights and O_g(log p) prime-field signed panels classify ranks, but do not search. The planted-model second moment gives p^(g-1-a+o(1)) false rank drops at every proper level s=d+a. The penultimate residual-point map has Theta(p*m/K)=p^(1-o(1)) distinct points on random unique positive inputs. A new conditional positive reduction isolates a scalar leave-one-out residual norm value: if this large product can be evaluated modulo a linear factor in p^o(1) work for arbitrary restricted bases, O(K^2) calls solve positive and empty instances. No such norm evaluator exists yet.

The current follow-on adds ten concrete compact-residual-norm leads and the exact equivalence between a norm zero query and a degree-(m-1) target coefficient in the integral Jacobian group algebra. An explicit group-algebra array costs p^(g+o(1)); the identity is not an evaluator. A separate Lean draft PR #58 now contains an Init-only proof of the finite Boolean cube support bound used for prime-field sign panels, with no curve geometry or inverter formalized.

A subsequent conditional reduction uses the same Boolean support bound at degree m: if one can compute the parity of a degree-m target coefficient in F_2[J(F_p)] for arbitrary masked subbases in p^o(1) work, t=O(2^m*(K+log N))=p^o(1) random masks simultaneously detect every positive target and every restricted subbase with probability 1-p^-c. Greedy deletion then extracts and verifies a witness with O(K*t) coefficient calls. On a fixed base with constant unique-target density, no masks are needed: K+1 parity calls recover every unique witness and other targets may be skipped for conditional relation collection. The parity coefficient oracle is missing; explicit group-algebra storage costs p^(g+o(1)). The general masked reduction has a rare false-empty preprocessing event and no independent empty certificate.

The sparse-DP screen chooses the first prefix length s with binom(s,m)>=p. For random independent sampled curve points, collision bounds show the degree-m coefficient of that prefix product in F_2[J] has p^(1+o_p(1)) nonzero positions even after parity cancellation. Thus explicit sparse dictionary multiplication has at least p^(1-o(1)) intermediate work. This does not screen compact target-specific circuits.

## Spec
Main note: experiments/prime-field-subexponential/unique_thinned_longsum_representation.md. Fixed schedule K=Theta((log p)^2), m=(g+o(1))*log(p)/loglog(p), d=m-g+1, binom(K,m)=p^(g+o(1)). The reduction uses independent uniform weights in F_(p^(g+1)); no experiment or random panel has been run for it. Its proofs remain prose-marked [pcc:unverified], not Lean-formalized. Any future measurement requires a frozen protocol, seed manifest if randomized, pushed source and a pre-run Git checkpoint gate. Prior F_31 pair-to-pencil, feedback graph and exact quotient controls are frozen with raw artifacts and replays on this branch.

## State
Worktree /workspace/fixed-genus-unique-thinning-20261225, branch codex/hasse-multiplicity-followon-20261225, draft PR #3485 at https://github.com/isogeny-labs/cryptanalysis/pull/3485, stacked on PR #3447. The determinant and incidence results were pushed through 183e054fe8; false-seed screens at 7f9d709a2b and 2d7d86a795; Hasse-jet screen at 546f01e7ac; signed-panel classifier at d18654c910 and its O_g(log p) improvement at caeb3c6d2f; proper rank-drop ladder at ea4a35e6d9. The near-injective penultimate residual-point result and conditional reduction from leave-one-out residual norm evaluation to exact membership and witness extraction were pushed at b81b0c5f61 and appended to draft PR #3485. Focused prose lint, diff check, and local research gate passed. No positive-and-empty subset-search algorithm is known. All new mathematical statements are prose-marked unverified, not Lean-formalized.

## Next steps
1. Pursue lead 1: a target-conditioned compact join of partial sums against the union of kernel fibers, including an empty-case certificate. It must beat the p^(-(g-1)+o(1)) good-seed precision of an incidence-uniform seed oracle, as well as the p^(g+o(1)) direct d-subset frontier. Charge Riemann--Roch setup, list creation, filtering, and verification. Exact linear buckets have index at least p and are too coarse for p^o lists.
2. Pursue the parity coefficient primitive in F_2[J(F_p)] as a potentially cheaper target than exact integer counts or residual norms. Test whether curve-specific coordinates yield a p^o(1) coefficient evaluator on arbitrary masked subbases without expanding the N-dimensional group algebra. The prime-field determinant cannot simply be reduced modulo 2. In parallel, assess a determinant-of-cohomology presentation of the residual divisor. Bound setup, query, deletion and verification work and the empty-case error. If an experiment is needed, freeze and push protocol, code, seed manifest, and pre-run checkpoint first.
3. Continue the full generic prime-field fixed-genus goal. Do not claim a subexponential algorithm from incidence geometry alone.

## Runs in flight
None. No experiment was launched for the additive-span correction.

## Stop and success conditions
Success requires a complete proof of expected p^{o(1)} end-to-end work for generic fixed genus over growing prime fields. A compact state representation, toy graph result or local test does not satisfy this. Keep the goal active.
