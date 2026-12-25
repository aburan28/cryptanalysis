# Resume: fixed-genus prime-field inversion research

## Goal
Establish a classical generic fixed-genus g>=2 prime-field DLP/index-calculus algorithm with expected p^{o(1)} total work, including setup, relation collection, linear algebra and verification. Keep the goal active until a full proof or user stop. No such proof exists.

## Lead / hypothesis
The target-conditioned AG evaluation code formulation in experiments/prime-field-subexponential/unique_thinned_longsum_representation.md has a unique projective designed-distance word when the thinned base represents a target. A new extension-field determinant compression maps every m-subset of evaluation rows to an additive sum of weighted rank-one symmetric matrices. Cauchy--Binet and Schwartz--Zippel show one random weight panel over F_(p^(g+1)) simultaneously distinguishes true rank-deficient subsets from all full-rank subsets at the unique-witness scale with probability 1-p^(-1+o(1)). This is a cheap supplied-subset test and a new exact search formulation, not an inverter. The next decisive question is whether its promised Boolean weight-m singular-matrix subset sum can be solved or certified empty in K^O(1) 2^O(m)=p^o(1) work.

## Spec
Main note: experiments/prime-field-subexponential/unique_thinned_longsum_representation.md. Fixed schedule K=Theta((log p)^2), m=(g+o(1))*log(p)/loglog(p), d=m-g+1, binom(K,m)=p^(g+o(1)). The proposed reduction uses independent uniform extension-field weights; no experiment or random panel has been run for it. The proof is prose-marked [pcc:unverified], not Lean-formalized. Any future measurement must have a frozen protocol, seed manifest if randomized, pushed source and pre-run Git checkpoint gate. Prior F_31 pair-to-pencil, feedback graph and exact quotient controls are frozen with raw artifacts and replays in this branch and summarized in the note.

## State
Worktree /workspace/fixed-genus-unique-thinning-20261225, branch codex/hasse-multiplicity-followon-20261225, draft PR #3485 at https://github.com/isogeny-labs/cryptanalysis/pull/3485, stacked on PR #3447. The prior exact toy feedback quotient had dimension zero after canonical ruling identities; no generic-curve or DLP conclusion followed. The extension-field determinant derivation was committed and pushed at 680fb2e81c, added to draft PR #3485 and checkpointed. A follow-on proof now shows that after a random section-basis change, a regular corank-one witness has all proper weighted-Gram principal minors nonzero with probability 1-o(1), despite its full determinant being zero. This screens a premature zero-pivot filter only; it has not yet been committed/pushed in this handoff. The missing step remains a target-conditioned positive-and-empty subset search, not rank testing for a supplied subset.

## Next steps
1. Commit and push the proper-principal-minor screen and this handoff; update draft PR #3485 with its exact assumptions and scope. Push a final Git checkpoint.
2. Assess a solver using nonzero minor values or joint kernel/subset selection, with K^O(1) 2^O(m) total work. Account for target-conditioned Riemann--Roch setup, filtering, verification and empty certification. A fixed kernel guess or generic determinant evaluation alone is insufficient.
3. Continue the full generic prime-field fixed-genus goal. Do not claim a subexponential algorithm from this reduction.

## Runs in flight
None. No experiment was launched for the determinant compression.

## Stop and success conditions
Success requires a complete proof of expected p^{o(1)} end-to-end work for generic fixed genus over growing prime fields. A compact determinant reduction, toy graph result or local test does not satisfy this. Keep the goal active.
