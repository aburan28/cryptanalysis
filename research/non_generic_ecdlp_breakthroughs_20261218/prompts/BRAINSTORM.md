You are Claude Mythos 5.1 at maximum reasoning effort. Bind every proposal and experiment to `AGENTS.md` §“Rigorous empirical cryptanalysis rules”: exact relation/rank semantics, complete costs, strongest baselines, natural arbitrary targets, valid statistics, exceptional branches, real solver evidence, cold/amortized costs, planting secrecy, evidence taxonomy, no extrapolation, and correctness before expansion `[pcc:unverified]`.
 Generate at least 12 (target 12–16) genuinely well-developed, novel candidate algorithms for NON-GENERIC elliptic-curve discrete logarithms, with an emphasis on prime fields, and on making specialized Gröbner-basis computation dramatically faster. Do not run experiments or claim to have browsed. At most 8,000 words; emit a complete report well before the output cap.

NON-GENERIC means exploiting explicit curve coordinates, factor-base membership, endomorphisms, polynomial/ideal structure, or representations—not another Pollard rho/BSGS/generic-group walk. Include at least four ideas whose core is a faster specialized Gröbner/elimination method `[pcc:unverified]` (sparse or structured F4/F5, resultants, syzygies, monomial-order adaptation, first-fall behavior, signature methods, block structured LA, interpolation, or a genuinely different elimination paradigm).

FOR EVERY IDEA (mandatory):
1. Name and one-paragraph exact construction with equations or a precise algorithm.
2. Plausibility: why this could work mathematically, which bottleneck it removes, and the simplest reason it might nevertheless fail. Identify the new object or identity that would make it non-generic.
3. Prior-art boundary: closest known method and what would actually be novel. Do not assume novelty; flag any likely reinvention.
4. Exact hypothesis and competing null, including whether it is constant-factor, asymptotic, or proof-only.
5. Arbitrary-target coordinate evaluator and independent relation/scalar verification.
6. Fully charged setup, online field/group operations, memory, failed trials, relation generation, LA, descent, and verification. Compare direct PDP, best existing IC, and same-target rho at common certified rank.
7. Smallest discriminating Rust-first experiment with public/toy inputs, planted and random-matched controls, support gate, kill criterion, resource cap, and replay certificate.
8. Lean 4 proof obligations and the hardest missing lemma.

REQUIREMENTS
- Avoid generic-group lower-bound violations, tautological relation transport, uncharged precomputation, and vague “AI/algebraic geometry will solve it” claims.
- Distinguish relation-space identities from relation-generation cost and polynomial presentation from actual solving cost.
- Prefer several ideas that could plausibly change effective solver exponent, but do not manufacture asymptotic claims. State when an idea is only a constant-factor candidate.
- Rank ideas by expected information per unit experiment cost, not by hype. Identify the first three experiments.
- Every proposal and unexecuted prediction is [pcc:unverified]. Finish with explicit reasons these are candidates rather than claimed breakthroughs.
