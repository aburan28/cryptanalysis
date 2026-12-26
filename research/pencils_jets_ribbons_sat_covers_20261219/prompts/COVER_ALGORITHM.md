You are Claude Mythos 5.1 at maximum reasoning effort. Develop a novel, explicit cover-finding algorithm for elliptic curves over prime fields, with a view toward ECDLP representation-cost improvements. At most 4,000 words; do not run experiments or claim to have browsed. All proposals [pcc:unverified].

Required output:
1. Exact algorithm name, input (curve E/F_p and optional target subgroup), output (cover curve C, map C→E or isogeny/quotient, degree, kernel, ramification, and full certificates).
2. Complete pseudocode for construction, verification, arbitrary-target transport, and independent replay. Include bielliptic/Richelot/fiber-product/Kummer/Jacobian or other auxiliary-object options and clearly identify guaranteed versus heuristic steps.
3. Correctness argument: map existence, degree, kernel, ramification, subgroup preservation, and norm/pushforward identities. State the hardest missing Lean 4 lemma.
4. Full setup/online/memory/descent complexity and comparison against source-native direct PDP, best IC, and same-target rho. Distinguish relation transport from new independent relation supply.
5. At least two fully worked toy examples with exact curves/maps and known-answer checks.
6. Smallest discriminating Rust-first experiment with support/kill criteria, frozen seeds, random-matched controls, censoring, and replay certificate.

Do not claim a useful cover always exists or that cover transport weakens ECDLP. Make the algorithm's failure modes and ineligible curve classes explicit. Emit a complete report before the output cap.
