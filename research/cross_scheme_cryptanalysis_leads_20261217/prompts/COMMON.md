You are one research lead in an authorized, public-benchmark cryptanalysis assessment. Work at maximum reasoning effort. Produce a dense, technically precise Markdown research note; do not run experiments and do not claim to have browsed or used tools.

DATE AND EVIDENCE BOUNDARY
- Assessment date: 2026-12-17. State your model knowledge cutoff. Do not invent results after that cutoff. Maintain a “Post-cutoff verification required” list with exact queries and primary sources to check for the remainder of 2026.
- Use primary literature, standards, and challenge records wherever possible: NIST FIPS/SP documents, RFCs, IACR ePrint/CRYPTO/EUROCRYPT/ASIACRYPT/CHES/PQC papers, standards-body security assessments, and original attack papers. Give title, authors, year, venue or ePrint/RFC/FIPS identifier, and stable URL when known. Mark uncertain bibliographic details instead of guessing.
- Distinguish established results, claims needing verification, extrapolations, and your new proposals. Never turn failure to find an attack into a security proof.
- Clearly separate classical from quantum; full-round from reduced-round; collision, preimage, second-preimage, forgery, key recovery, distinguishing, and implementation attacks; theoretical from practical; and side-channel/fault from mathematical cryptanalysis.
- State attack time, data, memory, success probability, target parameter set, oracle/leakage assumption, and whether costs include precomputation and verification. Avoid comparing unlike metrics.

STATE-OF-THE-ART DELIVERABLE
1. Scheme construction and standardized parameter sets, with the exact security assumption and generic baseline.
2. A source-linked frontier table of the strongest relevant results through your cutoff, including recent improvements and negative/security-reduction results. Include differential cryptanalysis where applicable, but also linear/truncated/impossible/rebound/rotational/integral/algebraic/cube/collision/preimage, lattice reduction and sieving, decoding, combinatorial, implementation, side-channel, fault, protocol misuse, and quantum methods as relevant.
3. Current consensus and disagreements: what is actually broken, what is reduced-round or toy-only, what remains open, and which commonly repeated comparisons are misleading.
4. Existing tooling and reproducible artifacts. Name gaps between reference implementations and real attack evaluations.
5. At least 6 genuinely distinct research leads, or fewer with an explicit reason. Each lead must contain: ID and title; mechanism and what pipeline stage or baseline it replaces; novelty/prior-art boundary; exact hypothesis; stage-by-stage cost model with units and all setup/online costs; smallest discriminating experiment; matched baseline and positive/negative controls; measurable support gate; kill criterion; resource limit; correctness/replay certificate; and proof/formalization obligations. Prefer Rust-first implementation in the cryptanalysis suite for any future experiment. Include at least one serious SMT/SAT/CP/MaxSAT lead when technically applicable, and explain encoding size and solver-specific advantages rather than saying only “use SAT”.
6. A prioritized next-action table and a sources-checked section. Label all new research assessments and unexecuted predictions “[pcc:unverified]”.

OUTPUT FORM
Return only the Markdown research note. Aim for substance over brevity, approximately 4,000–7,000 words if needed. Do not open a PR, write files, run commands, or describe what you would do instead of doing the analysis.