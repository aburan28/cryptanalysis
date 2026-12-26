# Pairing attacks and generalized GHS / Weil descent — research request

Use maximum reasoning. Develop concrete, falsifiable ideas and leads, not claims of a break. Cover both (A) pairing-based attacks and (B) extensions of GHS/Weil descent to other curve types and fields. Every proposal must include a theorem or explicit construction, full cost, toy experiment, arbitrary-target verification, strongest baseline, and a blocker to any security claim.

## A. Pairing attacks

Analyze at least MOV/Frey–Ruck reduction, embedding-degree and subgroup selection, final exponentiation, Frobenius/eigenvalue structure, target-group DLP, pairing inversion, fixed-point inversion, and cross-target batching. Distinguish exactly:
- ECDLP in G1/G2 versus DLP in the degree-k extension target group;
- pairing inversion (find any P,Q with e(P,Q)=z) versus fixed-P inversion and fixed-Q inversion;
- bilinearity identities from actual discrete-log recovery;
- Tate/Ate/optimal-Ate pairing specifics and denominator elimination;
- cofactor clearing, subgroup membership, nondegeneracy, and degenerate/exceptional inputs;
- setup, exponentiation, extension-field arithmetic, memory, LA/descent, and verification costs.

Seek genuinely new mechanisms: low-degree norm/trace projections, Frobenius quotient decomposition, subfield or cyclotomic relation filters, lattice/CRT target descent, cover/Weil restriction of the target-field DLP, fixed-point algebraic systems, and reusable precomputation. State whether each is merely an implementation optimization, a different problem, or a candidate complexity change. Compare against best target-field NFS/FFS variants and same-target Pollard rho, not naive multiplication.

## B. GHS and generalized Weil descent

Analyze elliptic curves over composite-degree extension fields, binary and odd characteristic, hyperelliptic Jacobians of genus >=2, Kummer surfaces, quartic and non-Weierstrass models, Cab curves, and pairing-friendly curves. Explain the actual GHS chain: Weil restriction, cover construction, norm/conorm or correspondence, Jacobian transport, factor-base relations, and target descent. Include necessary conditions and known failure modes: genus blowup, geometric reducibility, singular covers, non-isogenous/no nonconstant map, exceptional fibers, degree and extension-degree thresholds, and destructive transport.

For each extension lead, pin x-only versus full-divisor relations, canonical representatives, orbit/torsion bookkeeping, common certified rank, and arbitrary out-of-base targets. Include explicit small-field toy constructions and independent verification. Separate a cover existence result from a faster DLP algorithm. Do not infer asymptotic advantage from toy matrices.

## Deliverable

Return a compact prioritized list of 8–12 ideas with:
1. precise construction and novelty;
2. applicability and exceptional branches;
3. full cost and strongest baseline;
4. smallest discriminating experiment;
5. predicted evidence type and falsifier;
6. dependencies and rank by expected information per experiment cost.

Highlight the two best next experiments. No unsupported sub-rho or pairing-break claims.
