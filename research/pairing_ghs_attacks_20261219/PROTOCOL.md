# Pairing and generalized GHS screen protocol

Frozen 2026-12-19 before experimental outcomes. Model request: Mythos 5.1, maximum reasoning. Scope: public and toy instances only.

## Problem separation

P0 must distinguish all four statements:

1. source ECDLP reduced by a nondegenerate pairing to a DLP in a subgroup of `F_{q^k}^*`;
2. unconstrained pairing inversion: find any `(P,Q)` with `e(P,Q)=z`;
3. fixed-`P` or fixed-`Q` inversion;
4. target-group DLP and its extension-field algorithms.

A bilinearity preimage is not scalar recovery. A pairing implementation alone leaves the target-field DLP unresolved. A cover is not a GHS attack.

## P1 — pairing semantic controls

For a small cyclic toy pairing image, exhaust all exponents and verify nondegeneracy, bilinearity, the unconstrained-preimage construction, and the obstruction to fixed-point inversion when the target logarithm is unknown. Include the point at infinity, zero target, wrong subgroup, and degenerate pairing. Record group operations and extension-field operations separately.

Prediction: unconstrained inversion has an explicit witness in the symmetric nondegenerate image; fixed-point inversion remains a DLP. Falsifier: an alleged fixed-point witness that does not pair to the target under independent evaluation.

## P2 — MOV/target-field ledger

For each public toy curve, freeze `(E/F_q,G,Q,r,k)` and accept `Q` only by coordinates. Compute `k` exactly, clear cofactors, verify subgroup membership and `e(G,Q)=e(G,G)^d` only after recovery. Compare against same-target rho in the source group and the best applicable target-field DLP baseline. Charge pairing setup, Miller loop, final exponentiation, cofactor clearing, target-field arithmetic, memory, linear algebra/descent, and verification.

Prediction: the reduction changes the algorithm family, not the subgroup order. Falsifier: reporting `k log q` as the subgroup size or omitting final-exponentiation/target descent work.

## P3 — GHS admission screen

A candidate must specify source curve and field, extension degree, explicit equations, geometric irreducibility and smoothness/resolution, nonconstant cover degree, source and cover genera, norm/conorm or correspondence, Jacobian transport, relation column semantics, target descent, and complete cost. All exceptional fibers, singularities, automorphism orbits, torsion, repeated support, and infinity branches must be enumerated.

Use fresh arbitrary out-of-base targets. Common certified rank is required for shared linear algebra; per-arm native ranks are reported separately. Controls include reducible and constant maps, wrong transport, wrong sign, and genus blowup.

Prediction: cover existence alone does not reduce cost. Falsifier: missing transport/descent, planted-only targets, or a claimed comparison in incompatible column spaces.

## P4 — prioritized experiments before outcomes

1. **Fixed-point inversion versus unconstrained inversion semantic fixture.** Cheapest and highest information: prevents a whole class of false pairing-inversion claims.
2. **Odd-characteristic low-degree GHS cover census with transport.** Enumerate explicit toy covers, but stop at `BLOCKED` where Jacobian transport or arbitrary-target descent is absent.
3. **Frobenius/cyclotomic target decomposition.** Test whether quotient components reduce relation/search work after charging projection and reconstruction; baseline is the best target-field solver, not naive rho in the whole field.
4. **Hyperelliptic/Kummer and non-Weierstrass GHS transport.** Pursue only after an explicit nonconstant map and certified target lift exist.
5. **Cross-target pairing precomputation.** Report cold and amortized costs separately and hold out fresh targets and curves.

No end-to-end performance experiment starts until its applicable admission blockers are empty. No growing-size or sub-rho claim is licensed by these toy controls.

## Reproducibility and evidence

Deterministic exhaustive toy fixtures use seed `0`; any later randomized experiment requires a separate frozen manifest with logical child streams. Preserve all rejected and censored cases. Independent replay must recompute curve/pairing/cover identities from committed inputs. All results remain `[pcc:unverified]` until signed PCC standing says otherwise.
