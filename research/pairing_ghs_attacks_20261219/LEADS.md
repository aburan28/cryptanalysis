# Pairing attacks and generalized GHS: prioritized lead register

Status: research proposals and scoped negatives only. No end-to-end attack, growing-size exponent, or sub-rho result is established. `[pcc:unverified]` applies to all executable self-checks until independent PCC standing exists.

## 1. Pairing-inversion semantics and degeneracy screen — highest information / lowest cost

**Construction.** For nondegenerate `e:G×G→μ_r`, a known representation `z=e(G,G)^a` tautologically gives `([a]G,G)`. For an arbitrary coordinate/group-encoding target `z`, recovering `a` is itself the target-group DLP. Allowing both inputs to vary does not remove that obstruction: fixing the second input to `G` is already a valid unrestricted inversion strategy. Degenerate inputs, wrong subgroups, and non-image targets must be rejected rather than assigned a witness.

**Cost/baseline.** Known-exponent witnesses cost only scalar multiplication and verification, but are planted controls. Arbitrary-target unconstrained and fixed-point inversion retain the best applicable target-group DLP plus pairing costs. No easy general inversion or new attack is asserted.

**Experiment/falsifier.** Exhaust a toy cyclic group, including zero, infinity, wrong-subgroup and non-image targets. Any claimed fixed-point witness is independently re-paired. This screen falsifies attempts to relabel bilinearity as recovery.

## 2. MOV/Frey–Rück with cyclotomic/Frobenius quotient bookkeeping

**Construction.** After embedding into `μ_r⊂F_{q^k}^×`, split exponentiation and relation work using the cyclotomic subgroup and Frobenius quotient where the parameterization permits it. Record `q`, `k`, `r`, `Φ_k(q)`, cofactor, and every norm/projection.

**Applicability.** Pairing-friendly curves with explicit reduction; exceptional branches are small `k`, large `k`, degenerate pairing, and cofactor mistakes.

**Cost/baseline.** Miller loop + final exponentiation + the best applicable target-field NFS/FFS or generic subgroup solver. Projection is useful only if reconstruction and lost components are charged. Baseline is not naive rho in all of `F_{q^k}^×`.

**Experiment/falsifier.** Compare exact exponent ledgers and arbitrary target recovery against direct target-group solving. A quotient table that drops the discrete log or pays more than it saves is a negative result.

## 3. Reusable final-exponentiation and Miller-structure precomputation

**Construction.** Share curve-dependent decomposition, Frobenius powers, and fixed-base tables across many targets; keep target-dependent Miller and descent work separate.

**Cost/baseline.** Cold cost includes table construction and memory; amortized cost is reported only for a frozen target count. Compare with the best existing pairing implementation and same-target rho.

**Experiment/falsifier.** Fresh arbitrary targets on a held-out curve family. This is at most a constant-factor engineering lead; falsified as an algorithmic lead if only setup moved off the ledger.

## 4. Norm/trace projected target relations with CRT recovery

**Construction.** First test the standard MOV obstruction: when `r | Φ_k(q)`, the norm to a proper subfield `F_{q^d}` can annihilate every element of `μ_r`, since `N(ζ)=ζ^((q^k-1)/(q^d-1))=1`. Only a non-annihilating projection with explicit subgroup orders and kernels may proceed to component solving and CRT reconstruction.

**Cost/baseline.** Charge the annihilation screen, all norm maps, failed lifts, kernel searches, component solvers, and reconstruction. A smaller projected group is not automatically useful and can carry zero target information.

**Experiment/falsifier.** Exhaust small extension fields and arbitrary target exponents. Reject whenever the target is not determined or total component cost exceeds direct solving.

## 5. Fixed-point pairing inversion as a structured algebraic system

**Construction.** Unknown input coordinates plus Miller-loop equations define a fixed-point inversion system. Compare sparse resultants/Gröbner methods against the target DLP, including denominator elimination and point-at-infinity branches.

**Cost/baseline.** Full polynomial setup, arithmetic, root finding, wrong-chart failures, memory, and verification; baseline is fixed-point inversion through the pairing DLP.

**Experiment/falsifier.** Tiny public curves only, arbitrary target coordinates. Blocked unless a complete solver and growing-size evidence exist. A small matrix alone does not establish a complexity gain.

## 6. Weil restriction of the target-field algebraic torus

**Construction.** Restriction of `μ_r` or a cyclotomic torus to the base field gives norm-one polynomial equations. Seek relation structure unavailable in the extension representation.

**Cost/baseline.** Include torus representation, norm equations, polynomial degree, relation failures, and target descent; compare with NFS/FFS and subgroup rho.

**Experiment/falsifier.** Compute full-system ideals and exact ranks on tiny fields. Blocked if the equations merely restate norm one with exponential degree or no target lift.

## 7. Odd-characteristic low-degree GHS cover census

**Construction.** For `E/F_{q^n}`, small `n`, enumerate explicit function-field covers `C→P^1` with a nonconstant map from Weil restriction data, then construct norm/conorm or a correspondence on Jacobians.

**Applicability.** Odd characteristic and non-Weierstrass models are included; reducible restrictions, singular special fibers, constant maps, and genus blowup are explicit failures.

**Cost/baseline.** Cover discovery + desingularization + transport + relation collection + LA + arbitrary-target descent + verification, against same-target automorphism-aware rho and best existing IC.

**Experiment/falsifier.** Certify geometry first, then lift fresh out-of-base targets. Stop at `BLOCKED` if transport or descent is absent. No cover-only performance claim.

## 8. Hyperelliptic and Kummer-surface transfer

**Construction.** Generalize GHS through explicit divisor correspondences between Jacobians; test whether Kummer reductions preserve enough sign/orbit data for reconstruction.

**Cost/baseline.** Canonical divisor representation, Mumford arithmetic, sign recovery, orbit/torsion handling, and full descent. Common certified rank is required across compared arms.

**Experiment/falsifier.** Genus 2 toy Jacobians with repeated abscissae, infinity, fixed orbits, and wrong-sign controls. A Kummer-only equality is insufficient for full-point recovery.

## 9. Non-Weierstrass and `C_{a,b}` curve descent

**Construction.** Use their natural plane models and function-field bases to seek lower-genus covers rather than first converting blindly to Weierstrass form.

**Cost/baseline.** Charge model conversion if used, places at infinity, singular resolution, divisor transport, and all exceptional fibers. Compare with native Jacobian arithmetic.

**Experiment/falsifier.** Small `C_{3,4}`/`C_{3,5}` examples with independent place arithmetic. Falsified if genus/degree growth destroys the relation budget or transport is nonconstructive.

## 10. GHS on pairing-friendly tower fields

**Construction.** Treat a pairing-friendly extension tower as a Weil-restriction input and ask whether a cover transfers either the source ECDLP or target torus DLP to a different Jacobian.

**Cost/baseline.** Keep source ECDLP and target DLP separate. Charge tower flattening, cover construction, transport, and target-field baseline; pairing-friendly structure alone is not evidence of vulnerability.

**Experiment/falsifier.** One tiny tower with explicit irreducibility and Jacobian map. Blocked if only norm equations or a cover with no target descent are available.

## Ranking and next actions

Expected information per experiment cost ranks **1**, then **7**, then **2/4**, then **8/9**, with **3** as engineering-only and **5/6/10** high-risk algebraic programs. Immediate artifacts are the semantic fixture and the GHS admission screen. Every other lead remains blocked pending the explicit constructions above.
