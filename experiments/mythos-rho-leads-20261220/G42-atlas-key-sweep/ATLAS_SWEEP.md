# G42 atlas sweep — 2026-12-21

The lead atlas is readable (206 YAMLs; the 2026-12-12 KEY lock no longer applies).

- atlas leads parsed: 206 (families: {'exotic': 33, 'generic': 26, 'ic-binary': 23, 'ic-engine': 33, 'ic-prime': 43, 'structure': 19, 'transfer': 29})
- covered by heatmap corpus (304 records): 93
- covered by this batch (imported + curated): 26
- covered by either: 93
- **atlas-only (in neither): 113** — these are the new leads the sweep found:

| id | family | oracle_class | disposition | title |
|---|---|---|---|---|
| LEAD-EXO-augmented-oracle-ggm | exotic | ? | closed_obstructed | Label-valued augmented oracles (endomorphism image, label halving, incidence ove |
| LEAD-EXO-coordinate-revealing-oracles | exotic | ? | open_next_step | Coordinate-revealing oracles (x, y, full point, x-valued halving, field-valued j |
| LEAD-EXO-coordinate-statistic-leakage | exotic | ? | open_next_step | Coordinate-statistic hunts: bias of x/y, slopes, bits, cross-ratios and trace fu |
| LEAD-EXO-cryptoscale-candidate-screen | exotic | ? | exhausted_at_scale | GOAL-CRYPTO-001 discovery screen for a reproducible non-generic crypto-size algo |
| LEAD-EXO-lattice-query-lower-bound | exotic | ? | open_next_step | Lower bound in a lattice-query model: generic algorithms that may also submit co |
| LEAD-EXO-low-degree-algebraic-query-bound | exotic | ? | open_next_step | Low-degree algebraic query lower bound: GGM plus degree-D coordinate tests (theo |
| LEAD-EXO-methodology-instruments | exotic | ? | open_next_step | Program methodology: instrument calibration, nulls, findings promotion (not a co |
| LEAD-EXO-minors-guess-and-determine | exotic | ? | open_next_step | Minors-based and guess-and-determine ECDLP attacks (Mahalanobis line) - charged  |
| LEAD-EXO-ml-learned-models | exotic | ? | open_next_step | Machine learning / neural and RL approaches to ECDLP and its subroutines |
| LEAD-EXO-quantum-ecdlp-resources | exotic | ? | open_next_step | Quantum ECDLP: reversible secp256k1 point-addition circuits for Shor (resource r |
| LEAD-EXO-split-jacobian-projection | exotic | ? | open_next_step | Split-Jacobian projected smoothness and the pair (P,Q) as a genus-2 divisor |
| LEAD-RHO-advice-table-variants | generic | ? | open_next_step | Variants of the advice table: batch-reselected, batch-grown, basin-instrumented  |
| LEAD-RHO-automorphism-class-walks | generic | ? | closed_known | Rho on automorphism/Frobenius orbits: sqrt(2m) on Koblitz, order-4/6 maps on j=1 |
| LEAD-RHO-batched-inversion-shared-pm | generic | ? | closed_known | Batched affine steps: Montgomery simultaneous inversion and the free x(P-Q) besi |
| LEAD-RHO-best-of-candidates-indegree | generic | ? | open_next_step | Step to the better of k candidate images (best of P+R, P-R) to concentrate in-de |
| LEAD-RHO-bsgs-family-memory | generic | ? | closed_known | Baby-step giant-step family (textbook, interleaved, negation, paired, signed-Fro |
| LEAD-RHO-cheaper-step-primitives | generic | ? | open_unexamined | Cheaper step primitives never measured here: tag tracing on EC, point-halving st |
| LEAD-RHO-cheon-aux-acquisition | generic | ? | closed_obstructed | Run Cheon's auxiliary-input algorithm on ordinary ECDLP by generating [x^d]P you |
| LEAD-RHO-cheon-deployed-applicability | generic | ? | open_blocked | Where Cheon stops on deployed parameters: exact r+-1 divisor census times priced |
| LEAD-RHO-cheon-toy-reproduction | generic | ? | open_next_step | Toy reproduction of Cheon's algorithm with memory charged and supplied-input CRT |
| LEAD-RHO-correlated-walks-shared-sums | generic | ? | open_next_step | Correlated walks: one shared index sequence or shared precomputed sums across wa |
| LEAD-RHO-dp-multitarget-precomputation | generic | ? | closed_known | Distinguished points, multi-target batching and Bernstein-Lange precomputation ( |
| LEAD-RHO-ecc2k130-gpu-fpga-throughput | generic | ? | open_next_step | ECC2K-130 kernel throughput on GPU and FPGA (iterations per second per device an |
| LEAD-RHO-ecc2k130-iteration-function | generic | ? | open_next_step | ECC2K-130 iteration function: sigma walk vs v3 table walk vs class-signed sigma  |
| LEAD-RHO-generic-sqrt-lower-bound | generic | ? | closed_obstructed | Beat the square-root exponent with any generic collision algorithm |
| LEAD-RHO-grumpy-store-all-schedules | generic | ? | open_next_step | Exact average-case constant of store-all generic schedules (grumpy giants, compi |
| LEAD-RHO-kangaroo-interval | generic | ? | closed_dominated | Kangaroo / lambda (van Oorschot-Wiener, Gaudry-Schost) as a full-group ECDLP sol |
| LEAD-RHO-lhw-modular-filter-price | generic | ? | open_next_step | Residue-guess price of modular (mod-M) representation filters in prime-order gro |
| LEAD-RHO-lhw-polymem-collision-walks | generic | ? | open_next_step | Low-Hamming-weight DLP with polynomial memory: collision walks on the weight-w c |
| LEAD-RHO-lhw-preprocessing-frontier | generic | ? | open_unexamined | Low-weight DLP with preprocessing: the (P, S, T, epsilon, U) frontier |
| LEAD-RHO-matched-rho-calibration | generic | ? | open_next_step | The matched rho reference itself: finite-size bias and the missing prime medium  |
| LEAD-RHO-native-step-cost | generic | ? | open_next_step | Native cost of one rho step: canonicalisation, field arithmetic and admitted CPU |
| LEAD-RHO-negation-map-fruitless-cycles | generic | ? | closed_known | Negation-map rho on {+-P} classes with fruitless-cycle escape (prime curves) |
| LEAD-RHO-non-automorphism-equivalence | generic | ? | open_unexamined | Equivalence classes larger than Aut(E): quotients by subgroups H of (Z/N)^* |
| LEAD-RHO-pool-class-quotient | generic | ? | open_next_step | Distributed pool v2 walk has no class quotient: add negation (sqrt 2) and Froben |
| LEAD-RHO-prime-gpu-rho | generic | ? | open_blocked | GPU rho on prime and generic binary curves with an admitted CPU/GPU comparison |
| LEAD-RHO-r-adding-walk-mixing | generic | ? | closed_known | Iteration-function choice: Teske r-adding walks, mixing, hashed partitions |
| LEAD-ICB-cofactor-projected-ladder-base | ic-binary | generic | open_next_step | Cofactor-projected factor base ([h]P into the prime-order subgroup) on the rando |
| LEAD-ICB-cofactor-torsion-quotients | ic-binary | generic | open_next_step | Spending the cofactor and 2-torsion of binary curves: quotient labels, k-tree fi |
| LEAD-ICB-composite-degree-c2pnb | ic-binary | algebraic | open_next_step | Composite-degree ANSI X9.62 binary curves (c2pnb176/208/272/304/368): Gaudry-Die |
| LEAD-ICB-decomposition-encoding-and-sat | ic-binary | algebraic | open_next_step | Decomposition-oracle encodings and SAT/enumeration solving of binary PDP: SAT/XO |
| LEAD-ICB-ecc2k130-jacobian-carrier | ic-binary | transfer | open_next_step | ECC2K-130 via a Jacobian carrying the trace-zero abelian variety A (Torelli rari |
| LEAD-ICB-factor-base-subspace-choice | ic-binary | algebraic | exhausted_at_scale | Choice of the factor-base subspace V at fixed dimension (geometric progression,  |
| LEAD-ICB-free-relations-self-collision | ic-binary | generic | exhausted_at_scale | Free relations from self-collisions in the pair-root table (no-probe relations) |
| LEAD-ICB-frobenius-orbit-factor-base | ic-binary | structural | closed_obstructed | Frobenius/endomorphism-invariant factor bases and orbit columns on Koblitz and s |
| LEAD-ICB-frobenius-search-symmetry | ic-binary | structural | open_next_step | Frobenius as a symmetry of the decomposition search: orbit CNF encodings, conjug |
| LEAD-ICB-generic-table-oracle | ic-binary | generic | closed_obstructed | Generic decomposition oracles for Koblitz IC: pair tables, compact-orbit 4-sum,  |
| LEAD-ICB-kic-golden-base-exact-decomp | ic-binary | generic | open_next_step | Co-designed binary factor bases with exact decomposition: affine 2-flats, orbit- |
| LEAD-ICB-koblitz-rho-reference | ic-binary | not_applicable | open_next_step | The matched Koblitz rho reference for binary IC rows: step pricing, signed-Frobe |
| LEAD-ICB-koblitz-setup-phase-cost | ic-binary | engineering | open_next_step | Cutting the reusable set-up of the one-target Koblitz pipeline (Table A), where  |
| LEAD-ICB-large-prime-variants | ic-binary | generic | open_next_step | Single and double large-prime relation collection for binary and Koblitz IC (fre |
| LEAD-ICB-learned-cost-model-factor-base-selection | ic-binary | algebraic | open_next_step | Learned (gated, log-linear) cost model that selects the factor-base subspace at  |
| LEAD-ICB-multi-target-and-portfolio | ic-binary | not_applicable | open_next_step | Batch IC and IC/rho portfolios: amortising the set-up over many targets, restart |
| LEAD-ICB-nonlinear-frob-stable-bases | ic-binary | algebraic | open_next_step | Non-subspace Frobenius-stable factor bases at prime n: trace-spectrum, Hamming b |
| LEAD-ICB-oakley-quintic-tower | ic-binary | algebraic | open_next_step | Gaudry-Diem n = 5 point decomposition on the Oakley EC2N curves over F_{2^155} a |
| LEAD-ICB-orbit-linear-algebra | ic-binary | engineering | exhausted_at_scale | Linear algebra of the orbit-folded relation matrix (equivariant blocks, sparse f |
| LEAD-ICB-prime-degree-algebraic-decomposition | ic-binary | algebraic | open_blocked | Bounded-degree algebraic decomposition (Weil-descended S_{m+1} on subspace bases |
| LEAD-ICB-quasi-subfield-polynomials | ic-binary | algebraic | open_next_step | Quasi-subfield-polynomial factor bases (Huang-Kosters-Petit-Yeo-Yun; Euler-Petit |
| LEAD-ICB-retained-setup-online | ic-binary | generic | closed_dominated | Retained-setup online IC on Koblitz curves (n = 61, 71, 73, 83): online ratio af |
| LEAD-ICB-tau-horner-chain | ic-binary | generic | open_next_step | tau-Horner decomposition chain on Koblitz curves (R = tau^{m-1}P_1 + ... + P_m o |
| LEAD-ICE-banded-relation-graph | ic-engine | ? | open_next_step | Banded and low-treewidth relation graphs and known-RHS suppliers versus prime-fi |
| LEAD-ICE-boolean-f4-f5-f6-engines | ic-engine | ? | closed_dominated | Faster Boolean F4 / F5 / F6-IC / inherited-F4 / matrix-F5 engines for the descen |
| LEAD-ICE-cavity-solving-degree-predictor | ic-engine | ? | exhausted_at_scale | Replica/cavity prediction of solving-degree growth for digit and tower presentat |
| LEAD-ICE-chained-semaev-dreg-vs-semiregular | ic-engine | ? | open_next_step | Degree of regularity of the Boolean chained Semaev system (m = 3, t = 3) against |
| LEAD-ICE-curve-presentation-invariance | ic-engine | ? | open_blocked | Does decomposition difficulty change across an isogeny class, curve model or spe |
| LEAD-ICE-descent-closure-degree-at-scale | ic-engine | ? | open_blocked | Does the MutantXL/F4 closure (refutation) degree of descended S_3/S_4 chains sta |
| LEAD-ICE-gpu-rootfind-oracle | ic-engine | ? | open_blocked | CUDA root-finding 2-decomposition oracle (embarrassingly parallel target x facto |
| LEAD-ICE-homotopy-semaev | ic-engine | ? | open_next_step | Singular-curve p-adic homotopy continuation for Semaev decomposition systems (G3 |
| LEAD-ICE-hybrid-guess-determine-l7 | ic-engine | ? | open_blocked | One-variable specialisation priced as hybrid guess-and-determine on the l = 7 de |
| LEAD-ICE-linearization-excess-fb-prior | ic-engine | ? | open_unexamined | Linearization excess as a factor-base design prior inside descent cells |
| LEAD-ICE-mixed-integer-carry-formulation | ic-engine | engineering | exhausted_at_scale | Mixed Z / F_p decomposition systems: the modular carry as a bounded integer unkn |
| LEAD-ICE-resultant-dixon-bezout | ic-engine | ? | open_next_step | Dixon resultants, Bezoutians and Chow forms for prime-field S4/S5 decomposition  |
| LEAD-ICE-semaev-chain-cost-model | ic-engine | ? | open_next_step | Chain length t, merge-tree topology and memory charging in Semaev's charged cost |
| LEAD-ICE-semaev-solver-degree-lower-bound | ic-engine | algebraic | open_next_step | Lower bounds on solving prime-field Semaev decomposition systems: XL/Macaulay mo |
| LEAD-ICE-semaev-sos-lasserre | ic-engine | ? | open_next_step | Sum-of-Squares / Lasserre SDP relaxations of bounded-box Semaev systems (G33-008 |
| LEAD-ICE-semaev-tensor-rank-waring | ic-engine | ? | open_next_step | Waring / CP low-rank splitting of Semaev S4/S5 tensors and fixed-target rank dro |
| LEAD-ICE-subspace-frobenius-chain-mod-n | ic-engine | ? | open_blocked | "All roots in V" as a Frobenius chain modulo N(X) = prod (X - x_i): a degree-2 b |
| LEAD-ICE-survey-propagation-semaev | ic-engine | ? | open_next_step | Survey Propagation / belief-propagation diagnostics on prime-field Semaev-SAT en |
| LEAD-ICE-syzygy-cascade-signatures | ic-engine | ? | open_blocked | Exploiting the degree-born non-rewritable syzygy (F5 signature) cascade of Semae |
| LEAD-ICE-two-core-colg-pivot-extraction | ic-engine | ? | open_next_step | Matched 2-core homogeneous RREF / Wiedemann col_G-pivot extraction eliminating c |
| LEAD-ICP-auxiliary-curve-torsion-base | ic-prime | algebraic | open_unexamined | Auxiliary-curve torsion factor base via x-only ladder: B-torsion x-values on E_a |
| LEAD-ICP-determinant-method-oracle | ic-prime | algebraic | exhausted_at_scale | Determinant-method (Bombieri-Pila / Heath-Brown, p-adic) auxiliary curves as a d |
| LEAD-ICP-deuring-isogeny-factor-base | ic-prime | structural | open_unexamined | Deuring / isogeny-graph smoothness factor bases (G32-002): compositions of small |
| LEAD-ICP-farey-rational-factor-base | ic-prime | algebraic | open_next_step | Farey / rational-reconstruction factor bases and multihomogeneous Jochemsz-May d |
| LEAD-ICP-frobenius-mobius-self-gluing | ic-prime | transfer | closed_obstructed | Universal order-3 Frobenius PGL_2(F_p) (2,2)-self-gluing C_{EE}/F_p, 1-inversion |
| LEAD-ICP-function-field-mirror | ic-prime | algebraic | exhausted_at_scale | Function-field mirror: run the lattice decomposition program in F_q[t]/(pi), whe |
| LEAD-ICP-gamma0-binary-form-decomposition | ic-prime | structural | exhausted_at_scale | Decomposition as a Gamma_0(p) representation problem for binary quadratic forms  |
| LEAD-ICP-heegner-norm-free-relations | ic-prime | structural | exhausted_at_scale | Heegner points and Kolyvagin norm relations, reduced mod p, as a free-relation s |
| LEAD-ICP-kummer-ladder-height-closure | ic-prime | transfer | exhausted_at_scale | Height-closed Kummer ladders on small-coefficient curves as a relation source |
| LEAD-ICP-lift-fixed-rank-fresh-mask-over-q | ic-prime | transfer | closed_obstructed | Lifting to E/Q with fixed rank r, fresh uniform masks and polynomial-size lifts  |
| LEAD-ICP-public-score-list-decoder | ic-prime | algebraic | open_next_step | Unknown-word public reliability scores and full list-decoder cost for elliptic A |
| LEAD-ICP-squarefree-mordell-weil-collisions | ic-prime | transfer | exhausted_at_scale | Global relations from small-x points sharing a quadratic field (squarefree-part  |
| LEAD-ICP-vieta-conic-square-sieve | ic-prime | algebraic | exhausted_at_scale | Vieta-conic sieve: 2-decompositions as points of the symmetric-quotient conic, s |
| LEAD-STR-function-field-iwasawa-tower | structure | ? | closed_obstructed | Function-field Iwasawa theory: Selmer growth of an elliptic surface along a non- |
| LEAD-STR-glv-gls-isogeny-loop-scalar-mult | structure | ? | open_next_step | GLV/GLS and isogeny-loop endomorphisms, neighbour-model routing (known-scalar mu |
| LEAD-STR-koblitz-volcano-descendants | structure | ? | open_next_step | Curves below a binary Koblitz curve in its volcano (ECC2K-130, K-163, K-283, m=3 |
| LEAD-STR-safecurves-parameter-audit | structure | ? | closed_known | SafeCurves-style parameter audits (twist security, completeness, ladder, cofacto |
| LEAD-TRF-ciani-plane-quartic-cubic-descent | transfer | ? | open_next_step | Galois-twisted Ciani V_4 smooth plane-quartic genus-3 Weil descent (F_{q^3} -> F |
| LEAD-TRF-cover-catalog-jacobian-transfer | transfer | ? | open_blocked | Catalogued cover maps (1,940 prime quadratic pullbacks, 160 binary cubic pullbac |
| LEAD-TRF-crt-semaev-joint | transfer | ? | open_next_step | Multi-curve CRT / simultaneous shared-scalar Semaev and joint lattice attacks (G |
| LEAD-TRF-curve-parameter-transfer-audits | transfer | ? | closed_known | Transfer-safety audits of deployed curves: embedding degree, anomaly, twist, sub |
| LEAD-TRF-ghs-binary-composite | transfer | ? | closed_known | GHS / generalized GHS Weil descent (with Galbraith-Hess-Smart isogeny walks) for |
| LEAD-TRF-jv-nagao-genus2-cover-decomp | transfer | ? | closed_dominated | Nagao decomposition on a genus-2 cover of E(F_{p^6}) (examples/jv_cover.rs), wit |
| LEAD-TRF-jv-sieve-fp6-weak-class | transfer | ? | open_next_step | Joux-Vitse cover-and-decomposition sieve on the weak class of E(F_{p^6}) (genus- |
| LEAD-TRF-mov-small-embedding-degree | transfer | ? | closed_known | MOV / Frey-Rueck pairing transfer of the ECDLP to F_{p^k}^* for small embedding  |
| LEAD-TRF-odd-char-descent-smith-quartic | transfer | ? | open_blocked | Odd-characteristic Weil descent onto genus 3, then Smith's isogeny to a plane qu |
| LEAD-TRF-odd-prime-ghs-cover-floor | transfer | ? | open_next_step | Odd-characteristic GHS cover genus floors at prime extension degree and their is |
| LEAD-TRF-quartic-genus5-humbert-cover | transfer | ? | open_next_step | Quartic-extension genus-5 (twisted Humbert) cover of E/F_(q^4), odd q, with inde |
| LEAD-TRF-signature-calculus-euler-system | transfer | ? | closed_obstructed | Signature calculus (Huang-Raskind global duality) fed by Euler-system classes (K |
| LEAD-TRF-small-genus-cover-general | transfer | ? | open_next_step | Find small-genus GHS/Kummer covers beyond the Joux-Vitse weak class (other confi |
| LEAD-TRF-teske-trapdoor-fp6-weak-class | transfer | ? | open_unexamined | Teske-style trapdoor over F_{p^6} built on the Joux-Vitse weak class |
| LEAD-TRF-trace-level-gluing-and-kuhn-covers | transfer | ? | open_next_step | Odd-prime trace anti-isometry gluing (ell | t_E), degree-3 Chebyshev-Kuhn coset- |
| LEAD-TRF-weil-restriction-jacobian-class | transfer | ? | open_next_step | Genus-n Jacobians in the isogeny class of a Weil-restricted elliptic curve |

## Disposition distribution (atlas)

```
  76  open_next_step
  40  closed_obstructed
  33  exhausted_at_scale
  26  open_blocked
  15  closed_known
   9  open_unexamined
   7  closed_dominated
```

## Parse errors

none
