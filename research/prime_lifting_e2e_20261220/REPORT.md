# Prime-field E2E and non-generic relation algorithms

Status: the native Xedni lifting pipeline passes its finite coordinate-only control, and the N=8/N=12
lifting-relation screens are bounded nulls. The static two-chord SAT lead remains solver-admission unresolved:
the existential circuit timed out under CaDiCaL and Kissat, and the fully functional modular-reduction
ablation also timed out under CaDiCaL. The hashed-tensor E2E artifacts are archived by owner decision.
Every empirical statement here is `[pcc:unverified]`.

## Question and implementation

Can a characteristic-zero lift produce independent source relations that recover a target supplied only
as curve coordinates, can constructed prime-field factor bases supply extra low-degree relations, and does
the published hashed-factor-base Boolean tensor algorithm work end to end under exhaustive target custody?
The active practical question is whether a local two-chord bit circuit can solve prime-field relations under
real SAT admission more cheaply than the full-theory closure. The implementation adds:

- `suite/src/cryptanalysis/xedni_solver.rs`: `evaluate_xedni_coordinate_control`, exhaustive finite-target
  custody, scalar-free solver inputs, exact global/source relation processing, independent `[d]G=Q` replay,
  failure retention, and complete-work flags.
- `suite/src/cryptanalysis/prime_relation_hilbert.rs`: actual interval/quadratic/random point bases, all
  four signs per ordered pair, matched random-curve controls, exact prime-field rank, and mandatory
  degree-N membership positive controls.
- `suite/src/cli/tools/icx.rs`: `ca-icx xedni-coordinate-control` and `ca-icx prime-relation-hilbert`.
- `suite/tests/icx.rs`: zero-trial all-target and membership-positive-control CLI fixtures.
- `bindings/rust/hashed-ecdl-tensor/src/coordinate.rs`: exhaustive nonidentity target generation, original
  `reduction::solve` tensor calls, complete certificate/error custody, fresh-meter replay, actual backend
  counters, target limits and complete-work flags.
- `bindings/rust/hashed-ecdl-tensor/src/bin/hashed-ecdl.rs`: `coordinate-control` and separate
  `verify-coordinate` full-report replay, with strict JSON and exclusive evidence creation.
- `crates/prime-field-m3-cdclt/src/bin/m3-cnf-replay.rs`: actual CaDiCaL witness parsing, complete DIMACS
  clause satisfaction, compact selector decoding and independent signed group replay.

The complete path is coordinates -> lift construction -> exact global relation certificate -> source
reduction -> target recovery -> independent scalar multiplication replay. The evaluator gives the solver
only target coordinates; scalar generation remains in evaluator custody. The tensor path independently uses
coordinates -> random hashed factor bases -> Boolean tensor decomposition -> N+1 relation rows and modular
elimination -> algebraic certificate -> separate full-report replay.

## Frozen results

| Experiment | Exact inputs | Result | Cost/scope |
| --- | --- | --- | --- |
| Coordinate E2E | E/F67: y^2=x^3+3x+5, order 53, G=(1,3), all 52 nonzero targets, seed 20261118 | 52/52 verified recoveries, 0 errors, byte-identical repeats | 94 trials/lifts, 55 certified relations, 52 non-collinear; work/rho 795.4537786774625 |
| N=8 rank screen | p=67,127,251; interval/quadratic/random bases; seed 20261220 | 9/9 degree-8 positive controls; 0 below-8 signals; byte-identical repeats | 240 relation and 240 control rows per cell; 165 columns at degree 8 |
| N=12 held-out screen | fresh p=509,1021,4093; same three base laws; seed 20261221 | 9/9 degree-12 positive controls; 0 below-12 signals; byte-identical repeats | 552 relation and 552 control rows per cell; 455 columns at degree 12 |
| Tensor F5 E2E | E/F5: y^2=x^3+2x+1, order 7, all six nonzero targets, seed 1 | 6/6 verified recoveries, 0 errors, byte-identical repeats and separate replay | 78 relations; Functional backend; 0 recursive calls |
| Tensor F67 E2E | E/F67: y^2=x^3+3x+5, order 53, all 52 nonzero targets, seed 20261222 | 52/52 verified recoveries, 0 errors, byte-identical repeats and separate replay | 2,136 relations; Functional backend; 0 recursive calls |

`[pcc:unverified]` The 795.45 work/rho ratio makes the E2E result a correctness control, with no
competitive-performance interpretation. The rank panels test polynomial dependencies in signed tuples
`(x(P_i),x(P_j),x(+/-P_i+/-P_j))`; infinity sums are omitted as frozen. Both panels have one identical
rank profile across all nine cells:

- below degree N, relation-box rank equals matched-control rank at every degree;
- at degree N, the expected factor-base membership relations appear: N=8 has box/control ranks 120/130,
  while N=12 has 276/290. This is the positive control, not a new decomposition mechanism.

The two N=8 raw reports have SHA-256
`c6694c40e6fa4c690e3cbaa73540cb18d2862f97172c876bbb0ccfdc8eaf9cfe`; both N=12 reports have SHA-256
`2b92124eac00d4e9c7f3d71ae9c2b7c3929c4912febff2843aed74dad5768d1f`. The two E2E reports have SHA-256
`00bd50488dbd10df25239cf53e9f8635cb87e148727d108d3e2a1f2462130016`. NAS manifests under `raw/` bind
these bytes, and remote verification passed for all six files.

## Archived hashed-tensor machinery (excluded from practical search)

The owner excluded ePrint 2026/3187 from practical candidate selection on 2026-12-20. This section retains
only the completed E2E implementation and finite evidence; it is not an active algorithm lead.

[Akshima et al., ePrint 2026/3187](https://eprint.iacr.org/2026/3187) claims expected classical time
`2^(O(b/(log b)^(1/4)))` for b-bit prime-field ECDLP, asymptotically below the generic square-root bound
when `log r = Theta(b)`. The mechanism encodes relation finding over randomly hashed factor bases as a
Boolean tensor network, contracts it with the cited OpenAI recursion, recovers N+1 relation rows and uses
modular linear algebra. Group-membership and addition circuits are the curve-specific ingredients. This is
a published algorithm claim and primary lead, not a novelty claim for this branch.

The native backend already contained the compact encodings, exact finite-size fallbacks, recursive kernel,
algebraic certificates and replay. This study adds the exhaustive coordinate-only evaluator and separate
report verifier. The original `reduction::solve` path was used; prepared-pair and optimized collectors were
excluded from the frozen panels.

`[pcc:unverified]` F5 generated six distinct coordinate targets and returned six independently replayed
certificates with 78 relations. Solver/replay/fixture work totals are 872,816/6,437/17. The identical raw
report SHA-256 is `fcae09192ddccdb71851f1d109ebd72532c6d2384ff044f110eeae1fa5f14270`.

`[pcc:unverified]` F67 generated 52 distinct coordinate targets and returned 52 independently replayed
certificates with 2,136 relations. Solver/replay/fixture work totals are 212,169,737/184,214/346;
per-target solver work ranges 3,945,953..8,640,982. Fifty-one rows have 41 relations and one has 45. The
identical raw report SHA-256 is `276f6ceaddc4158b87674e3bc1bc1f55dfbcb7f542e212f74ee9e3bc4713f634`.

Every row in both panels used the Functional finite-size backend. Public contractions, recursive calls and
direct edge assignments are zero. `[pcc:unverified]` In the normal admission code,
`root_u = lambda / (128*1024)` and `u=0` rejects recursion, so reaching `u >= 1` requires
`lambda >= 131,072`; see `bindings/rust/hashed-ecdl-tensor/src/contraction/recursive.rs:59`. Small forced
kernel tests check exact recursion against direct contraction, but the frozen E2E panels do not exercise
the Recursive backend. The source paper itself places its Pollard-rho crossover far beyond deployed curves.

Remaining algorithm obligations are independent general correctness/complexity review, meaningful Recursive
backend admission, and growing-size full-cost comparisons with setup and matched same-target rho. Diagnostic
charged steps are not calibrated against Xedni counters or wall time.

## Obstruction to lifting-based ECDLP

A useful lift needs several compatible, small-height global points and an independent integer relation
whose reduction contains a nonzero invertible target coefficient. Three failures are distinct:

1. **Availability:** arbitrary source points need not have small-height lifts on one low-rank global curve.
   Fitting more points consumes freedom and can increase coefficient height.
2. **Dependence:** exact global relations are scarce when lifted points are independent. Collinear aliases
   and derived Cayley–Bacharach points can certify correct identities while carrying source coefficients
   that already sum to zero.
3. **Target usefulness:** a certified global relation still needs an invertible target coefficient modulo
   the subgroup order. Scalar recovery is followed by `[d]G=Q`; an exact lift relation alone is insufficient.

The new rank nulls rule out extra low-degree polynomial relations only for the frozen bases, curves, and
sizes. They do not prove absence for other factor bases, number-field lifts, or function-field sections.
`[pcc:unverified]` The existing obstruction and its exit conditions are recorded in
`problems/lifts-only-decode-existing-short-relations.md`.

## Lifting lead dispositions and next gate

- Merged cryptanalysis#1846 already implemented Cayley–Bacharach pencil lifting and explicitly filtered
  the forced hyperplane/source tautology. Its 960/960 forced relations and poor scaling mean this route
  was reviewed, not rerun. `[pcc:unverified]`
- Existing CM/Heegner/Hecke and elliptic-unit reviews retain their setup, square-root, or target-descent
  barriers. No new mechanism justified reopening them in this study.
- The registered XEDNI-FF-DEG2 proposal was not run. Its admission rule calls for a derived prescribed-
  fibre exponent below 1/2 before measurement, while its registered prediction is at least 1. That premise
  is still missing; this is not an empirical null.

A successor earns a frozen E2E cost experiment only after it provides:

1. an explicit relation in independently selected source points, certified over Q and not explained by a
   line, known group sum, or forced hyperplane;
2. a nonzero invertible target coefficient and coordinate-only `[d]G=Q` replay on the finite control;
3. a derived full-cost law with amortized decomposition cost o(B), or cold one-target cost o(sqrt(r))
   including setup, followed by matched same-target Pollard rho on fresh sizes.

## Practical static two-chord SAT lead

The existing compact selector and Sinz equivalence were already implemented, so the new lead tested the
unfinished inversion-free two-chord bit circuit against the model-equivalent static full-theory closure.
`COMPACT-CNF-PROTOCOL.md` froze three public s=5 IRs, CaDiCaL 2.1.3 default settings, exact native replay,
DRAT checking and solver-operation accounting. `m3-cnf-replay` and `run_static_two_chord.py` implement the
witness and orchestration machinery without new Python arithmetic.

`[pcc:unverified]` The full-theory planted baseline returned SAT with selector `0x2eddf`; native replay
checked all 4,101 clauses and the exact signed group sum. Blocking all 18 selectors returned UNSAT with
independent DRAT verification, proving the planted projected model unique. Both baseline invocations had
403 decisions, 1,070 conflicts and 781 propagations.

`[pcc:unverified]` The compact planted CNF returned UNKNOWN at 300 seconds in both CaDiCaL invocations.
Run 1/2 recorded 8,215,419/8,160,310 decisions, 2,526,635/2,474,377 conflicts and
1,254,444,688/1,227,726,963 propagations. The outcomes repeat but exact counters do not. Neither invocation
reached the compact null cases, so the primary comparison is unresolved and no practical signal is claimed.
The incomplete DRAT artifacts are compressed and NAS-backed with original SHA-256 values.

`KISSAT-DIAGNOSTIC-PROTOCOL.md` then froze one unchanged-CNF independent-backend diagnostic.
`[pcc:unverified]` Kissat 4.0.3-2 also returned UNKNOWN at 300 seconds, with 5,475,994 decisions,
1,762,310 conflicts and 622,144,702 propagations. This does not prove unsatisfiability or nonexistence;
the planted algebraic witness remains valid.

The suspected implementation bottleneck is the circuit's existential quotient, remainder and carry words.
The next discriminating mechanism was implemented as native `m3-functional-cnf`: only 18 independent
selectors, gate-defined arithmetic, and 41-step MSB modular reduction with no free quotient/remainder words.
All 17 native tests and four existing emitter tests pass; the complete planted witness replays through
358,310 clauses and exact group addition. `[pcc:unverified]`

`[pcc:unverified]` Functional planted SAT nevertheless returned UNKNOWN at 300 seconds, with 5,145,163
decisions, 1,771,407 conflicts and 1,909,254,003 propagations. Relative to existential CaDiCaL run 1, this
reduces decisions and conflicts but increases propagations and does not establish solver admission. Per the
frozen protocol, uniqueness and null-case solves were not run. The incomplete DRAT is compressed and archived.
Functional arithmetic correctness is therefore established independently of the unresolved solver outcome.

The next implementation gap was exploiting functional structure during search through
selector-prioritized native propagation, rather than further quotient-word changes.
`SELECTOR-PROPAGATION-PROTOCOL.md` froze that successor before implementation.
`[pcc:unverified]` Native `m3-two-chord-prop` searches only the 18 selector variables
with a chord-coefficient `F_p` theory propagator that, once one chord is determined,
exhausts completions of the other chord. Pre-solver controls pass: exhaustive
`2^18` chord-vs-group-law agreement on the planted IR (unique model `0x2eddf`),
planted/mutated selector rejection, and independent exhaustive model counts
1/0/0 matching `expected_models`. All eight frozen solves (planted, blocked-planted,
natural, exact-UNSAT, in two invocations) decide well inside the 120-second cap and
are byte-identical across invocations: planted SAT with selector `0x2eddf`
(2,728 decisions, 2,716 conflicts), blocked-planted UNSAT (4,107 decisions),
natural and exact-UNSAT UNSAT (4,102 decisions each). Theory propagation is
conflict-only in these runs (`theory_propagations=0`); the pruning is the
chord-completion exhaustion at conflict time, not unit propagation. This
establishes native solver admission for the s=5 two-chord encoding only; it
is not a speed comparison with CaDiCaL/Kissat, whose counters measure a
101,381-variable circuit, and it makes no exponent or end-to-end claim.
Evidence and the existing obstruction are updated in
`crates/prime-field-m3-cdclt/COMPACT_CNF.md` and
`problems/prime-field-m3-cdclt-implementation.md`.

## Coleman–Lie elliptic-net gauge result

The composite Lie-group track combined formal saturation, single and iterated Coleman integrals, and the
elliptic-net zero-lattice slope. Existing complex elliptic-log and linear non-anomalous screens were reviewed;
the new test adds iterated data and explicit wrong-candidate gauge fitting. `suite/src/cryptanalysis/
lie_coleman_gauge.rs` and `ca-icx lie-coleman-gauge` retain every coordinate target and exact replay.

`[pcc:unverified]` Development on the separate order-13 F7 curve passed its library and CLI controls. Frozen
F67 reports are byte-identical with SHA-256
`7b09cf704a9c05d20e260d23c36e63e805d6423595ba02255c71c9d9d0b4646e`. All 52 targets were evaluated with
zero errors; formal d=5 controls returned 5 and 25 as required.

`[pcc:unverified]` Only 4/52 linear candidates replayed (three nontrivial), and 6/52 quadratic cases had a
replaying root (five nontrivial). These isolated hits do not recover the panel. Every one of the 2,652 wrong
candidate/target pairs admitted an exact free formal correction, and all 52 gauge rows completed. Thus the
local single and iterated functionals did not identify the scalar.

The gauge equation is `u_Q = e u_G + N s_e`; unconstrained `s_e` is computable for every e. Length-two
Coleman data on the same one-dimensional formal coordinate does not remove this freedom. A canonical curve
lift alone is insufficient: compatible torsion points, a global dependent lift, or another explicit geometric
relation must constrain `s_e`. Constructing that relation in charged sub-rho cost remains the only admitted
continuation of this track. No such construction or sub-rho algorithm was found here.

## Compatible torsion / p-adic Miller gauge

The successor's prior-art audit materially narrowed the new work. The atlas already records both CRT and
Newton constructions of the unique prime-to-`p` torsion section, zero additive formal logarithms on that
section, and the MOV/second-torsion-direction obstruction. The untested gap was the real Miller-cocycle
primitive K1/K2 from `IDEA-20261017-e3a6f1`, especially its behavior on higher `p`-adic digits. Sources and
the no-randomness design are frozen in `TORSION-MILLER-PROTOCOL.md` and `TORSION-MILLER-SEEDS.json`.
Amendment 01 replaces an invalid order-7 negative-control point before the frozen panel.

`suite/src/cryptanalysis/torsion_miller_gauge.rs` implements complete-projective CRT torsion sections,
reduction/on-curve/order/alternative-lift certificates, an exactly cancelled symbolic Miller function, unique
`r`-th roots in `(Z/p^nZ)^*`, K1 line-cocycle checks, and the K2 EDS-ratio identity. The symbolic evaluator
avoids removable binary-Miller support poles at intermediate subgroup multiples. Its polynomial-in-`r`
construction is charged and is not a sub-rho implementation.

`[pcc:unverified]` The separate F7 development panel passed all 24 section certificates across precisions
1 and 4, rejected malformed and non-torsion controls, passed K1, and validated every one of the 11 K2 rows at
both precisions. Its 220 wrong-candidate free-EDS gauge fits show where an unconstrained candidate can still
hide the scalar.

For `Q=[d]P`, K2 rearranges to `D^d = U(Q)/(c*rho_d)`. The constants `c,D` come from the public indices 2
and 3. A coordinate-only `rho_d` evaluator would therefore reduce ECDLP to a bounded multiplicative-group
DLP. Supplying `rho_d` from the unknown index is an oracle; fast elliptic-net evaluation given `d` does not
remove that input. Allowing it to vary freely makes every wrong candidate fit. The natural meet-in-the-middle
step is also coupled: K1 gives `U(R+S)=U(R)U(S)/g_{R,S}(P)`, and the line factor depends on both points, so
the second coordinates do not form an independently hashable homomorphism.

The primary literature makes this boundary more precise. [Lauter–Stange, arXiv:0803.0728, Theorems 6–8]
(https://arxiv.org/abs/0803.0728) construct a perfectly periodic EDS `phi` for which `phi([d]P)` is computable
from the point without `d`, and `phi([d]P)=phi(P)^(d^2-1)W_d`. Consequently
`phi(Q-P)/phi(Q)=phi(P)*rho_d*(phi(P)^(-2))^d`, which is the K2 shape directly. Their Problem 2 (EDS
Association) asks for the unscaled `W_d` from `(P,Q)`; their Theorem 1 places non-perfectly periodic EDS
Association in the subexponential equivalence with ECDLP. Thus the missing selector is a named hardness boundary, and a cheap K2 value alone
does not cross it. A successor can nevertheless use Shipsey's logarithmic-index block recurrence to replace
the symbolic Miller constructor and independently test the identity, including at higher `p`-adic precision.

`[pcc:unverified]` All four frozen F67 processes completed in parallel with empty stderr and byte-identical
report pairs. The Miller raw SHA-256 is
`84026bb4e307ca5cba0831a016aa7007c33f48b2cdf651d389fcfe9a9e2ad6e8`; the periodic raw SHA-256 is
`36e40848c00d0bd358b0450fbce1709c0be397541f43d68a3dfc264d04861b06`.

`[pcc:unverified]` Miller certified all 104 target/precision section rows. K1 passed 2,352 valid ordered
pairs at each precision with 148 frozen support exclusions and global sign `-1`; K2 passed all 51 rows at
each precision with zero mismatches. Higher-precision reduction passed, and all 5,100 wrong free-EDS gauge
candidates fit. Aggregate Miller work was 446,965 ring operations.

`[pcc:unverified]` The logarithmic-index periodic evaluator also passed every finite and higher-precision
identity, reduction, and its cold coordinate control. The direct Miller normalization control failed on all
51 rows per precision, but the raw constants explain the mismatch: Miller's constant is `-1` at both
precisions, periodic `Phi(P)` is 49 at precision 1 and 22,348,512,880 at precision 6, and the drifts are
identical. Since both K2 identities are exact, the values differ by the corresponding fixed normalization
factor rather than a row-dependent signal.

`[pcc:unverified]` The predicted panel stage improvement did not occur. Periodic/Miller work was
39,989/33,306 ring operations at precision 1 and 217,621/35,652 at precision 6. The periodic cold three-Phi
control used 2,301 operations, but the frozen baseline does not separate a comparable one-target symbolic
Miller setup-plus-evaluation row, so no cold speed ratio is claimed. The periodic replacement flag is false.
The exact higher-precision normalization is useful machinery evidence; the EDS Association selector and the
full `o(sqrt(r))` requirement remain unresolved.

Proof/formalization status: the finite-field periodic identity is cited to Lauter–Stange rather than claimed
as a new theorem. A faithful Lean theorem for the higher-precision unit-exponent identity still needs general
Weierstrass EDS evaluation and compatible torsion-section definitions over `ZMod(p^n)`, plus the Shipsey
block equivalence; those bridges are not present in this branch. The higher-precision statement therefore
remains a finite computational certificate on the frozen curves, with no general Lean theorem claimed.

## Lie-group global transport and deformation decision

A further composite combines local Lie torsion lifts, curve deformation, global algebraic torsion and complex
elliptic logarithms. Suppose `P~,Q~` are global `r`-torsion points on one global curve lift, with compatible
reductions to `P,Q=[d]P`. Reduction injectivity gives `Q~=[d]P~`. Embed their common field into `C`, write
`E(C)=C/Lambda`, and choose elliptic logarithms `u,v` of `P~,Q~`. Then `v=d*u mod Lambda`. Since
`r*u in Lambda`, writing `u=(a*omega_1+b*omega_2)/r` and `v=(c*omega_1+e*omega_2)/r` modulo the period
lattice gives `c=d*a` and `e=d*b mod r`. One of `a,b` is invertible for prime `r`, so complex periods/logs
and `[d]P=Q` replay recover the scalar. This conditional extraction is Silverman's global-torsion lifting
scenario; the common global representation is the hard step.

The explicit representation fails the sub-rho gate before implementation. Merel–Osterlé's prime-torsion
bound for an elliptic curve over a degree-`d` number field is `r <= (3d/2+1)^2`. A common field `K` containing
the lifted curve and `P~` therefore has `[K:Q] >= (2/3)(sqrt(r)-1)`, including the case where the curve was
first defined over a smaller field. A dense basis or coefficient-vector representation has `Omega(sqrt(r))`
storage. For integer lifts `E/Q`, [Lozano–Robledo, Theorem 2.1]
(https://alozano.clas.uconn.edu/wp-content/uploads/sites/490/2014/01/lozano-robledo_torsion_bounds_v11.pdf)
gives the stronger point-field bound `[Q(R):Q] >= (r-1)/2` for prime `r >= 11`, `r != 13`, apart from its
explicit `r=37` exception. Thus coefficient deformation of an integer lift does not produce a sub-rho
explicit global torsion field in the theorem's scope.

Local coefficient deformation also leaves the periodic-EDS budget intact. For each deformation `lambda`,
`A_lambda=c_lambda*rho_d(lambda)*D_lambda^d`; `L` deformations add both `L` equations and `L` new EDS values.
First-order digits are linear in a scalar deformation parameter, so scalar multiples of the same deformation
are redundant. A bounded-degree relation linking different deformation directions would be a new mechanism;
none has been derived. Running more local identities without it would repeat the free-gauge experiment.

Sources checked include [Silverman, *Four Faces of Lifting*]
(https://www.math.brown.edu/~jhs/Presentations/ECC4FacesOfLifts.pdf), his
[*Lifting and Elliptic Curve Discrete Logarithms*](https://doi.org/10.1007/978-3-642-04159-4_6), the
Merel–Osterlé bound as summarized by Lozano–Robledo, and the lab's CT124/common-field records. The decision
is `[pcc:unverified]` lab research interpretation of those cited theorems: dense explicit global transport
and the proposed local deformation sieve do not meet `o(sqrt(r))`. Sparse, implicit or analytic common-field
transport remains open. `problems/compressed-global-torsion-lie-transport.md` records the exact evaluator,
CT124 chimera controls and cost needed to reopen it. No new general theorem is asserted here.

## Cross-deformation EDS and sparse-field follow-up

`DEFORMATION-EDS-PROTOCOL.md` froze the first concrete cross-deformation test. For every nondegenerate target,
public features `(x(Q),y(Q),Phi(Q),Phi(Q-P))` are combined with auditor `rho_d` or its first coefficient-
deformation derivative. The screen measures six target monomials modulo the public quadratic span. Amendment
01 corrects only the relation-count wording: zero means full target independence.

`[pcc:unverified]` Both frozen F67 reports completed with empty stderr and byte-identical SHA-256
`c4d56859aab4b59ac3298b9fdd5df45fcaa87b999bf8d74000eab1878c194213`. All 51 lambda-2 first-order
deformation identities passed. Actual `rho` and derivative arms each had public rank 15, full rank 21 and zero
target relations. The random control also had zero; the planted quadratic had full rank 20, one target relation
and a replayed certificate. Work was 46,601 ring, 147,033 matrix/rank and 969 feature operations. Thus no
quadratic diagonal relation was found on this panel, and no coordinate-only EDS selector resulted. This is a
bounded quadratic null, not evidence against higher-degree or higher-jet relations.

The sparse common-field track remains a construction gap rather than an experimental null. Modular-curve
low-degree point results parameterize the same global torsion fields; they do not remove the Merel–Osterlé
`Omega(sqrt(r))` degree barrier. The reviewed gonality/low-degree-place literature, including
[Derickx–van Hoeij](https://arxiv.org/abs/1307.5719), supplies no general coordinate-only sparse evaluator
with sub-rho arithmetic. A sparse polynomial or tower may reduce storage within a field whose degree remains
large, but its oriented branch selection and arithmetic still need an explicit cost. No qualifying compressed
construction was identified.

The next EDS discriminator is a pooled fresh-curve cubic screen with enough rows to avoid trivial nullspaces,
or an explicit higher-jet relation. The next global discriminator is a compressed oriented common-field
construction with CT124 rejection and arithmetic `o(sqrt(r))`. Neither obligation is met here.

## Final qualification

The combined torsion/Miller and periodic-EDS source is commit `0411fe3dcbed613c96441c3bf92e6553d7cfb489`;
the pre-run instruments are committed separately. Its ca-icx SHA-256 is
`a9889dcfc0d1751dadef892309c9593291e8a82ae607a12354e20591a0dc7a72`. Six focused library controls and
three gauge CLI controls pass. Strict Clippy retains 41 findings in unrelated modules and none in the new
modules. Four frozen reports and nine qualification/failed-build logs are NAS-verified; the regenerated PDF
and PNG are also NAS-backed and the cost chart was visually inspected. `[pcc:unverified]`

The final semantics-preserving Clippy cleanup changed `a % p == 0` to `a.is_multiple_of(p)` in the new
rank module. The rebuilt ca-icx SHA-256 is
`34dfbf021d49655414b82ae1063eed59f07e07923065a0646179f080c64eb680`; frozen raw runs retain their
original source/binary bindings above. After the rebuild, Xedni library tests passed 13/13, rank library
tests 2/2, Xedni CLI tests 9/9, and the rank CLI positive control 1/1. `[pcc:unverified]`

The documented full Clippy command remains red with 41 findings in other, pre-existing modules; the new
rank module has no remaining diagnostic. The exact output is NAS-backed at `raw/qualification/clippy.log`,
with the passing build/test transcript at `raw/qualification/tests.log`. These unrelated lint findings are
reported rather than changed in this research branch. `[pcc:unverified]`

The complete hashed-tensor package passes 194/194 tests, including two new library controls and the file
CLI/tamper-rejection control. Strict all-target Clippy, format and the declared Rust 1.85 build pass. Its
SHA-256 is `cfab2b173a2f338ce3cdae26f70ea6b1012b4e2db78c38959c2369e62c985de2`. Strict Rustdoc retains
four pre-existing broken links in `binary.rs`, `reduction.rs` and `structured.rs`, with no error in the new
coordinate module. Logs are NAS-backed under `raw/tensor-qualification/`. `[pcc:unverified]`

The static CNF crate passes 14/14 native tests and the existing emitter passes 4/4 Python tests. The full
planted two-chord witness passes native replay and a corrupted auxiliary assignment is rejected. Rust 1.78
all-target compilation passes; strict Clippy retains five pre-existing library findings and none in the new
replay utility. `[pcc:unverified]`

Prose lint reports zero findings. All eight Xedni raw report/log objects and the rendered PDF/PNG have
verified NAS objects. Tensor qualification, F5 and F67 evidence has separate verified NAS manifests. The
PDF is one page and was visually inspected through its rendered PNG. `[pcc:unverified]`

The benchmark-record gate is blocked by the integrity exclusion on
`benchmarks/records/20261104T0352Z-descent-walks-k0n53.json`. Its blob is identical at HEAD and
`origin/main`, and this branch changes no benchmark files. That pre-existing record is retained unchanged.
`[pcc:unverified]`

## Evidence and reproduction

Frozen protocols and inputs: `E2E-PROTOCOL.md`, `e2e_p67.json`, `SEEDS.json`,
`NON-GENERIC-PROTOCOL.md`, `hilbert.json`, `SCALING-PROTOCOL.md`, `hilbert-n12.json`,
`TENSOR-E2E-PROTOCOL.md`, `tensor_e2e_p5.json`, `TENSOR-SCALING-PROTOCOL.md`, `tensor_e2e_p67.json`,
`COMPACT-CNF-PROTOCOL.md`, `static_two_chord_s5.json`, `KISSAT-DIAGNOSTIC-PROTOCOL.md`,
`FUNCTIONAL-CNF-PROTOCOL.md`, `functional_cnf_s5.json`, `LIE-COLEMAN-PROTOCOL.md` and
`lie_coleman_p67.json` cover the practical CNF, functional-reduction and Coleman–Lie screens;
`SELECTOR-PROPAGATION-PROTOCOL.md` with `SELECTOR-PROPAGATION-INSTRUMENT.json` covers the
selector-prioritized native
propagation successor. Raw selector-propagation evidence is under
`raw/selector-propagation-s5/` and `raw/selector-propagation-qualification/`;
the `m3-two-chord-prop` binary SHA-256 is
`8812aaf49e9a2259684d0d9a11f3af0dfafaff15729f84b04f4d8a536cb8c094`.
The torsion/Miller panel is bound by `TORSION-MILLER-PROTOCOL.md`, Amendment 01,
`TORSION-MILLER-SEEDS.json`, `torsion_miller_p67.json` and `TORSION-MILLER-INSTRUMENT.json`; the periodic
successor uses `PERIODIC-EDS-PROTOCOL.md` and `PERIODIC-EDS-INSTRUMENT.json`. Their raw pairs are under
`raw/torsion-miller-p67/` and `raw/periodic-eds-p67/`, with logs in `raw/torsion-miller-qualification/`.
Source and binary bindings: `INSTRUMENT.json`, `HILBERT-INSTRUMENT.json`, `SCALING-INSTRUMENT.json`,
`TENSOR-E2E-INSTRUMENT.json` and `TENSOR-SCALING-INSTRUMENT.json`. The rank-screen binary SHA-256 is
`958012a6c85bf9ce752cfe7e2167097d380e56454a6019e00b289670056e59e6`; tensor bindings use source
`dbd2758439140232403ea1c4568c4fdbf13000d7`.

```sh
suite/target/release/ca-icx xedni-coordinate-control \
  --input research/prime_lifting_e2e_20261220/e2e_p67.json --json
suite/target/release/ca-icx prime-relation-hilbert \
  --input research/prime_lifting_e2e_20261220/hilbert-n12.json --json
bindings/rust/target/release/hashed-ecdl coordinate-control \
  research/prime_lifting_e2e_20261220/tensor_e2e_p67.json NEW_REPORT.json
bindings/rust/target/release/hashed-ecdl verify-coordinate NEW_REPORT.json
suite/target/release/ca-icx torsion-miller-gauge \
  --input research/prime_lifting_e2e_20261220/torsion_miller_p67.json --json
suite/target/release/ca-icx periodic-eds-gauge \
  --input research/prime_lifting_e2e_20261220/torsion_miller_p67.json --json
ARTIFACTS_REMOTE=file:///mnt/nas-data/artifacts/store \
  python3 tools/artifacts/artifacts.py verify research/prime_lifting_e2e_20261220/raw --remote
```

Generate the visual report with `python3 research/prime_lifting_e2e_20261220/render_report.py`; it uses
only Python's standard library and `rsvg-convert` 2.61.3. The renderer checks both byte-identical pairs
and their expected hashes before emitting `REPORT.svg`, `REPORT.png`, and `REPORT.pdf`.

Sources checked include [ePrint 2026/3187](https://eprint.iacr.org/2026/3187), the native tensor backend
and its pinned Bochum/OpenAI sources, the native Xedni code, `research/xedni_scaling_20261118/README.md`,
merged PR #1846, `research/prime_field_ic_workstream_synthesis_20261215/REPORT.md`, and the registered
XEDNI-FF-DEG2 proposal. The KB CLI is unavailable and remote atlas YAML/coverage is VLT1-encoded; these
access gaps are not used as novelty evidence. The existing Xedni pipeline and prime-field lead-map figures
were checked; no new curve, isogeny, or transport map was produced, so those canonical graphs stay current.
This study's evidence diagram is [REPORT.svg](REPORT.svg).

![E2E pipeline and exact relation-rank evidence](REPORT.svg)
