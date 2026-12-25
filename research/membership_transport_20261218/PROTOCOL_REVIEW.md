# Membership & Transport Panel v1 — protocol review

## Verdict

**DO NOT FREEZE OR RUN THIS PANEL.** The current draft does not yet define a valid instrument for exponent claims, and the Rust module is a collection of small primitives rather than an implementation of the panel. The principal blockers are:

1. the A2/A3 filters are trivial on the registered prime-order probe subgroup;
2. the equal-`κ_eff` Riemann–Roch arms have only one projective function and cannot generate a relation stream;
3. the A1 theory contrast mixes differently optimized base widths, while the registered arm and Rust code implement different matching algorithms;
4. T1 target logarithms are publicly derivable from the frozen seed schedule;
5. several G0/G1/G4 tests are undefined, statistically unidentified, or impossible on the registered ladders;
6. native cost-distinct isogeny destinations are not defined for F4 and cannot obtain a different standard Semaev null merely by a rational isogeny on F3;
7. essential relation collection, LA/descent, RR, orbit, extension-field, seed, statistics, and harness components are absent.

This is a static mathematical/code review only. No benchmarks, experiments, tests, commits, or file changes outside this review were made.

## Blocking corrections

### B1. Separate polynomial-regime slopes from prime-field L-constants

**Locations:** draft §1, especially lines 13–29 and 101; F4/G0(c); B2/B3 comparisons.

The same symbol `e` is used for two incompatible quantities. In the polynomial regime `s = ln N`, `e` is a finite effective slope. In the prime-field coordinate

`s = sqrt(ln N * ln ln N)`,

the fitted coefficient is an **L[1/2] constant**, not the same exponent. In particular, rho has cost `exp((1/2) ln N + O(1))`, so `ln C_rho / s` grows like `sqrt(ln N / ln ln N)`. There is no finite `e_rho = 1/2` in the prime-field coordinate. G0(c) is therefore undefined for F4 if it applies the line-25 rho null.

**Exact correction:**

- Use `e` only for `ln C = e ln N + c` in F2/F3/F5.
- Use a distinct symbol such as `A` for `ln C = A sqrt(ln N * ln ln N) + c` in F1/F1T, and call it a finite-window L-constant estimate.
- State `e_rho = 1/2` only in the polynomial `s = ln N` model. Exclude rho/F4 from any prime-field theory-null slope check; retain G5 as a per-size operation-count sanity check instead.
- Rename all reported quantities “effective slope/constant over the registered finite window.” A four- or five-point toy ladder does not establish an asymptotic exponent change.
- Remove the global “ladders spanning ≥ 11 nats” assertion or register it per family. It is false for F3 `n=5`, F5, and the prime-field ladders as currently listed.

### B2. Register the base-width optimization and repair the A1 null

**Locations:** draft lines 19–27, 36, 46, 91, 108–110.

For `|U| = N^(1/γ)`, `|B| = |U|^β`, and the heuristic acceptance probability `( |B|/|U| )^κ`, the no-LP exponents before optimization are

- relation collection: `(β + κ(1-β))/γ`;
- quadratic LA: `2β/γ`.

Balancing them gives `β0 = κ/(κ+1)` and the stated

`e0 = 2κ / ((κ+1)γ)`.

The stated ideal two-LP null corresponds instead to `β2 = (κ-1)/κ` and

`e2 = 2(κ-1)/(κγ)`.

Thus the prediction `Δe = -1/6` for `κ=γ=2` compares **separately optimized, different base laws**. “A1 versus the same arm with LP off” at one common `B` does not identify that contrast. Nor does the draft derive the two-LP null under its fixed `λ ∈ {4,8}` restriction and actual matching/fill-in process.

There is also a set-definition error: `|U\B|` is fixed by `U` and `B`; it cannot independently be assigned `|B| 2^λ`.

**Exact correction:**

- Register `β0(k)` for LP-off and `β2(k,λ)` for 2LP, or replace the prediction with a fixed-common-`B` null derived from the actual cost equations. Do not compare an optimized 2LP arm to an unoptimized LP-off arm and call the result a mechanism effect.
- Define a separate large-prime pool `L ⊆ U\B` with `|L| = |B|2^λ`; do not redefine `U\B`.
- Register relation yield, cycle yield, density/fill-in, and LA assumptions needed for `e2`. Until those are satisfied, label `-1/6` a heuristic diagnostic, not an instrument-validity requirement.
- If G0(a) remains a theory-containment test, write unambiguously `CI(Δe) ⊆ [-1/6-0.05, -1/6+0.05]`. “CI ... containing −1/6 ± 0.05” has no defined statistical meaning.
- The December 14 negative rank-per-operation result is not by itself evidence that a newly fitted prime-field L-constant difference is zero. Pin the exact C0 source revision, configuration, comparator, and contrast.

### B3. A2/A3 cannot filter nonidentity probes in the hard subgroup

**Locations:** draft lines 37–38, 48, 111; Rust lines 673–908.

Let `z ∈ <g>` with `|<g>| = ℓ` prime. For each small F1T level `m ∈ {2,3,5,7,11}`, `gcd(m,ℓ)=1`. Every `z` is then an `m`th power: with `t = m^-1 mod ℓ`, `z = (z^t)^m`. Consequently the power-residue test accepts **every** hard-subgroup probe. It rejects none.

The trace filter has the same problem. Since `h=[x]g`, every probe is `z=[a+bx]g`. If `Tr(g)=O`, every probe is trace-zero. If `Tr(g)≠O`, trace-zero implies `[a+bx]Tr(g)=O`, hence `a+bx=0 mod ℓ` and `z=O`; no nonidentity probe passes. More generally, a proper-subgroup predicate on a prime-order cyclic group is either trivial or rejects every nonidentity element. A degree-2/3 isogeny with degree prime to `ℓ` does not change this conclusion.

The claimed “constant factor ≤ S” is not a consequence of the tower argument and should be removed. Restricting full-group power residues does not create selectivity inside the Pohlig–Hellman hard subgroup.

**Exact correction:**

- Remove A2/A3 as candidate filtering/exponent arms. They may remain as analytic negative controls with the registered expectation `accept_all` (or `identity_only` for a nontrivial trace map), zero useful filtering, and strictly added cost.
- If an A2 run is retained for conformance, assert the above triviality explicitly and require `probe.rejected = 0` for nonidentity prime-subgroup probes under the power-residue levels.
- Do not use the word “Kummer” interchangeably for the two Rust cosets. `RootsOfUnity` is `scale*μ_d`, tested by `z^d=1`; `PowerResidues` is `scale*(F_p^*)^d`, tested by `z^((p-1)/d)=1`. The draft’s F1T statement concerns the latter, while `SmallPkmTower` enumerates the former.
- Rename `KummerMembership::kappa` to `character_exponent`. It is not the draft’s algebraic membership exponent `κ` and must never enter `κ̂`, G0(d), or an exponent null.

### B4. The equal-κ Riemann–Roch arms collapse

**Locations:** draft lines 39, 50, 99, 112–113; L5/L6.

The displayed bases give dimensions `l(5P∞)=4` on F2, `l(7P∞)=5` and `l(8P∞)=6` on F5. After `r` independent prescribed zero conditions, the affine dimension is `l-r`, and nonzero functions modulo scalars give at most

`(q^(l-r) - 1)/(q-1)`

projective functions (fewer after excluding lower pole order and other exceptional cases).

At `r=d-g`, `l=d-g+1`, so `l-r=1`. Therefore:

- F2 `(d,r)=(5,3)` has only one projective function;
- F5 `(7,4)` and `(8,5)` each have only one projective function.

Scalar multiples do not produce new divisors or relations. These arms cannot be compared to a Mumford relation stream, regardless of whether `d-r=g` gives a nominal `κ_eff`.

**Exact correction:**

- Delete the three equal-`κ_eff` equivalence classes and their G4/G2 predictions.
- Require `l(d)-r ≥ 2` for any nontrivial projective relation family; under the present construction this implies `κ_eff=d-r ≥ g+1`, not `g`.
- Register the exact number of distinct projective probes, exceptional functions, duplicate divisors, and the probability of the remaining `d-r` zeros lying in the base. `κ_eff=d-r` alone does not specify relation yield or total probe cost.
- The degraded F5 `(7,3)` and `(7,2)` arms at least have dimensions 2 and 3; their `+1/30` and `+1/18` heuristic slope differences may be retained only after this sampling/yield model is registered.
- Keep Cantor verification as a soundness check, but do not treat it as evidence of probe yield or exponent equivalence.

### B5. G0/G1/G4 are not currently valid or feasible

**Locations:** draft lines 58–60, 73–75, 81–101.

Specific defects:

1. `κ̂` needs multiple `|B|/|U|` values on fixed instances. One base law per ladder size confounds `κ` with field size, and no such β-grid is registered.
2. G0(d) says “every native base,” but F1 has no numeric constant `κ` and F4 is registered only as a rho family.
3. Three holdout seeds do not become a reliable ladder-slope bootstrap by taking 2000 resamples. Resampling must be paired and must resample the whole seed-level ladder, not individual sizes or targets sharing precomputation.
4. F3 `n=4` has three sizes and `n=5` has two, so those families can never satisfy G1’s `n ≥ 4`. F1T has four and admits no censoring if it is to satisfy that rule.
5. G4’s intercept test at `s=0` is an extrapolation far outside every ladder and is highly collinear with the fitted slope. It is not a cost-equivalence test. Same-labelled transport also predicts an added map cost, which conflicts with a mandatory ±25% total-cost intercept band.
6. G3’s ratio to B2 is undefined for F4, where B2 is “none.”
7. Multiple arm/family tests have no registered family-wise error policy.

**Exact correction:**

- Add a fixed-instance β-grid with at least four base sizes, a fixed probe stream, and binomial acceptance intervals for native `κ` estimation. Restrict G0(d) to F2/F3/F5.
- Replace independent per-size bootstraps with a paired seed-cluster bootstrap preserving all sizes and targets for a seed. Increase and justify the seed count using tuning-only power/precision analysis; do not claim 95% slope/TOST validity from `j=0..2` alone.
- Either add enough pre-registered sizes to F3 `n=4/n=5`, or mark those families report-only and exempt them explicitly from G1. Apply the same feasibility audit to every family before freeze.
- Define TOST by its confidence interval and α. For a conventional two-sided α=0.05 TOST, use the corresponding 90% CI, or state a different α if retaining 95%.
- Replace G4’s remote-intercept criterion with (a) exact mathematical transport equivalence and (b) a paired cost-ratio equivalence test at pre-registered sizes, with the isogeny-map cost reported separately and included in total cost.
- Register a valid per-family comparator for every gate; use source-native or B3 where B2 does not exist.
- Pre-register one primary contrast or a Holm-style multiplicity rule; label all other gate results exploratory.

### B6. The target schedule is not secret, and the cold/warm workload is ambiguous

**Locations:** draft lines 58–60, 71–75, 85.

`MASTER` is a public constant, all labels are public, and the holdout salt is the public config-freeze hash. Immediately after freeze, anyone—including solver code—can recompute every T1 seed, rejection sample `x`, and hence every logarithm before the run. Putting seeds in the run manifest makes this explicit. A hash commitment to `x` does not repair a publicly derivable `x`.

The six targets per holdout seed also lack cost semantics. Reusing relation collection/LA across six targets is a different workload from six cold single-target runs. B1/B3 per-target success and an IC pipeline with shared precomputation are not comparable until this is fixed.

**Exact correction:**

- Generate holdout instance/target selections and T1 scalars from a 256-bit evaluator-only secret created after config freeze. Commit to the secret schedule before evaluation, keep it and all `x` values outside solver inputs and solver-readable manifests, and reveal it only after every arm has completed.
- Keep public deterministic seeds for tuning and arithmetic conformance only. Public config-hash derivation is freshness against pre-freeze tuning, not secrecy after freeze.
- Define exact encodings, ChaCha20 nonce/counter use, rejection sampling, domain separation, and separate streams for instances, targets, probes, walks, LA, and bootstrap. Pair public A/B inputs by materialized hashes, not merely equal numeric seeds.
- Make the primary workload one cold target per run, including setup, relation collection, LA, and descent. If six-target amortization is desired, register it as a separate workload with one setup and six descents, and give every baseline the same total six-target budget and success requirement.
- Reject an identity T2 output and resample; otherwise its logarithm is known. Specify HashToGroup, cofactor clearing, and proof that `h ∈ <g>`.
- Version and report every post-holdout bug/config change with a fresh evaluator salt; do not select among repeated holdouts.

### B7. Verified logs are needed, but they are not a rank certificate

**Locations:** draft lines 46, 79–85; Rust lines 365–671.

Verifying every recovered base logarithm certifies the answer set, not the rank of the relation matrix. The draft conflates these under “rank certificate.” Conversely, `RelationRank` only computes row rank of supplied rows; it has no declared column universe, no matrix solution, and no logarithms.

The registered A1 algorithm and code also differ materially:

- draft: 1LP/2LP union-find cycles and 24-byte records;
- Rust: online Gaussian elimination over `F_ℓ`, normalized pivot rows, fill-in, and arbitrarily many large-prime labels.

The Rust matcher is an algebraic primitive, not the registered union-find instrument. It also performs no group-equation verification before emitting a row. Record IDs, coefficients/orientations, and the underlying relation store must all be included in memory accounting; three `u64` values alone cannot reconstruct a composed relation.

**Exact correction:**

- Define `B_eff`, the original independent matrix columns after any quotient. Require `rank(M)=|B_eff|` before target descent, and separately require a recovered `x_b` with `[x_b]g=b` for every original base element `b`.
- Verify every composed relation in `G` before rank/LA, including coefficient orientation, and charge that verification.
- Choose one algorithm before freeze. Either implement and analyze union-find 1LP/2LP cycles, or revise the protocol and null model for online Gaussian matching with measured fill-in. Do not use the Rust matcher to validate the union-find G0 prediction.
- Enforce the selected LP limit and `L ⊆ U\B`; arbitrary nonzero labels are acceptable only after a registered collision-free mapping to actual pool elements.
- Do not substitute `RelationRank::rank()` or dense elimination for block Wiedemann and verified logarithm recovery.

### B8. A5 needs exact-order scalar actions and valid families

**Locations:** draft lines 40, 52, 68, 114; Rust lines 1293–1356.

`λ^m=1` and `λ≠1` do not prove order `m`. For example, `λ=-1` passes the stated G4 check while having order 2, invalidating a claimed fourfold orbit gain. The compatibility check must prove exact order and the action on every base/relation column.

For elliptic `j=0` and `j=1728` over `F_p`, rational automorphisms additionally require the appropriate field conditions (`p=1 mod 3` and `p=1 mod 4`, respectively); the draft registers only congruences on `ℓ`. Seeded genus-2/3 Jacobians do not acquire elliptic `j=0/1728` automorphisms. `OrbitClosure` is only an abscissa closure under rational 2-torsion Möbius involutions, not a G2/G4/G6/Frobenius group action. Skipping poles also does not establish closure of a factor base containing such an orbit.

**Exact correction:**

- Check `λ^(m/d) ≠ 1` for every prime divisor `d` of `m` (equivalently every proper maximal divisor exponent), in addition to `λ^m=1`.
- Register and certify the action on `g`, every base element, relation coefficients, and the quotient lifting map. Verified logs must cover all original columns, not only orbit representatives.
- Add the necessary `p` congruences for rational elliptic automorphisms and restrict G4/G6 to curves on which those actions actually exist. Remove their blanket application to F2/F5.
- Include infinity/poles in the closed base model or reject any base whose orbit reaches one; silently skipping the edge is not orbit closure.
- Treat `√m` rho gains and the stated probe/LA constants as ideals to be tested, not consequences of compatibility alone.

### B9. A6 certificates and destination claims need narrowing

**Locations:** draft lines 41, 54, 93, 99, 115–117, 130; Rust lines 1053–1207 and 1358–1464.

Sixty-four homomorphism spot-checks are not a homomorphism certificate for a general chain. The Rust code supports only one explicit rational 2-isogeny formula over a prime field; it has no degree-3 maps, extension-field chains, walks, pairings, or subgroup-filter implementation.

The destination logic is also flawed:

- F4 has no registered native IC `(κ′,γ′)` or B2 exponent reference, so “cost-distinct destination” is undefined.
- A rational isogeny between curves over the same `F_{q^n}` preserves the standard field-extension codimension `γ=n`; without a new cover/decomposition law it does not create a different Semaev theory-null.
- “Generic `j` reaches no CM destination” is not a valid finite-graph theorem. Generic finite-field curves already have an endomorphism-algebra description, and `j=0/1728` reachability cannot be ruled out by the word “generic.” A 64-step failure proves only no accepted destination within that budget.
- Pairing checks must name the pairing and independent torsion inputs. On only the cyclic subgroup `<g>`, the Weil pairing is trivial and adds no nontrivial homomorphism evidence.

**Exact correction:**

- Require deterministic recompute/check of every Vélu codomain and rational map, `gcd(deg Φ,ℓ)=1`, explicit maps of `g`, `h`, and every base point, exact order `ℓ` of `Φ(g)`, nonidentity/distinct usable base images, and final source-group logarithm verification. Use seeded homomorphism checks only as supplemental tests.
- Restrict current Rust claims to the implemented prime-field rational 2-isogeny. Do not advertise the draft’s general 2/3-chain certificate as implemented.
- Remove A6(ii) F4 from the exponent panel; retain A6(i) as transport correctness/cost only. For F3, mark native-base exponent comparison unavailable until a concrete cover with a genuinely different registered `(κ′,γ′)` is supplied.
- Replace every absolute NO-DESTINATION/CM statement with “no certified destination found within the registered 64-step walk and certificate rules.”
- Make same-labelled `M′` a precisely defined predicate on image elements, not the informal expression `Φ(M)`.

### B10. Cost accounting, censoring, and replay rules are internally inconsistent

**Locations:** draft lines 9, 42–44, 79–85, 97–101; Rust lines 56–112 and 316–363.

A primary cost consisting only of base-field `mul + 20 inv` leaves union-find operations, comparisons, allocations, hash/table work, and PDP control logic unpriced. Those are central to A1 and the matched baselines. `OperationCount::raw_total` is explicitly uncalibrated and also adds semantic counters whose constituent arithmetic may already be counted; it is not a substitute for the draft’s cost unit.

The Rust `memory_cells` is cumulative and has no byte width; it is neither peak bytes nor peak RSS. No code enforces the 24-byte relation model or the 32-GiB cap. `SmallPkmTower::new` uses uncounted exponentiation for generator search, and `membership_path` performs roots in fresh uncounted fields, contrary to full setup/probe charging if used in a run.

“ABORTED ... rerun or drop” permits outcome-dependent exclusion, and comparisons only among COMPLETE runs induce selection bias. Bitwise replay cannot include core-seconds or peak RSS.

**Exact correction:**

- Either register a complete deterministic word/group/memory-operation cost model with weights and sensitivities, or narrow every conclusion explicitly to the field-multiplication model and add a separate non-field-operation gate. Do not call the current `C` total computational cost while matching/PDP work is free.
- Implement `C = multiplications + 20*inversions` only as the registered field-cost component; do not use `raw_total()` for gates.
- Record live/peak bytes with explicit object sizes and allocation ownership, plus measured peak RSS as secondary evidence. Charge setup and rejected/root-finding work on every executed path.
- Pre-register retry rules for infrastructure aborts. Never drop an abort/censor after seeing outcomes; retain it in paired analyses and failure maps. Censored runs must not silently disappear from contrasts.
- Require bitwise replay for mathematical outputs, seeds, discrete counters, relation/matrix hashes, and decisions; compare timings/RSS with declared tolerances instead.
- Freeze B1’s budget from a named reference workload, not separately from each candidate’s cost. Select “best IC” on tuning data only and freeze it.

### B11. Instance laws and integer widths need executable definitions

**Locations:** draft lines 58–71 and 139; Rust `CountedField`/scalar APIs.

F1 requires joint primality of `ℓ` and `2ℓ+1`; F1T requires joint primality of `ℓ` and `2310ℓ+1`. “ℓ = NextPrime(...); p = ... prime” does not specify rejection of the whole pair. F2/F5 need squarefree seeded models, exact subgroup generators, and large-prime/cofactor acceptance rules. All families need explicit generator-order and target-subgroup certificates.

The current Rust field and scalar types are `u64`. Since `k` denotes the approximate `ℓ` size:

- F1 `p=2ℓ+1` exceeds 64 bits at `k=64` and `k=72`;
- F1T `p=2310ℓ+1` exceeds 64 bits at `k=56` and `k=64`;
- `ℓ` itself exceeds the draft’s `ℓ < 2^64` LA restriction at `k=72`.

F1T also has `v2(p-1)=1`, so `SmallPkmTower` permits only height 1 (and trivial height 0); its binary heights 2–16 cannot implement the mixed 2/3/5/7/11 tower on the registered F1T law.

**Exact correction:**

- Specify outer rejection loops that resample `u` until both required integers are prime, with exact stream consumption and bit-length conventions.
- Register squarefreeness, curve/Jacobian model, exact `#G`, `ℓ`, cofactor, `g`, nonidentity, and `[ℓ]g=O` checks for every instance.
- Remove unsupported sizes or implement and test the required 128-bit field/scalar/relation arithmetic before freeze. Do not infer support from the directory layout’s prospective `u64/u128` description.
- Replace the binary-only tower with explicitly typed mixed-radix levels, or declare it incompatible with F1T. Keep the root-of-unity toy tower out of the power-residue experiment.

### B12. Claimed Lean/proof status and implementation status must match artifacts

**Locations:** draft lines 122–141; Rust lines 8–38.

“Proved (blocking)” is not accompanied by theorem file paths, declaration names, dependency revisions, axiom audits, or build evidence. The Rust module explicitly lists major support gaps and contains no panel runner, instance registry, target custody, F2/F3/F5 solver, Cantor arithmetic, RR presentations, general orbit actions, native-base destination search, Wiedemann LA/descent, PDP/rho harness, statistical gates, holdout manifests, or replay implementation.

**Exact correction:**

- Change “Proved” to “required before freeze” unless the actual proof map and checked artifacts are supplied. Include exact declarations and hypotheses, particularly exact-order/orbit lifting for L2 and the degree-1-place/multiset hypotheses for L5.
- Add an implementation matrix mapping every arm, family, gate, cost bucket, and replay requirement to executable code. An arm without an end-to-end arbitrary-target path must be marked NOT IMPLEMENTED, not scheduled for G0–G5.
- Treat the existing small-curve exhaustive isogeny test and arithmetic unit tests as conformance evidence only; they do not validate any exponent gate or panel feasibility.

## Minimum pre-freeze acceptance checklist

The protocol becomes runnable only after all of the following are true:

- [ ] B1–B5 yield coherent, family-specific nulls and feasible paired statistical gates.
- [ ] A2/A3 are removed or explicitly reduced to triviality controls.
- [ ] Collapsed equal-κ RR arms are removed and a nondegenerate probe-yield model is registered.
- [ ] Evaluator-custody holdouts remove all target-log leakage, and cold/amortized workloads are separated.
- [ ] Every arm has a declared column universe, relation verification, full-rank condition, verified base logs, and arbitrary-target source verification.
- [ ] A5/A6 claims are restricted to certified actions/maps and mathematically defined destinations.
- [ ] Every executed operation/allocation path is charged under the registered model, with deterministic censoring and replay semantics.
- [ ] Instance laws, widths, generators, certificates, exact pinned configurations, and proof artifacts are present.
- [ ] The implementation matrix shows actual end-to-end support for every arm admitted to a gate.

Until then, no G0 pass, exponent lead, width-only classification, kill, equivalence, or cost comparison from this design would be interpretable.
