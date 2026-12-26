# GM source review

## Scope and decision

Reviewed `MYTHOS_REPORT.md` against `prompts/COMMON.md`, `prompts/GM.md`, and both files in `source_packs/`. This is a mathematical/source review only: no experiments were run, no literature claims were independently refreshed, and no PCC claim is created.

| Card | Verdict | Permissible disposition |
|---|---|---|
| GM-1 decomposition spectrum and exact census | **Retain with clarifications** | Exact enumeration, elementary occupancy bounds, and a solver-audit workload; not an ECDLP mechanism or speedup. |
| GM-2 Weierstrass-family occupancy law | **Major revision required** | Retain only the exact double-counting/enumeration framework until the geometry and probability statements are corrected. |
| GM-3 exchangeable-oracle lower bound | **Retain with corrections** | Restricted-model proof work only, with all decomposition queries charged and the simulation argument stated precisely. |
| Rejected line/conic, EDS, Gray-code/Wagner, smooth-x and related harvesting ideas | **Rejection upheld** | They are coincidence harvesting, summation/decomposition variants, or dominated enumeration, not new mechanisms. |

None of the cards supplies a retained arbitrary-target coordinate attack. GM-1 and GM-2 concern decomposition statistics; GM-3 is a model lower bound. They must not be presented as improvements over rho.

## Cross-cutting source findings

1. The report's blanket literature framing is stale. The prior-art pack, lines 12 and 121–131, records December 2026 sub-rho/subexponential claims. They are not validated algorithms, but statements such as “published analyses find costs above `√p` for every `m`” must be scoped to the named older Semaev/PKM/APS analyses, not current literature as a whole.
2. The atlas already contains `LEAD-ICE-decomposition-probability-audit` and generic-oracle records. GM-1/GM-2 are admissible only as precise advances of the former; GM-3 only as a restricted extension of the latter. A new Semaev, PKM, Coppersmith, or generic-walk lead would be a duplicate.
3. The proposed “Semaev root census” in GM-1 is useful only as an exact recall oracle for an existing solver audit. It is not a new decomposition algorithm and must not revive the duplicate Coppersmith/PKM routes listed in the prior-art pack, lines 133–143.
4. Fourier statements over a group must consistently distinguish `G=E(F_p)` from a proper prime-order target subgroup. The frozen GM-1 experiment chooses prime `#E`, so its one-generator encoding is valid there; the general construction needs a cyclic-group hypothesis or a genuine two-dimensional convolution for `Z/n1 × Z/n2`.

## GM-1 — retain as exact audit work

### Mathematically supported core

For finite abelian `G`, the Fourier inversion formula for `N_m`, Parseval, the total-count identity, and the Cauchy–Schwarz occupancy bound are elementary and correctly directed. In particular,

`Occ_m(F) ≥ |F|^(2m) / E_m(F)`

and the stated spectral bound

`E_m(F) ≤ |F|^(2m)/n + |F|(β|F|)^(2m−2)`

follow by bounding the nonprincipal spectrum by `β^(2m−2)|F|^(2m−2)` and applying Parseval once. Theorem B is explicitly conditional on `hβ`; it must remain conditional, and its vacuity at IC-sized interval bases is correctly acknowledged.

The exact toy census is a meaningful audit mechanism: one cyclic convolution gives counts for all targets, rather than running a summation-polynomial solver separately for each target. It has no online arbitrary-target coordinate input and recovers no scalar, so its category is enumeration/proof support only.

### Required clarifications before use

- Define `N°_m` and `M_m` consistently. The report divides ordered nondegenerate tuples by `m!` but retains sign order; the Poisson mean `2^m C(|F|/2,m)/n` is therefore the appropriate leading mean, not `|F|^m/n`.
- The displayed degenerate-tuple bound needs a precise union-bound statement: fix a pair, choose its signed value, and count the remaining `(m−2)`-tuples. “Same-point terms” should not be left as an unquantified correction.
- For NTT exactness, a single modulus must exceed every convolution coefficient, with sufficient input/convolution length to avoid unintended wraparound; otherwise use enough moduli and exact reconstruction. For FFT, use an actual rounding/error bound rather than treating the displayed heuristic margin as a proof.
- The experiment must define the standard errors used by its `3σ`/`5σ` gates, including whether repeated shifts on one curve are independent replicates (they are not). Keep all outcomes, including failures of the Poisson model.
- The structured AP control tests sensitivity of the energy diagnostic; it is not evidence that interval coordinate sets have similar structure.

### Experiment/kill-gate assessment

The frozen prime list, curve-selection rule, interval shifts, matched random and adversarial controls, exact total-count support gate, resource cap, and retained histograms are the right shape. This is the strongest of the GM cards. The kill criterion rejects a Poisson/null model, not an ECDLP attack, and must be reported that way. A deviation is only a trigger for further analysis, never proof of exploitable additive structure.

## GM-2 — exact census retained, theorem claim not accepted

### Exact identity worth preserving

Summing representation/energy counts over all nonsingular short-Weierstrass coefficients and over coordinate tuples is a legitimate fibered double count. Exhaustive small-`p` enumeration can test that identity exactly. This is a distinct family-averaged extension of the decomposition-probability audit, not a new summation-polynomial solver.

### Defects in Theorem C and its corollaries

1. **The fiber needs a precise geometric model.** Clearing chord–tangent denominators can introduce extraneous points at vertical/exceptional loci and omit points at infinity. Before applying Lang–Weil, define a projective closure or normalization, remove exceptional loci, and account for singular and non-absolutely-irreducible components. “Generically a curve” is insufficient for a uniform explicit error over all tuple types. [pcc:unverified]
2. **Lang–Weil does not prove `⟨c(x)⟩=1+o(1)`.** The report itself makes this a separate key hypothesis. Consequently the `1/m!` average law is conditional, not a theorem established by Theorem C.
3. **The varying group order cannot be replaced by one `n`.** The family contains curves of different orders. The occupancy corollary must use per-curve normalization `Occ_m/n_{a,b}` or retain explicit order-weighted moments; `⟨Occ_m⟩/n` is undefined as written.
4. **The claimed negative design result does not follow.** A lower bound on average occupancy and Markov on average energy do not upper-bound occupancy on a positive fraction of curves. High energy can coexist with high occupancy and high multiplicities. Remove the statement that no interval is relation-rich unless a separate upper-bound argument is supplied.
5. **The asymptotic occupancy conclusion needs explicit relative-error hypotheses.** `H^m ≪ p`, control of `D_m`, uniformity of Lang–Weil errors, and convergence of the component average must be stated together; the displayed shape alone does not establish `(1−o(1))`.

### Experiment/kill-gate assessment

The per-curve exhaustive energy census and exact integer identity are useful. Separate exhaustive fiber enumeration from the 2,000-tuple estimator: a sampled `FE` cannot satisfy an identity whose left side sums over **all** `x`. Define the exhaustive identity on a smaller feasible grid and report the sampled component estimate separately with uncertainty.

The interval `[0.8,1.25]` is an arbitrary hypothesis screen, not a Lang–Weil confidence interval. The location null is useful, but equal average `c` outside `I` does not by itself validate irreducibility. Until these corrections are made, GM-2 is an exact-enumeration proposal with a conditional research hypothesis, not a “rigorous average-case lower bound.”

## GM-3 — restricted proof work retained after repair

### Valid intuition and scope

Exchangeability is the correct reason that a random-like coordinate predicate independent of the secret adds no generic-group information. Conditional on the encoding permutation, permuting labels preserves the label law, so such labels can be lazily simulated without knowing the hidden scalar. Shoup's bound can then be applied to the resulting generic transcript. This is a model theorem, not an unconditional lower bound for real coordinate algorithms.

The empty-decomposition hybrid also isolates a useful threshold: for a uniform size-`N` factor base, a fixed target has expected at most `N^m/r` ordered `m`-sum representations. If `N ≤ r^(1/(2m))`, the union-bound term is `O(T/√r)` and cannot change the generic square-root barrier at constant success probability.

### Required corrections

- **Charge decomposition queries.** Theorem D allows arbitrarily many `O_h` queries, but Theorem E is false if `D` queries are unlimited while `T` counts only group operations. Define `T` as at least group plus decomposition-query count (and state how output/list size is handled), or introduce a separate `q_D` term `q_D N^m/r`. [pcc:unverified]
- **Fix the notation in the exchangeability proof.** `h' := h∘σ^−1` is ill-typed as written because `σ` maps group elements to strings. Define the induced label function on encodings, or compare `h∘π` for a random permutation `π` of `Z/r`.
- **State the hybrid on the all-empty transcript.** Adaptive queries following previous nonempty answers need not leave `F` conditionally uniform. The correct union bound follows the query path determined by empty answers until the first discrepancy.
- **Use explicit success-probability language.** The additive `T N^m/r` term is a bad-event probability bound. Do not turn it into a high-probability statement without the corresponding Markov/success factor.
- **Do not claim coverage of real intervals, QR labels, or incidence labels.** The theorem covers the stated exchangeable model. Real coordinate predicates need a separate bridge; the proposed toy bridge experiment can falsify a heuristic analogy but cannot prove non-exchangeability or a real-curve lower bound.
- The “free-oracle upper bound” is background motivation, not evidence about Semaev cost. Keep its linear-algebra, relation-generation, and decomposition-query assumptions explicit.

### Experiment/kill-gate assessment

A simulator sanity test may catch implementation/model errors, but it is not a support gate for a mathematical proof and cannot validate the bridge to real curves. The proposed “every pipeline ≥0.8√(πr/2)” prediction is also too specific without fixing each pipeline's exact algorithm and success criterion. Prefer deterministic transcript tests for label simulation and exact small-group comparisons of the bad-event probability. Any real-curve walk component would be duplicate rho work and should not be added as a new lead.

## Final GM recommendation

Advance GM-1 as a corrected exact census under `LEAD-ICE-decomposition-probability-audit`; advance GM-3 only as explicitly restricted oracle-proof work. Keep GM-2 at the exact double-counting stage pending the repairs above. Do not adopt any rejected harvesting or summation-structure idea, and do not claim an arbitrary-target attack, a speedup, or a verified theorem from this report alone. [pcc:unverified]
