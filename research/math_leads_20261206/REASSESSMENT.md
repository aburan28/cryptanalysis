# Alive-lead reassessment against End(E) = O_K (mythos-5-1, two partial runs)

Both runs truncated at the token cap; the recorded partial rankings are kept
verbatim below. Headline judgments that survived both runs: the new fact
raises only BETWEEN-CURVE leads (the crater is an explicit Z/11596 torsor
reachable by degree-3 Velu steps, seconds of work); in-curve leads are
unchanged because every endomorphism acts on E(F_p) as a known scalar;
NS(E x E) rank 4 with the graph-of-omega class (degree ~2.4e8) is RAISED;
the hecke-multiview walk is LOWERED to constant-factor (isogenies preserve
logs exactly, each view adds B fresh unknowns).

## Partial ranking 1 (truncated at 16k)

```
**Judge's framing before the re-rank.** The new fact is real but modest: End(E)=O_K with D_K ≈ −4p/9 and h = 11596 = 2²·13·223 is the *generic* ordinary situation, not a small-discriminant CM gift. Its one concrete asset is that the crater is now a cheaply materializable cyclic torsor: (D/3)=1 and Φ₃ has four F_p-roots, so two of the four rational 3-isogenies are horizontal, Vélu degree-3 steps cost O(1), and the whole 11596-curve crater plus its Z/11596 coordinate is a few seconds of work. Every endomorphism still acts on E(F_p) as a *known scalar* (π = 1, the extra generator (π−a)/3 a known scalar mod n), so nothing in-curve changes; only leads that use the *between-curve* action are raised, and leads that needed a global canonical lift (degree-11596 class field) or a Z/n ray-class target are lowered.

```json
{"id": "cl-fourier-torsor-orbit", "new_rank": 1, "reprice": "Raised: the orbit is now an explicit Z/11596 torsor reachable by degree-3 Vélu steps; experiment: build full crater via horizontal 3-isogenies, FFT the small-x indicator of φ_a(P) over Cl characters, compare to random."}
{"id": "t-ell-orbit-factor-base", "new_rank": 2, "reprice": "Raised: a T_3-orbit base is a concrete replacement factor base on a known cyclic torsor; experiment: base = small-x points on E and its two 3-neighbours pulled back, measure membership gain versus isogeny cost."}
{"id": "hecke-expander-multiview-walk", "new_rank": 3, "reprice": "Raised: two-view walk (E and E_𝔩 via one 3-isogeny) replaces the relation walk at O(1) extra cost; experiment: mirror the stride walk on E_𝔩, record alpha against 0.716 single-view."}
{"id": "talagrand-t2-alpha-bound", "new_rank": 4, "reprice": "Unchanged in value but now has a concrete candidate representation to price; experiment: compute T₂ cost of the torsor-pullback measure versus interval base, predict whether alpha>1/2 is admissible."}
{"id": "haile-tesser-clifford-azumaya", "new_rank": 5, "reprice": "Unchanged by End(E) but is the one crazy group-representation replacement not yet gated; experiment: realise E(F_p) as Azumaya classes of the cubic Clifford algebra, run smoothness-vs-random gate."}
{"id": "ell-isogeny-hecke-sphere-walk", "new_rank": 6, "reprice": "Raised: the 3-sphere has exactly 2 horizontal + 2 descending rational edges, so sphere steps are cheap and oriented; experiment: alternate crater/floor 3-isogeny steps inside the walk, test relation-yield change."}
{"id": "pencil-of-quadrics-clifford-rep", "new_rank": 7, "reprice": "Unchanged; a genuine representation replacement independent of End(E); experiment: encode points as pencil rulings, test whether ruling-coordinate smoothness differs from x-coordinate smoothness on 10⁴ samples."}
{"id": "membership-as-factorization-batched-gcd", "new_rank": 8, "reprice": "Unchanged mathematically, highest local executability; experiment: product-tree gcd of walk x-values against the locator polynomial, measure ms per probe versus current 111 ms pipeline."}
{"id": "brandt-theta-relation-sieve", "new_rank": 9, "reprice": "Mildly raised: weight-1 CM theta series with eigenvalues χ(𝔩)+χ(𝔩̄) are now trivially computable from cyclic Cl; experiment: test whether theta coefficients a_m correlate with relation yield at stride m."}
{"id": "cl-equivariant-hecke-fft-elimination", "new_rank": 10, "reprice": "Raised P(module exists), lowered effect: intrinsic small-x bases do not commute with φ_𝔞; experiment: check whether φ_3 maps small-x to small-x at any rate above random (expected no)."}
{"id": "ramified-prime-embedding-spectrum", "new_rank": 11, "reprice": "Mildly raised: genus theory gives one ambiguous class, the crater involution at step 5798; experiment: locate the 773-twin curve by 3-isogeny walk, compare its interval-base membership density to E."}
{"id": "w2-optimal-quantizer-base", "new_rank": 12, "reprice": "Unchanged; cheap factor-base replacement; experiment: Lloyd-quantize the empirical x-distribution of walk points into 1536 cells, measure hit rate versus interval base."}
{"id": "additive-energy-bsg-certificate", "new_rank": 13, "reprice": "Unchanged; cheap certificate on existing data; experiment: compute E(S,S) of the pair-key set and compare to |S|³/n random expectation."}
{"id": "weil-degree-obstruction-prefilter", "new_rank": 14, "reprice": "Unchanged, structural; experiment: enumerate degree-≤4 x-prefilters, verify Weil bound forbids sub-Bezout decomposers at B=1536."}
{"id": "fourier-deligne-dual-variety", "new_rank": 15, "reprice": "Unchanged; character-sum lead untouched by End(E); experiment: compute Fourier transform of S_3 indicator at 10³ frequencies, test concentration beyond √p."}
{"id": "power-residue-smoothness-p-minus-1", "new_rank": 16, "reprice": "Unchanged; cheap membership-probe replacement using smooth p−1; experiment: prefilter by χ_d(x) for d∈{7,11,31}, measure false-positive rate and speedup."}
{"id": "zech-index-coordinates", "new_rank": 17, "reprice": "Unchanged; same CRT key space idea as power residues; experiment: define base as small index in Z/331 component, test smoothness versus random."}
{"id": "unirationality-of-w-m", "new_rank": 18, "reprice": "Unchanged; experiment: verify universal-pencil parametrization of W_3 over F_p numerically and count rational points versus Lang–Weil."}
{"id": "hecke-eigen-rows-modular-param", "new_rank": 19, "reprice": "Unchanged: E/Q (N=2⁴·3³·19·23) is non-CM, the mod-p CM is irrelevant to φ; experiment: compute modular degree and test a_ℓ-weighted rows for yield correlation."}
{"id": "elliptic-normal-curve-incidence", "new_rank": 20, "reprice": "Unchanged; experiment: build the degree-3 incidence model for m=3 and count decomposable triples against Semaev baseline."}
{"id": "frame-matroid-rank-certificate", "new_rank": 21, "reprice": "Unchanged; exact and cheap; experiment: compute gain-graph frame-matroid rank of current relation set, compare to sparse elimination rank."}
{"id": "spectral-weil-uniformity-probes", "new_rank": 22, "reprice": "Unchanged; experiment: bound discrepancy of the stride probe sequence via Weil, compare to observed membership variance."}
{"id": "sixth-moment-spectral-selection", "new_rank": 23, "reprice": "Unchanged; experiment: select interval base minimizing sixth moment of its Fourier coefficients, test yield."}
{"id": "katz-convolution-delta-f", "new_rank": 24, "reprice": "Unchanged; experiment: compute additive convolution spectrum of δ_F for the 1536-point base, test for non-generic peaks."}
{"id": "fixed-field-density-certificate", "new_rank": 25, "reprice": "Unchanged; theoretical certificate only; experiment: write the CDM density statement for the decomposable-set definable family, check against empirical 0.716."}
{"id": "modular-witness-recovery-hecke-fiber", "new_rank": 26, "reprice": "Unchanged; survivable but global-modular, untouched by local CM; experiment: test rationality of Hecke fibres over X_0(N) at a few primes."}
{"id": "beurling-selberg-weighted-base", "new_rank": 27, "reprice": "Unchanged; experiment: weight the interval base by a Beurling–Selberg majorant, certify coverage threshold via Weil and measure yield."}
{"id": "prime-multiplier-orbit-zero-density", "new_rank": 28, "reprice": "Unchanged; experiment: run prime-multiplier walk, fit tail against Dirichlet zero-density prediction."}
{"id": "rational-curve-rigidity-kummer", "new_rank": 29, "reprice": "Sharpened not raised: NS(E×E)≅Z²⊕O_K now, all classes still scalar identities; experiment: confirm the index-3 lattice refinement adds no rational curve on S_3."}
{"id": "eichler-shimura-level-search", "new_rank": 30, "reprice": "Unchanged, low; experiment: j-trace relation at level 188784 only; no further levels."}
{"id": "neron-severi-closure-kill", "new_rank": 31, "reprice": "Sharpened kill: O_K-lattice makes the scalar-identity statement complete; experiment: none beyond recording the refined lattice."}
{"id": "katz-sarnak-monodromy", "new_rank": 32, "reprice": "Unchanged; pure theory; experiment: determine monodromy group of the completed-sum sheaf for m=3 symbolically."}
{"id": "sup-spectrum-chung-coverage", "new_rank": 33, "reprice": "Unchanged; experiment: compute sup-spectrum of the base Cayley graph, compare predicted k-fold coverage to observed."}
{"id": "fredholm-ihara-zeta-yield", "new_rank": 34, "reprice": "Unchanged; experiment: compute Ihara zeta of the 1536-node base graph, correlate with observed relation yield."}
{"id": "gross-lucianovic-ternary-probe", "new_rank": 35, "reprice": "Lowered: the setting is now commutative O_K with binary forms, ternary/quaternion probe loses its object; experiment: none."}
{"id": "covering-sequence-descent-autocorrelation", "new_rank": 36
```

## Partial ranking 2 (retry at 32k, 15 rows)
```
**Pricing principle applied.** The new fact is a *negative-structural* one for points: Cl(O_K) (and Cl(Z[π])) acts transitively on the 11596-curve crater (23192-curve floor), and every horizontal isogeny transports logs exactly; every endomorphism of E acts on E(F_p) as a known scalar λ(α) mod 𝔫 = (π−1), and the smallest non-integer endomorphism has norm ≈ |D_K|/4 ≈ 2.4·10⁸. So the CM structure reaches E(F_p) only through (i) scalars (closed MITM) and (ii) fresh unknowns on other curves (linear factor-base enlargement, no exponent change). Leads that live in the log space with known scalars (synthetic benchmark) or at exponent level are untouched and remain the cheapest decisive experiments.

```json
{"id":"talagrand-T2-alpha-bound","new_rank":1,"reprice":"Unchanged—Cl reaches E(F_p) only via scalars, so no isogeny multi-view source escapes the bound; next: extend the T2 proof to isogeny multi-view sources, publish the escape list."}
{"id":"additive-energy-BSG-pairkey","new_rank":2,"reprice":"Unchanged and now exactly computable because all logs are known; next: compute E(F) in Z/n for the interval base, test whether it predicts alpha=0.716."}
{"id":"katz-convolution-spectrum-deltaF","new_rank":3,"reprice":"Unchanged; next: sparse DFT of δ_F over Z/n at 10^6 sampled frequencies, compare 3-fold convolution mass to measured relation yield."}
{"id":"weil-degree-prefilter-obstruction","new_rank":4,"reprice":"Unchanged; next: prove any degree-d algebraic x-prefilter passes ≥(1−d/√p) of random points, bounding sub-Bezout decomposer gain."}
{"id":"sixth-moment-interval-selection","new_rank":5,"reprice":"Unchanged; next: rank 200 translates/dilates of the interval base by exact sixth moment, re-measure yield on the best one."}
{"id":"sup-spectrum-chung-coverage","new_rank":6,"reprice":"Unchanged; next: compute the largest nontrivial character of δ_F, certify the k-fold sumset coverage threshold k0."}
{"id":"frame-matroid-gain-graph-rank","new_rank":7,"reprice":"Unchanged; next: compute the gain-graph rank of the current 1536-column relation matrix and compare with Wiedemann rank."}
{"id":"membership-as-factorization-gcd","new_rank":8,"reprice":"Unchanged; next: product-tree gcd of 2^16 candidate x-values against the locator polynomial, measure ms/probe vs sorted lookup."}
{"id":"neron-severi-closure-Kum","new_rank":9,"reprice":"Raised—NS(E×E) has rank 4, the extra class is the graph of ω with degree ≈2.4e8, a scalar identity on F_p-points; next: write the closure proof with explicit generators."}
{"id":"hecke-expander-multiview-walk","new_rank":10,"reprice":"Lowered to constant factor—isogenies preserve logs exactly and each view adds B fresh unknowns; next: precompute the crater, measure hits per multiplication on 3-isogeny walk vs plain add-walk."}
{"id":"clO-fourier-torsor-orbit","new_rank":11,"reprice":"Changed in form—Cl cyclic of order 11596 makes it a length-11596 DFT; next: DFT the in-base indicator of ψ_c(P) over c for 100 points, test flatness."}
{"id":"fixed-field-density-CDM","new_rank":12,"reprice":"Unchanged; next: state the CDM count for the stride-walk difference variety, check it against the measured 0.716 slope."}
{"id":"elliptic-normal-curve-incidence","new_rank":13,"reprice":"Unchanged; next: compute m=3 incidence counts on the normal model, compare with summation-polynomial root counts at p=4703."}
{"id":"unirationality-Wm-universal-pencil","new_rank":14,"reprice":"Unchanged; next: decide unirationality of W_3 over F_p via an explicit pencil; if yes, time a parametrized decomposer."}
{"id":"rational-curve-rigidity-Sm","new_rank":15,"reprice":"Slightly raised—NS rank 4 with the extra class of degree ≈2.4e8 leaves no low-degree classes; next: enumerate curve classes of degree
```