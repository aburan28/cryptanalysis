# math_leads_20261206 — batch 2: refined experiment queue (2026-12-07 04:26 UTC)

Delphi refinement pass (mythos-5-1 x 4 chunks, mythos-5-2 x 3 chunks) over the 53
surviving leads, with the batch-1 measurements in the prompt. For each lead: the
next locally runnable experiment, measurable gates, the kill threshold, what a
proof will require, proof status, and a run priority. The six batch-1-killed
leads are marked in LEADS.md/leads.json and omitted here. Everything is a
proposal: unverified until measured or proved [pcc:unverified]. No speed claim.

Priorities: P5 x 2, P4 x 5, P3 x 12, P2 x 20, P1 x 14.

Batch 2 runs the eight locally decisive experiments X1-X8 below (see
`experiments/batch2/`); the rest of the queue is sequenced by priority.

---

## Additive-closure screen of non-residue-class predicates

*id:* `rad-novel-field-representation-rad-m52-1` · *judge:* 5 · *priority:* P5 · **runs now as X8 (partial: predicate density only)**

**Next experiment.** Sample 10^5 base points once, form 10^8 batched affine adds. Predicates: (i) cyclic [31,21] code plus k=19,23 sub/supercodes, (ii) Eisenstein short-lift N(x̂) y-smooth, (iii) integer-lift y-smooth, (iv) CF quotients of x/p ≤ q, (v) necklace rank; δ∈{2^-8,2^-10,2^-12}; compute Z and ε̂; control predicate x∈interval. Repeat at a 27-bit prime with prime-order curve. E6 already shows (ii),(iii) are not smoother; here only closure matters. <10 min.

**Measurable gates.**
- Z ≥ 5 at all three δ for at least one predicate (μ ≈ 9.8·10^4, σ ≈ 313 at δ = 2^-10)
- ε̂ non-decreasing from 27-bit to 31-bit prime for that predicate
- control interval predicate gives |Z| < 3 at every δ (harness sanity)

**Kill.** |Z| < 3 for every predicate at every δ, or ε̂ decreasing from 27 to 31 bits for every predicate with Z ≥ 5 ⇒ no representation changes the exponent; relation yield is a function of B alone.

**What a proof will require.** Theorem: for predicates of bounded algebraic complexity, ε = O(p^{-1/2}). Obligations: (1) the surface {(x_1,x_2,x(P_1+P_2))} is absolutely irreducible of bounded degree (provable-now); (2) Deligne bound on character sums over it twisted by predicate indicators (provable-with-effort); (3) non-algebraic predicates (codes, carries, continued fractions) have no available tool — experiment only. Hardest: (3).

**Proof status.** heuristic-plus-experiment-only

---

## Katz convolution spectrum of the factor-base skyscraper δ_F

*id:* `w3-homological-sheaf-1` · *judge:* 3 · *priority:* P5

**Next experiment.** Sage/C, ~5 min: load 1536 benchmark logs. Sparse spectrum: 2^17 uniform j, delta_hat(j)=sum zeta_n^(j*log P) by 3 ns table lookup; moments M4/B^2, M6/B^3, M8/B^4 for current x-interval base, 20 x-rerandomised bases, and the frontier 48x32 GAP base (calibration: predicted M4/B^2 = 683). Exact signed 3-decomposable set via B^3/6 log-triple bitmap (268 MB); undecomposable fraction and multiplicity histogram.

**Measurable gates.**
- some non-GAP base with |M_{2m}/B^m - m!| > 5 sigma, sigma = sqrt(m!/2^17): 0.0039 (m=2), 0.0068 (m=3), 0.0135 (m=4)
- exact undecomposable fraction deviates from exp(-2B^3/(3n)) = exp(-1.124) = 0.325 by > 10% relative
- GAP base returns M4/B^2 = 683 +- 1% (diagnostic calibrated)

**Kill.** all 21 x-structured bases within 5 sigma of 2, 6, 24 and undecomposable fraction within 10% of 0.325: convolution spectrum generic, counts Poisson, alpha_F = 1/2 certified for interval bases; non-Poisson behaviour attributable only to deliberate GAP log-structure; lead closed.

**What a proof will require.** Theorem: if logs of F have Weyl sums o(B), then M_{2m} = m! B^m (1+o(1)) and 3-decomposition counts are Poisson(2B^3/3n). Obligations: (i) moment-convolution identity (finite Fourier, provable-now); (ii) Katz: large Tannakian group forces Gaussian moments (Katz/Larsen); (iii) equidistribution of logs of x-interval points in Z/n: hardest, no tool beyond heuristics; the bitmap gives only a finite certificate.

**Proof status.** heuristic-plus-experiment-only

---

## Spectral (Weil-type) uniformity bound for structured probe sequences

*id:* `math-additive-combinatorics-m51-2` · *judge:* 3 · *priority:* P4

**Next experiment.** Premise untouched by batch-1 (E7 QR density tests only the multiplicative character). Run the C spectrum program: S = x(F+F) as uint32 (|S|~1.155e6); 4096 frequencies (2048 uniform, 2048 structured: 2^j, d*alpha_a^{-1}, d<=16); exact r*s mod p in 64-bit, sincos of 2*pi*(rs mod p)/p, Kahan sums (~95 s). Add sampled energy: 10^9 random triples (a,b,c) in S^3, bitmap-test a-b+c in S (256 MB bitmap).

**Measurable gates.**
- random-expected max |S^(r)| ~ sqrt(|S| ln 4096) ~ 3100; gate = max > 10*sqrt(|S|) = 10750 at some r, reproduced on a fresh sample containing r and 2r..16r
- mean |S^|^2 over uniform r within 2% of |S|(1-|S|/p) ~ 1.154e6
- p*mean|S^|^4 vs |S|^3*(hits/1e9) within 10% (sampling sigma ~3.5%, so the old 3% tolerance was too tight)
- corrected certificate: gain of any AP/Bohr schedule <= 1 + M*21/|S|; with M <= 5*sqrt(|S|) this is 1.10, not 1.001

**Kill.** max over 4096 frequencies < 5*sqrt(|S|) = 5375 and energy consistency within 10%: then no AP-ordered probe schedule over-hits by more than 10% in expectation (no exponent effect); lead closes as a weak certificate.

**What a proof will require.** Theorem: for every AP T, |#(S cap T) - |S||T|/p| <= M*||T^||_1/p, M = max_{r!=0}|S^(r)|. Obligations: (i) Parseval (trivial); (ii) ||T^||_1 <= p((4/pi^2)ln|T|+2) (Dirichlet kernel, classical); (iii) bound M for S = x(F+F) — hardest: no Weil bound applies to a subset of X; sampled M is only probabilistic; full DFT of length 2^31-1 (Bluestein, ~64 GB) infeasible locally.

**Proof status.** heuristic-plus-experiment-only

---

## Freiman-type density theorem: geometry contributes only the twist factor

*id:* `math-summation-variety-geometry-m52-4` · *judge:* 2 · *priority:* P4

**Next experiment.** C, ~20 s: frontier base Y (1536 points, 48x32 anchor x stride GAP in logs), X = x(Y). Enumerate all C(1536,3) = 6.03e8 unordered x-triples through the quadric-cone S_3 form (~15 mulmod, ~30 ns); log every zero. Independently enumerate signed log-triples +-y1+-y2+-y3 = 0 by bitmap; match the two zero sets; classify each as structural (GAP identity) or accidental. Compute additive energy of log Y vs closed form 73744*21856 = 1.612e9 (M4/B^2 = 683).

**Measurable gates.**
- S_3 zero set and signed log-triple set coincide: 0 mismatches
- accidental relations <= 3 (signed Poisson mean 4*C(B,3)/n = 1.12)
- additive energy within 1% of 1.612e9

**Kill.** accidental relations >= 10, or any size-1536 X with energy within 2x of random (B^2 + B^4/n = 2.36e6) showing >= 10x predicted triple count: reopen base geometry. Otherwise geometry contributes only the twist stratum and the GAP is the Freiman-extremal base.

**What a proof will require.** Theorem: |X^3 cap S_3(F_p)| = #{+-y1+-y2+-y3 = 0, y_i in log Y}/4 (Semaev: S_3 vanishes iff +-P1+-P2+-P3 = O; provable-now). Structure: count >= K B^m/(m! n) forces density K^(-O(1)) subset of a bounded-rank GAP in logs (BSG + Freiman-Ruzsa in Z/n; provable-with-effort, enormous constants). Hardest: 'floor cannot be evaded' is a lower bound over all bases: heuristic.

**Proof status.** provable-with-effort

---

## Fixed-field density certificate (Chatzidakis–Hrushovski / CDM)

*id:* `rad-difference-algebra-models-rad-m51-1` · *judge:* 5 · *priority:* P4

**Next experiment.** Freeze the relation-walk predicate (anchors, strides, iterate word, hash step); run N = 2^28 trials per rung on y^2 = x^3 - 3x + c with prime order at p = 2^27-1, 2^29-1 and M31, B = 1536 by the same rule. Cost about 3 * 2^28 * 30 ns = 24 s. Record hits/trial per rung versus 2B/p (M31: 1.43e-6, about 384 hits).

**Measurable gates.**
- |hits/trial - 2B/p| <= 3 sqrt((2B/p)/N) at all three rungs
- rung-to-rung relative drift within the p^{-1/2} band
- hit x-values uniform over the factor base (chi-square p > 0.01)

**Kill.** Gate holds at all rungs: relation source closed by theorem. Gate fails (>= 5 sigma excess): the predicate carries a non-definable hash-driven correlation to isolate, not a free relation; either way no alpha movement.

**What a proof will require.** Theorem (Chatzidakis-Hrushovski/CDM): for a fixed difference-field formula with parameters, |phi(F_p)| = c p^d + O(p^{d-1/2}) uniformly in p. Obligations: express the hit set as such a formula with d = 0, c = 2B, hash excluded; show any free-relation family would be a d = 1 definable subset of a d = 0 set. Hardest: uniform definability of the walk across p.

**Proof status.** provable-with-effort

---

## Sixth-moment spectral selection of interval bases

*id:* `w3-rh-ii-1` · *judge:* 3 · *priority:* P4

**Next experiment.** Per dev row, 1 h: BSGS logs (2^16 baby table) of ≈ 3·10^4 points in 20 interval-union candidates, |F|=1536 each; per candidate: F+F hash, 3-coverage on 10^5 uniform t, sampled sixth moment on 10^6 frequencies, plus |F+F| (the pair-table size the descent actually uses). Log Spearman(moment, coverage) and coverage spread.

**Measurable gates.**
- some candidate 3-coverage ≥ 26.0% (binomial σ ≈ 0.14% at 10^5)
- Spearman(sixth moment, coverage) ≥ 0.7 over 20 candidates
- |F+F| spread across candidates ≥ 1% (else no pair-table lever)

**Kill.** all 20 coverages within 24.5% ± 0.5% and Spearman < 0.3: interval bases are spectrally random, consistent with the E8 kill of additive x-structure.

**What a proof will require.** Statement: for F = log of an x-interval union with B ≪ p^{1/2}, Σ_T r_3(T)² = (1+o(1))·random value (sixth moment ≈ 6B³). Obligations: (i) Parseval Σ r_3² = n^{-1}Σ|\hat1_F|^6 — provable-now; (ii) |\hat1_F(j)| ≈ √B uniformly — Kohel–Shparlinski gives only p^{1/2} log p ≫ √B at B=1536. Hardest: (ii), short-interval equidistribution beyond Weil.

**Proof status.** heuristic-plus-experiment-only (Parseval part provable-now)

---

## Formal-group cocycle steering (importance-sampled walk)

*id:* `w3-smoothness-iii-2` · *judge:* 5 · *priority:* P4 · **runs now as X6**

**Next experiment.** Premise intact (gcd(n,p)=1 gives the unique section s=[1−e], e≡1 mod n, e≡0 mod p). Enumerate x<2^20, Tonelli–Shanks, both points (N≈2^20). Hensel-lift, compute [e]P̃₀ mod p², κ(P)=t([e]P̃₀)/p with t=−x/y. Verify cocycle identity on 10^3 random pairs. Compute max over a∈[1,2^16] of |Σ e(aκ/p)|/√N by direct vectorised sum (2^36 ops ≈ 1 min); repeat on [2^20,2^21).

**Measurable gates.**
- cocycle identity κ(P+Q) = κ(P)+κ(Q)+c(P,Q) holds 1000/1000
- max_a |Σ e(aκ/p)|/√N ≥ 8 for some a ≤ 2^16 (extreme-value expectation over 2^16 Gaussian sums ≈ 4.5)
- same a exceeds 8 on the second interval

**Kill.** Max normalized bias ≤ 4.5 on both intervals ⇒ κ equidistributed on x-intervals; no steering possible; closed.

**What a proof will require.** Theorem: max_a |Σ_{x(P)∈I} e(aκ(P)/p)| ≤ C√|I| log p. Obligations: (1) κ well defined, 2-cocycle formula from the formal group over Z/p² (provable-now); (2) κ expressed through the carry (f(x)−y²)/p, a Witt/δ-ring component not algebraic over F_p (provable-now); (3) exponential-sum bound for carry functions — no tool, Weil inapplicable. Hardest: (3).

**Proof status.** heuristic-plus-experiment-only

---

## Additive-energy / BSG certificate of the pair-key set

*id:* `math-additive-combinatorics-m51-1` · *judge:* 3 · *priority:* P3

**Next experiment.** Load pruned S (log exact |S|), build S_log = +-(L+L) mod n as a 2^31-bit bitmap; 1e7 uniform triples per space, fixed seed; count s1+s2-s3 in S (hash) and in S_log (bitmap); rho = hit fraction / (|S|/p) and / (|S_log|/n). For 1e4 random shifts r histogram |S cap (S+r)| against Poisson(622) and Poisson(2485). <10 min.

**Measurable gates.**
- rho_x within 1 +- 5 sigma, sigma ~1.4% (open only if rho_x >= 1.07)
- rho_log within 5 sigma, sigma ~1.0%; predicted excess 1e-6
- no shift multiplicity beyond mean + 6 sd

**Kill.** Both rho within +-5 sigma and no multiplicity beyond mean + 6 sd: closes BSG/Freiman/small-doubling routes on this base (expected).

**What a proof will require.** Statement: E(S) = |S|^3/p (1+o(1)) for the x-image of +-(L+L). Obligations: (i) S_log energy by direct GAP counting - provable now; (ii) x-space energy needs exponential sums over E(F_p) (Kohel-Shparlinski type) at this density - hardest, open; BSG and Freiman in F_p are proven tools.

**Proof status.** provable-now for log-space; heuristic-plus-experiment-only for x-space

---

## Frame-matroid rank of the gain graph (exact, elimination-free rank certificate)

*id:* `math-random-matrix-rank-m51-1` · *judge:* 2 · *priority:* P3

**Next experiment.** C/Sage replay, < 30 min: load saved 85-hit log (rows s*alpha_a + s'*alpha_b = +-r mod n; support-1 rows as unbalanced loops). At each prefix compute rank_elim by incremental Gaussian elimination mod n and rank_gain = 49 - b via gain-union-find with potentials (gain g = -(+-)s'/s; cycle balanced iff product of gains = 1). Repeat on 1000 reseeded walks; time elimination-monitor and solve rows.

**Measurable gates.**
- 0 disagreements over 1000 x 85 prefixes
- measured elimination-monitor row >= 0.5 ms (predicted 0.85 ms)
- balanced non-tree cycles logged; expected ~0 unless prod s_i = prod s'_i as integers

**Kill.** any prefix disagreement (row model not support-2 gain form, e.g. undetected same-anchor collapse) or elimination row measured < 0.3 ms. Ceiling 1 ms = 0.6% of 170.113 ms regardless.

**What a proof will require.** Theorem: rank over F_n of the 85 x 49 coefficient matrix = 49 - b, b = balanced components (Zaslavsky frame matroid). Obligations: (i) rows are gain-graph incidence vectors (definition check); (ii) Zaslavsky's rank formula over any field for gains in F_n^* (textbook); (iii) support-1 rows as half-edges making their component unbalanced. Nothing hard.

**Proof status.** provable-now

---

## Néron–Severi closure: every F_p-rational curve class on S_3 = Kum(E×E) is a scalar identity

*id:* `math-summation-variety-geometry-m51-1` · *judge:* 2 · *priority:* P3 · **runs now as X1**

**Next experiment.** Batch-1 E4 already did step (2): conductor 3, D_K = -773*1232431, orders Z[pi] and O_K. Remaining, PARI < 1 s: factormod(x^3-3x+21) irreducible (no F_p node; forced by odd prime n); factormod psi_3: 4 roots => End = O_K (h = 11596), 0 roots => End = Z[pi] (h = 23192); psi_4 for completeness; 10 random (a,b): (a+b*pi)Q = (a+b)Q on 1024 corpus points. Record End(E).

**Measurable gates.**
- psi_3 has exactly 0 or 4 F_p-roots (1 or 2 would contradict the conductor-3 computation)
- cubic has 0 F_p-roots
- all 10 x 1024 scalar checks hold

**Kill.** closure, not a speedup: killed only if a scalar check fails or psi_3 root count is 1 or 2 (contradiction with E4); impossible for ordinary E with prime n. Outcome is a ledger row 'rational-curve relations: rank 0, 0 ns' plus End(E) settled.

**What a proof will require.** Theorem: End_{F_p}(E) acts on E(F_p) = Z/n by scalars, and every F_p-rational elliptic-lift curve on Kum(E x E) is the image of a translate of Gamma_alpha, alpha in End. Obligations: (i) scalar action (commutes with pi, cyclic group: provable-now); (ii) NS(E x E)_{F_p} = Z^2 + End via Tate (provable-with-effort); (iii) excluding non-lift curves on the Kummer: hardest, needs NS of the Kummer.

**Proof status.** provable-with-effort

---

## Rational-curve rigidity on S_m (Kummer lift)

*id:* `math-summation-variety-geometry-m52-1` · *judge:* 3 · *priority:* P3 · **runs now as X7**

**Next experiment.** Batch-1 E4 (End = Z[pi], pi = 1 on E(F_p)) supports the End-acts-as-integers step. But (a) is false as stated: the preimage of a rational curve under E^{m-1} -> E^{m-1}/(-1) is a symmetric curve C = -C of any genus (hyperelliptic quotients; Kum(E x E) has infinitely many rational curves). Run the surrogate anyway: p'=10007 and p'' = first prime > 10^4 with a root of x^3-3x+21; Singular: S_3(x,R(x),R'(x)) = 0, R,R' of degree <= 2, then <= 4.

**Measurable gates.**
- degree <= 2: solution set = {(x(P+T), e_T), (e_T, x(P+T))}, x(P+T) = e_T + (3e_T^2 - 3)/(x - e_T), count 2*(|E[2](F_p'')| - 1); for p'=10007 count 2*(|E[2]|-1), possibly 0
- degree <= 4: additional solutions must all be (x(P+T), x(2P+T')) graphs, T,T' in E[2]; count matches enumeration
- both surrogates: discriminant != 0, a_p != 0 (ordinary), #E, j logged

**Kill.** Any solution (R,R') of degree <= 4 not of translation-graph form, verified on 100 random x with group-law reconstruction, kills the rigidity claim and reopens parametrized families. If only graph solutions appear, the graph-form family claim closes; general (non-graph) symmetric curves remain untested.

**What a proof will require.** Reformulated theorem: rational curves on S_m are images of symmetric curves C in E^{m-1}; their relation points are C(F_p), and #(C(F_p) cap F^{m-1}) <= B^{m-1} deg C/p^{m-2} + O(g sqrt(p) log^{m-1} p). Obligations: (i) Kummer quotient lemma (provable now); (ii) abelian varieties contain no rational curves (standard); (iii) box count via Bombieri incomplete sums — hardest, and for m=3 the error term sqrt(p) log^2 p exceeds the main term B^2/p, so it certifies nothing useful.

**Proof status.** provable-with-effort

---

## Unirationality of the symmetric variety W_m and the universal-pencil theorem

*id:* `math-summation-variety-geometry-m52-3` · *judge:* 3 · *priority:* P3

**Next experiment.** C/PARI, 2000 random pencils g0+t*g1 in L(3O)=span(1,x,y): for each b in X (QR-filtered, E7 density 0.4995) solve the t-quadratic (one sqrt), bucket roots. Record 2-fold collisions as calibration (expected C(3072,2)/p ≈ 2.2e-3 per pencil, ≈4 total) and 3-fold collisions (null expectation <1e-5 total; X holds only ≈B^3/(6n)≈0.3 genuine 3-sum relations).

**Measurable gates.**
- 2-fold collision count within 3x of 4.4 (sieve validated)
- survive only if ≥3 three-fold collisions over 2000 pencils, each verified P1+P2+P3=O (null expectation <1e-5)
- throughput ≤ 1.5 ms per pencil

**Kill.** ≤1 three-fold collision in 2000 pencils with 2-fold count within 3x of prediction: random pencils see X only through 2-sums, pair table is universal; record the kill (consistent with E8 span dimension 1).

**What a proof will require.** Theorem: every F_p-rational linear family of m-point relations is a pencil in L(mO); m−2 base points force the 2-sum lookup. Obligations: (i) W_m = Norm(P(L(mO))) unirational (Riemann–Roch, easy); (ii) correct model of S_m and its canonical class — lead's K3/ample claims unverified (kernel of summation in E^m is abelian, K trivial) — hardest; (iii) base-point forcing via Abel–Jacobi.

**Proof status.** provable-with-effort

---

## Cayley–torus chart of P¹(F_p): the prime field as Z/2³¹ (p+1 = 2³¹)

*id:* `rad-difference-algebra-models-rad-m52-2` · *judge:* 5 · *priority:* P3 · **runs now as X5**

**Next experiment.** Premise intact (p≡3 mod 4, p+1=2^31, unaffected by batch-1). Implement ψ and the S_11 test (x+i)^{2^12}=(x^2+1)^{2^11} in F_p(i) with Mersenne fold; microbench 2^24 random x, pinned core, median of 5, same harness as the 4.24 ns hash probe. Enumerate S_11 via g^{2^20 j}, j<2048, pulled back by ψ^{-1}. Count x(tA_a)∈S_11 over the 1536 frontier base points. 2 h.

**Measurable gates.**
- ns/test ≤ 4.24 (median of 5 runs over 2^24 samples)
- |S_11| = 2048 exactly by enumeration, test agrees with enumeration on 2^24 samples
- ≥ 16 of 1536 frontier base points have x(tA_a) ∈ S_11 (Bernoulli expectation 0.0015)

**Kill.** ns/test > 4.24 or fewer than 16 base-point hits ⇒ dead; record as the measured kill of novel field representation (expected: 50–80 ns/test and 0 hits).

**What a proof will require.** Theorem: ψ is a bijection P¹(F_p)→T₁ (elementary, provable-now); the density of x(tA_a) in S_m is 2^m/p + O(2^{m/2} p^{-1/2} log p) by a Bombieri–Weil bound on Σ_P χ(ψ(x(P))) over E (provable-with-effort); hence chart smoothness yields B/p (neutrality lemma). Hardest: character-sum bound uniform in m.

**Proof status.** provable-with-effort

---

## Circle-coordinate representation of F_p (torus of order p+1 = 2³¹)

*id:* `rad-novel-smoothness-rad-m52-2` · *judge:* 5 · *priority:* P3 · **runs now as X4**

**Next experiment.** Implement F_{p^2} = F_p(i), Cayley map kappa, 2-adic angle theta via 31-level Pohlig-Hellman (fix g with g^(2^30) = -1). Sample 10^6 random pairs (P,Q); compute theta mod 2^k of x(P), x(Q), x(P+Q), x(P-Q) for k <= 8; exhaustive affine test over (a,b,c) in (Z/2^k)^3; mutual information I((theta_P, theta_Q); theta_{P+Q}) with plug-in bias correction (about 2^{3k}/(2N ln 2)).

**Measurable gates.**
- bias-corrected MI > 0.1 bit at k = 8 (bias about 0.012 bit at N = 10^6)
- some affine relation holding on > 2^{-k} + 5 sigma fraction of samples
- sanity: theta(x) uniform mod 2^8 (chi-square p > 0.01), theta cost <= 3 us per element

**Kill.** MI < 0.01 bit at k = 8 and no affine relation above 2^{-k} + 5 sigma: circle structure independent of the group law, I(S) = 1, closed.

**What a proof will require.** Theorem: (theta_P, theta_Q, theta_{P+Q}) mod 2^k is equidistributed on (Z/2^k)^3 with error O(p^{-1/2}). Obligations: f = kappa o x o add is rational on E x E; the product character of T_2 of order 2^k composed with (f_1, f_2, f_3) is nontrivial; Weil-Deligne bound on the surface. Hardest: nontriviality (f not a constant times a 2^k-th power), via ramification of x and kappa.

**Proof status.** provable-with-effort

---

## Sup-spectrum (Chung) coverage certificate for the k-fold sumset

*id:* `w3-operator-spectral-1` · *judge:* 2 · *priority:* P3

**Next experiment.** Batch-1 E8 (span{x(P)} dimension 1) already suggests no linear structure; run the 1-minute diagnostic anyway since lead 5 consumes it. Load the 1536 public logs; draw 2^16 uniform a; compute lambda_a = sum_P cos(2 pi a l_P / n) in C; log histogram, max |lambda_a|, K-S distance to N(0,1536), Gumbel-extrapolated max over n-1 characters, k_min. Run the 3-h exact sweep only if max is outside [220,300].

**Measurable gates.**
- max |lambda_a| outside [220, 300] (Gaussian prediction ~257; Gumbel extrapolation to n-1 characters ~265)
- K-S distance >= 0.02
- k_min <= 8

**Kill.** max |lambda_a| in [220,300] and K-S < 0.02: base is spectrally generic, certificate non-vacuous only at k >= 10, which no pipeline stage uses; close, passing the sample to lead 5.

**What a proof will require.** Theorem: r_k(T) >= B^k/n - lambda_*^(k-2) B for all T (Fourier inversion plus Parseval sum lambda_a^2 = nB; provable-now). Non-vacuity needs lambda_* < B^((k-1)/(k-2)) n^(-1/(k-2)); the only proven input is lambda_* << sqrt(p) log p (Kohel-Shparlinski), vacuous at every k. lambda_* ~ sqrt(2 B ln n) needs equidistribution of logs of x-interval points: hardest, no tool.

**Proof status.** heuristic-plus-experiment-only

---

## Cl(Z[π])-equivariant relation module with Hecke-FFT elimination

*id:* `w3-quaternion-ii-1` · *judge:* 5 · *priority:* P3 · **runs now as X3**

**Next experiment.** Batch-1 damage: E3 gives h(Z[π])=23192, but conductor 3 with (D_K/3)=0 forces h(Z[π])=3·h(O_K) and 3∤23192, so re-run quadclassunit on D and D_K and reconcile. Fix End(E) by root count of Φ_3(j(E),Y) over F_p (4⇒O_K, 1⇒Z[π]). Then 8 classes: 10^3 small-x relations per E_a via 5,7-isogeny chains, transport, measure rank gain over Z_n. Record k=lcm(3, ord_223 n) for characters.

**Measurable gates.**
- reconciled class numbers satisfy h(Z[π]) = 3·h(O_K); exponent recomputed
- rank(stack of 8 curves) ≥ 0.9·8·rank(single), each single rank ≥ 0.9·B
- transport cost per relation ≤ 5× per-relation sieving cost (≤ 15 µs)
- character field degree k ≤ 6

**Kill.** rank gain per added class < 0.5·rank(single), or k > 6, or relation entries verifiably depend on (a,b) rather than a^{-1}b ⇒ Hecke-FFT elimination inapplicable; lead dead.

**What a proof will require.** Theorem: the stacked relation module is a free Z_n[Cl]-module and elimination factors through characters. Obligations: (1) End(E) and h via Kohel volcano/PARI (provable-now); (2) Z_n[Cl] ≅ ∏ F_{n^{k_χ}} (provable-now once exponent is right); (3) Cl-equivariance of the matrix — fails unless the base on E_a is ψ_a(base on E), which destroys small-x. Hardest: (3), likely false.

**Proof status.** provable-with-effort

---

## ℓ-isogeny Hecke-sphere relation walk

*id:* `w3-quaternion-ii-2` · *judge:* 3 · *priority:* P3

**Next experiment.** Premise damaged: ℓ=5 is inert (D_K ≡ 2 mod 5); 3 divides the conductor of Z[π] (E4), so 3-isogenies are vertical unless End(E)=O_K, undetermined. ≤ 6 h: Kohel 3-isogeny direction test for End(E); verify split ℓ ≤ 40 via (D_K/ℓ); kernel polynomials for two split ℓ on E and 10^3 Cl-neighbours; 10^6 Hecke steps logging landing class, step ns, hit autocorrelation.

**Measurable gates.**
- Vélu step ≤ 400 ns measured
- landing-class chi-square p ≥ 10^-3 vs B(ℓ)^k δ_E over the 10^3 classes
- hit-indicator autocorrelation |ρ| ≤ 0.05 at lags 1–10
- projected walk row ≤ 5 ms on the 1024 corpus (now ≈ 22 ms of 170 ms)

**Kill.** autocorrelation > 0.05 at any lag ≤ 10, chi-square p < 10^-3, no horizontal split ℓ ≤ 13 for the actual End(E), or kernel precompute for all h=23192 classes (E1/E3) projected > 1 day.

**What a proof will require.** Statement: the horizontal-isogeny walk on Cl(End E) (order 23192, cyc [11596,2]) mixes in O(log h) steps and its multiplier sequence yields relations at random-step rate. Obligations: (i) Ramanujan bound for Brandt matrices — Eichler–Deligne, done; (ii) expansion of the Cl-graph on split primes ≤ 40 — Jao–Miller–Venkatesan under GRH; (iii) relation independence — heuristic. Hardest: (iii).

**Proof status.** provable-with-effort for mixing (GRH); yield claim heuristic-plus-experiment-only

---

## Hecke-expander multi-view walk on the ordinary isogeny class

*id:* `w3-rh-ii-3` · *judge:* 4 · *priority:* P3 · **runs now as X2**

**Next experiment.** E3/E4 imply h(O_K)=11596, h(Z[pi])=23192, (D_K/3)=1: 3 splits in O_K but divides the conductor. Locate E: F_p-roots of Phi_3(j(E),X) (4 => End=O_K, 1 => Z[pi]); list (D_K/l) for l<=50; chain only over split l != 3. Then 8 views via 12-step non-backtracking Velu chains, 1e4 targets: coverage, pairwise correlation, pull-back check, measured R.

**Measurable gates.**
- End(E) determined; >=2 split l<=13 available
- 3-term coverage >=80% at 8 views
- max pairwise hit correlation <0.2
- 135 us < measured R; pull-back correct 1e4/1e4

**Kill.** Pairwise hit correlation >=0.2, or measured R < 135 us, or no split l<=13 besides 3 (chain degrees too large to invert cheaply).

**What a proof will require.** Statement: horizontal l-graphs are Cayley graphs of Cl(O); expansion for Bach primes under GRH (Jao-Miller-Venkatesan). Obligations: (i) End(E) and volcano level (Kohel) - provable now; (ii) view-independence of interval hits on isogenous curves - heuristic equidistribution; hardest: (ii).

**Proof status.** provable-with-effort for expansion under GRH; heuristic-plus-experiment-only for independence

---

## Prime-multiplier orbit with a Dirichlet zero-density tail certificate

*id:* `w3-rh-ii-5` · *judge:* 3 · *priority:* P3

**Next experiment.** Premise damaged analytically: with L=50 (15 primes) every zero-density or Burgess bound is vacuous at n about 2^31 (nontrivial only for L above n^{1/4} about 215). Keep the empirical half: for 1e4 random targets, probes-to-first-3-term hit under ell*T (ell prime <= 50 ascending) versus T+rG; log histograms. Pohlig-Hellman logs of F in (Z/n)^* (m=25565329, BSGS about 5e3 steps), 1e6 random chi, max |1_F-hat(chi)|/sqrt(B).

**Measurable gates.**
- 99th-percentile probes under prime orbit <= 0.8 times random (random about ln(100)/0.245 = 19)
- mean probes both 4.1 +- 0.1 (sanity on delta=0.245)
- max_chi |1_F-hat(chi)|/sqrt(B) >= 3*sqrt(log n) about 13.9 over 1e6 characters

**Kill.** Probe histograms agree within 3% at every percentile up to the 99th and max_chi |1_F-hat(chi)|/sqrt(B) <= 4.5 (Gaussian-flat extreme for 1e6 draws): no multiplicative leverage, certificate vacuous.

**What a proof will require.** Theorem shape: #{t mod n : ell*t not in H for all ell <= L} <= n^{1-c}. Obligations: (i) large sieve/Montgomery zero-density over chi mod n (provable-now, but needs L >= n^{1/4+eps}, not 50); (ii) bound on the multiplicative spectrum of H=F+F+F with F an x-interval; no tool reaches interval sums below p^{1/2}; hardest, unproven.

**Proof status.** heuristic-plus-experiment-only

---

## Sum-product expansion kills doubling-closed cheap-membership bases

*id:* `math-additive-combinatorics-m52-5` · *judge:* 2 · *priority:* P2

**Next experiment.** C, < 10 min, 300 MB: for k = 0..16, I_k = {x in [x0, x0 + 1536*2^k): x^3-3x+21 square mod p}, |I_k| ~ 768*2^k; f(x) = x(2P) = (x^4+6x^2-168x+9)/(4(x^3-3x+21)); bitmap of I_k; count N1_k = |f(I_k) cap I_k|, N2_k = |f(I_k) cap (I_k+I_k)|. Compare with mu = |I_k|^2/p (0.27 at k=0, 1.2e6 at k=16) and 2mu.

**Measurable gates.**
- life: N1_k >= 10 mu at some k
- life: N2_k >= 20 mu at some k
- kill signature: |N - mu| <= 3 sqrt(mu) at all k

**Kill.** all N1_k, N2_k within 3 sqrt(mu) of Poisson means: doubling map has no approximately stable interval base; family closed. Consistent with E8 (no x-linear structure survives).

**What a proof will require.** Theorem: for interval I of length L > p^(1/2+eps), |f(I) cap I| = L^2/p + O(sqrt(p) log^2 p) (Weil/Bombieri incomplete character sums for degree-4 rational f: provable-with-effort). For L < sqrt(p) only Bourgain's sum-product expansion |f(A)+f(A)| >= |A|^(1+delta) applies, weaker than the count; short intervals are the hardest, heuristic only.

**Proof status.** provable-with-effort

---

## Covering-sequence descent via the autocorrelation c(r) = |S ∩ (S−r)|

*id:* `math-character-sums-spectral-m51-2` · *judge:* 2 · *priority:* P2

**Next experiment.** C, < 10 min, one core: bitmap of S_log (1.16M residues mod n). Exact c(r) = |S cap (S - r)| for 4096 uniform r and 3024 structured r = d*alpha_a, d*alpha_a +- e*alpha_b (|d|,|e| <= 32); record mean, sd, min, off-peak deficit delta = 622 - mean. Greedy 2048-term offset sequence avoiding peaks; replay E[tau] in log space on 1024 saved targets, greedy vs random offsets.

**Measurable gates.**
- mean E[tau] reduction >= 5% (>= 3.4 ms of the 68 ms descent row)
- off-peak deficit delta >= 6.2 (1% of 622), matching sum(peak excess)/n
- Parseval check: mean c(r) over uniform r = |S|^2/n = 622 within 2 sd

**Kill.** reduction < 2% or delta < 6.2: translates already near-disjoint off the peak set; Fourier prediction of 0.1% take (0.07 ms) stands, below landing threshold; lead closed.

**What a proof will require.** Theorem: E[tau] >= n/(2|S|) with equality iff translates S - r_k are disjoint, and the off-peak deficit is sum(peak excess)/n. Obligations: (i) first-hit identity and floor (inclusion-exclusion, provable-now); (ii) c(r) Fourier expansion, peaks localised to (F-F)+(F-F) for AP-union F (provable-now); (iii) quantitative off-peak bound from spectral mass (provable-with-effort). No hard obligation.

**Proof status.** provable-now

---

## Weil-degree obstruction for algebraic x-prefilters (sub-Bezout decomposer)

*id:* `math-character-sums-spectral-m52-4` · *judge:* 3 · *priority:* P2

**Next experiment.** Flaw (not from batch-1): the bound in (a) is vacuous — ||1^_X||_1 ~ p*sqrt|X| for flat X, so error ~ d*sqrt(p|X|) ~ 5e7*d > |X|. Re-aim as empirical: reuse Lead 1's spectrum of X=S; additionally precompute a 256 MB Legendre bitmap and, for 2000 random f of degree <=4 (plus x-c, x^2+ax+b families), count {x in X : chi(f(x))=1} vs Binomial(|X|,1/2); ~4 min.

**Measurable gates.**
- spectrum: M = max|1^_X(k)| <= 5*sqrt(|X|) = 5375 over 4096 k; record the measured constant C = M/sqrt(|X|)
- predicate scan: max |z-score| over 2000 predicates <= 4.5 (expected max ~3.9); any |z| >= 6 must reproduce on a second factor base F' (fresh B points)
- mean |1^_X|^2 within 2% of |X|(1-|X|/p)

**Kill.** All 2000 degree<=4 predicates have |z| <= 4.5 and M <= 5375: no low-degree coordinate prefilter captures X beyond density; the Weil-inequality route is abandoned (vacuous), the negative survives only empirically. Conversely a reproducible |z| >= 6 predicate reopens the decomposer.

**What a proof will require.** Theorem-shaped: for F = {x <= B}, |sum_{P,Q in F} chi(f(x(P+Q)))| = o(B^2) for deg f <= d. Obligations: (i) x(P+Q) as rational function on E x E (trivial); (ii) incomplete 2-dim character sum over a box of size B^2 ~ p^{0.68} on a surface — completion/Deligne gives error ~ d*p*log^2 p >> B^2; needs Burgess/Chang-type box results on curves (hardest, open at this size).

**Proof status.** heuristic-plus-experiment-only

---

## Elliptic-normal-curve incidence model of the m-sum decomposer

*id:* `math-summation-variety-geometry-m52-2` · *judge:* 3 · *priority:* P2

**Next experiment.** Premise untouched by batch-1. Implement v(P) = (1 : x : y : x^2), D(Q;P1,P2,P3) = det[v(-Q);v(P1);v(P2);v(P3)] via 3 minors (~12 mulmods). Check: 1024 frontier witnesses; 10^5 random true decompositions (group law); 10^7 random quadruples (false positives); time D vs monomial S_4 on 10^7 quadruples. Also audit the frontier profile for any charged row that evaluates a 4-point predicate; project 10^3 targets from -Q and re-find witnesses as collinear triples.

**Measurable gates.**
- 0 mismatches on 1024 witnesses and 10^5 true decompositions
- false positives on 10^7 random quadruples <= 5 (expected ~1/p * 1e7 ~ 0.005)
- determinant >= 5x faster than S_4 evaluation
- collinearity recovery of 10^3 projected targets = 100%

**Kill.** Agreement < 100% (sign/point-at-infinity handling) or profile audit shows no charged row evaluates a 4-point predicate (expected: frontier descent is table-probe, 67 us/target, so the predicate row is uncharged). The exponent identification (3-collinear on a plane cubic, no o(B^2) algorithm known) survives as a naming result only.

**What a proof will require.** Theorem: for P_i in E(F_p)\{O}, v(P_1..P_4) linearly dependent iff P_1+..+P_4 = O (with multiplicity for repeats). Obligations: (i) L(4O) = span(1,x,y,x^2) by Riemann-Roch; (ii) hyperplane sections = effective divisors in |4O|; (iii) D ~ 4O iff sum = O (Silverman III.3.4); (iv) tangency/repeated points. All standard; hardest is the unprovable half — no unconditional 3SUM-type lower bound exists.

**Proof status.** provable-now

---

## Difference-Galois certificate for the stride walk (free-relation question, answered)

*id:* `rad-difference-algebra-models-rad-m52-1` · *judge:* 4 · *priority:* P2

**Next experiment.** Fix random A (log known), 400 random P. For k in {1,2,3,5,8,13,21,32}: rank of the 400x25 matrix x(P)^i x(P+kA)^j (i,j<=4) at 100/200/400 samples; predicted rank 16, nullity 9. Triples (x(P),x(P+kA),x(P+lA)) in the <=(2,2,2) box (27 monomials): predicted rank 12, nullity 15. Check x((pi-1)P)=x(O) on 1e4 points. ~10 min.

**Measurable gates.**
- nullity exactly 9 for all 8 k, rank stable from 200 samples
- triple nullity exactly 15 for all 8 index pairs
- x((pi-1)P)=x(O) on 1e4/1e4 points

**Kill.** Nullity above 9 (pairs) or 15 (triples) for any k reopens the angle; nullity exactly as predicted closes it (expected outcome).

**What a proof will require.** Statement: every definable relation among P, P+kA is a Boolean combination of cosets (one-basedness, Hrushovski-Pillay) - proven, applied. Rank counts h^0(E,O(4,4)|C)=16 and h^0(O(2,2,2)|C)=12 by Riemann-Roch - provable now. Hardest: turning 'no probe-free relation' into a complexity statement, which one-basedness does not deliver.

**Proof status.** provable-now for the rank predictions; provable-with-effort for the closure statement

---

## O-smooth scalars: class-group relations as an endomorphism source

*id:* `rad-imaginary-quadratic-deep-rad-m51-2` · *judge:* 3 · *priority:* P2

**Next experiment.** Premise damaged by own (d) and E1/E3: End acts on E(F_p)=O/(π−1) by scalars only. Timing-only re-aim: PARI decides End (Z[π] vs O_K via 3-isogeny volcano, E4 conductor 3); factor 10^3 principal ideals over split ℓ∈[5,50] (h_K=11596 from E3); time Vélu chains on 10^4 points vs affine double-and-add of k=a+b mod n.

**Measurable gates.**
- median Vélu chain < 1.5 µs and below measured double-and-add for 31-bit k
- ≥12 steps minimum confirmed (N(α) ≥ 2.4e8)
- chain output equals [k]P on all 10^4 points

**Kill.** median chain cost ≥ measured scalar-multiplication cost (floor 12 steps × 50 ns = 600 ns; realistic ≥2 µs with kernel-polynomial evaluation): O-smooth scalars give no new action, only a slower multiplier; close.

**What a proof will require.** Statement: for α=a+bπ∈End(E), α acts on E(F_p) as [a+b]; any isogeny chain realising (α) computes [a+b]. Obligations: π≡1 on E(F_p)=E[π−1] (E9 analogue, trivial); Vélu composition equals α (Deuring correspondence, standard); cost bound Σ log ℓ_i ≥ log N(α) (easy). Nothing hard; result is negative.

**Proof status.** provable-now

---

## Eichler–Shimura level search with the j-trace relation

*id:* `rad-modular-cover-transfer-rad-m51-1` · *judge:* 4 · *priority:* P2

**Next experiment.** Scan Cremona/LMFDB classes N<=5e5 (p does not divide N): pari ellap at p, log a_p=-3989 with minimal N and j mod p. E5 fixes E's own level at 188784 (g=34489), so only strictly smaller hits matter. Mechanism check: on X_0(11)=11a1 verify sum over j-fiber of x (degree-12 j-map) is constant in E(F_p) for 50 values c.

**Measurable gates.**
- >=1 hit with N<=300 (expected 0.01)
- hit's (N+1)*deg(phi) <= 1e6 mults
- X_0(11) fiber sums equal for all 50 c
- scan <=40 min, total hits 8-25 to 5e5 (Sato-Tate calibration)

**Kill.** No hit with N<=300 (expected), or any hit's relation cost (N+1)*deg(phi) > 1e6 mults; additionally kill if summands cannot be forced into the base, since a relation among N+1 unknown points adds N+1 unknowns and one equation.

**What a proof will require.** Statement: for phi: X_0(N)->E, j-fibers push forward to a constant (Abel; Pic^0(P^1)=0) - provable now. Obligations: (i) existence of a rational newform with a_p=-3989 at N<=300 (finite check, Sato-Tate heuristic); (ii) deg(phi) >= cN^{7/6} (Watkins); (iii) hardest: making fiber summands base elements - no mechanism known.

**Proof status.** provable-now for the relation identity; heuristic-plus-experiment-only for usefulness (expected kill)

---

## Membership as factorization: batched gcd against the pair-table locator polynomial

*id:* `rad-novel-field-representation-rad-m51-1` · *judge:* 3 · *priority:* P2

**Next experiment.** C, single core: dump the pipeline's T (|T|≈1.18e6); build F_T product tree and multipoint-evaluate at N=2^20 probe values via 3-prime radix-2 NTT (2013265921, 1811939329, 469762049) with CRT lift, since E7 confirms p−1 has no 2-power (no native NTT). Count every mulmod; report ns/point, tree-build ms, bit-identical agreement with hash lookup on 10^5 probes.

**Measurable gates.**
- ≤ 60 ns/point at N=2^20 (whole 0.92M-probe stream ≤ 55 ms, below the 67 ms descent)
- F_T product-tree build ≤ 40 ms
- membership output identical to hash lookup on 10^5 random probes

**Kill.** measured ns/point > 60 or tree build > 40 ms; predicted 1500–3000 ns/point (three length-2^21 NTTs per level, depth-20 tree), i.e. kill by ≥ 25×, with the 3-prime constant recorded.

**What a proof will require.** Statement: block membership by gcd costs Θ(N log²N) mulmod with constant c ≥ 3 over F_{2^31−1}, exceeding O(N) hashing for every N ≤ |T|. Obligations: (i) gcd test correctness — trivial; (ii) Borodin–Moenck upper bound — provable-now; (iii) lower bound beating hashing — hardware constant, measurement only. Hardest: any rigorous lower bound on the multipoint-evaluation constant.

**Proof status.** provable-now for (i),(ii); the negative is heuristic-plus-experiment-only

---

## Power-residue smoothness via the smooth unit group p−1

*id:* `rad-novel-smoothness-rad-m52-3` · *judge:* 3 · *priority:* P2

**Next experiment.** E7 fixes j=1390704497∉{0,1728}, gcd(n,p−1)=1, QR density 0.4995 (ℓ=2 null). Re-aimed since χ² over 49,981 classes on 85 hits is powerless: PARI/C Pohlig–Hellman L(x) mod ℓ∈{7,9,11,31,151,331}; 10^5 pairs (P,Q)⊂X, test independence of L(x(P+Q)) vs L(x(P))+L(x(Q)) mod ℓ (χ², df (ℓ−1)^2), plus uniformity on the 1,536 base points and 85 hits.

**Measurable gates.**
- every χ² p-value ≥ 1e-6 after Bonferroni (6 tests) → no multiplicative structure
- survival requires p < 1e-6 reproduced on an independent 10^5-pair resample
- L cost ≤ 1 µs per point

**Kill.** all χ² consistent with uniform/independent (p ≥ 1e-6 Bonferroni): no multiplicative structure in pair sums; density 1/ℓ gives ≈250 s per relation row, exponent-level loss; close.

**What a proof will require.** Theorem: for nontrivial χ of order ℓ|p−1 and fixed Q, |Σ_P χ(x(P+Q))| ≤ 4√p (Weil bound for x∘τ_Q on E), so L(x) is equidistributed and translation-independent up to O(p^{-1/2}). Obligations: x∘τ_Q is not an ℓ-th power (elementary, Aut=±1); Weil/Bombieri bound (standard). Nothing hard.

**Proof status.** provable-now

---

## Pencil-of-quadrics line representation (Clifford even algebra) as a replacement group representation

*id:* `rad-quaternion-higher-structure-rad-m51-2` · *judge:* 5 · *priority:* P2

**Next experiment.** Premise damaged: #E = n odd prime, so E(F_p)[2] = 0 and x^3-3x+21 is irreducible over F_p (confirm with polisirreducible); no F_p-rational Jacobi quartic, pencil singular members lie over F_{p^3}. Re-aim: embed E by |4O| as Q1 cap Q2 in P^3 over F_p, implement ruling composition in the Fp kernel, time 10^6 emits vs affine Weierstrass on one pinned core.

**Measurable gates.**
- ruling emit <= 0.9x Weierstrass emit ns over 10^6 emits (expect >= 1.3x)
- probe key stays one F_p element (4 bytes), i.e. ruling coordinate F_p-rational per point
- field ops per emit <= 12 mul-equivalents including batched inversion share

**Kill.** op count >= Weierstrass count, or key needs F_{p^3} (> 4 bytes). Confirmation that x^3-3x+21 has no F_p root makes the F_{p^3}-key outcome forced; kill immediately on that check.

**What a proof will require.** Theorem: for #E odd the discriminant quartic of the pencil has no F_p root, and no F_p-valued ruling coordinate with the stated bilinear probe exists; any isotropic-plane composition costs >= affine Weierstrass. Obligations: 2-torsion <-> singular pencil members (classical, provable now); op-count lower bound per representation (hardest, model dependent).

**Proof status.** provable-with-effort

---

## Fourier–Deligne dual-variety concentration of the summation hypersurface

*id:* `w3-homological-sheaf-2` · *judge:* 5 · *priority:* P2

**Next experiment.** Premise untouched by batch-1 but Parseval constrains it: Σ|Ŝ|² = p^{m+1}|V| ≈ p^{2m+1}, which generic a (|Ŝ|² ≈ p^m) alone exhaust, so the dual cannot carry ≥ 90% unless generic constants are small. Run the slice-FFT at p'=4093 (same equation; 4093 slices × 1.7·10^7-point 2D FFT ≈ 1.2 h) instead of 8191; mark V^∨ by gradients; histogram |Ŝ|² on/off V^∨ and per stratum.

**Measurable gates.**
- ρ = mean|Ŝ|²_dual / mean|Ŝ|²_random ≥ p' (weight jump of one)
- a stratum of V^∨ with ≤ p'^{m-1}/10 points carries ≥ 50% of total mass
- Parseval check Σ|Ŝ|² = p'^3·|V| to relative 10^-6

**Kill.** ρ < p'^{1/2}, or mass on V^∨ < 50% of total, or no stratum below p'^{m-1}/10 points carrying ≥ 50% ⇒ dual search no smaller than primal; closed.

**What a proof will require.** Theorem (Katz–Laumon): the Fourier–Deligne transform of the constant sheaf on V has generic weight ≤ m, jumping to ≤ m+1 only on V^∨; Parseval bounds total dual mass by O(1)·generic mass. Obligations: (1) weight bounds — citable; (2) Parseval obstruction — provable-now; (3) stratum masses need local monodromy of V_2^∨. Hardest: (3).

**Proof status.** provable-now

---

## T_ℓ-orbit factor base over the ring-class torsor

*id:* `w3-imaginary-quadratic-ii-2` · *judge:* 3 · *priority:* P2

**Next experiment.** Batch-1 corrects torsor size: h(Z[pi]) = 23192, h(O_K) = 11596 (not 6e4); End still undetermined. PARI/Sage <= 4 h: (i) factormod psi_3: 4 F_p-roots iff pi = -1 on E[3] iff End = O_K. (ii) l = 7, 11, 13 all split (D_K mod l = 2, 5, 9, all QR). Velu 16 crater curves, G_a = phi_a(G), x <= 1536 bases; count coincidences phi_{ba^-1}(P) in F_b; S_3/S_4 on 10^3 probes per curve; ns per isogeny evaluation.

**Measurable gates.**
- >= 10 cross-curve coincidences vs Poisson mean 120*1536^2/p = 0.13
- inter-curve 3-decomposition yield spread > 10% (noise ~1.5% at 10^3 probes)
- isogeny evaluation <= 2.2 us at l = 13

**Kill.** coincidences <= 2 and per-curve yields equal within 3%: the |A| curves are decoupled instances of equal cost, unknowns scale with |A|, no shared relations; lead closed.

**What a proof will require.** Theorem: a relation on E_a pulls back by phi_a-dual with log_E = N(a) log_{E_a} (CM action, provable-now); the union of per-curve systems is block-diagonal except for coincidence rows, expected |A|^2 B^2/p. Obligations: (i) CM pullback identity; (ii) block structure (linear algebra); (iii) Poisson coincidence count needs equidistribution of isogeny images of x-intervals: hardest, heuristic.

**Proof status.** provable-with-effort

---

## Talagrand-T₂ transport lower bound on relation-source alpha (exponent-level, structural; names which group representations can escape alpha = 1/2)

*id:* `w3-information-geometry-5` · *judge:* 4 · *priority:* P2

**Next experiment.** n' in {1e3,1e4,1e5,1e6}, r in {1,4,16,64}: spectral gap lambda by sparse power iteration, rho >= lambda(1-2/n')/log(n'-1), T2 bound; run the r-adding source from uniform starts into density B'/n', B'=sqrt(n'), 1e5 hits; r=1 stride is the non-mixing control (rho ~ 0). Log steps/hit, bound, ratio, lambda.

**Measurable gates.**
- ratio measured/bound <=3 and non-increasing in n'
- steps/hit depends on rho: r=1 control differs from r=64 by >=20%

**Kill.** Slack grows with n', or steps/hit = n'/B' (+-10%) for all r including the non-mixing r=1 stride - then the T2 bound is the coupon count restated and rho carries no information.

**What a proof will require.** Statement: word-metric-local sources need ops/relation >= (n/B)(1-o(1)). Obligations: (i) T2 from log-Sobolev (Otto-Villani) - proven; (ii) Fano entropy requirement per hit - needs a formal model of what a hit reveals; hardest: (ii), where the argument may collapse to the trivial coupon bound.

**Proof status.** heuristic-plus-experiment-only (components proven, the link to alpha>=1/2 is not)

---

## W₂-optimal quantizer factor base (replaces the factor base)

*id:* `w3-information-geometry-6` · *judge:* 3 · *priority:* P2

**Next experiment.** Premise damaged: E8 (span{x(P)} dimension 1) shows x-structure does not transfer to logs, and the decomposition metric lives in Z/n. Re-aim as direct test, Sage ~10 min: four bases B=1536 (x-interval; Lloyd under |x-x'|: AP step p/B, 20 iters on 10^6 samples; random x-set; log-Sidon upper bound). Per base: exact signed 3-decomposable fraction via log-triple bitmap, M4, 10^5 targets through S_4 solver, ns/probe.

**Measurable gates.**
- >= 15% relative gain in 3-decomposable fraction over x-interval (Poisson baseline 1-exp(-1.124) = 0.675, noise 0.005 at 10^5 targets)
- membership probe <= 20 ns
- quantizer has >= 2 components (not one interval)

**Kill.** quantizer within 5% of interval (expected: all x-structured bases 0.675 +- 0.005 since logs are generic) or degenerates to one interval; only the unrealisable log-Sidon bound beats Poisson; lead closed.

**What a proof will require.** Claim: W2-optimal F under decomposition cost maximises |F+F+F| measure. Obligations: (i) Voronoi cost equals group sumset radius (provable-now); (ii) optimum in Z/n is Sidon-like, requires control of logs; (iii) x-structured sets have Poisson sumset statistics: hardest, equidistribution of logs, no tool; Freiman gives only existence of GAP in logs.

**Proof status.** heuristic-plus-experiment-only

---

## Fredholm determinant / Ihara-type zeta of the factor-base Cayley graph as a relation-yield predictor

*id:* `w3-operator-spectral-4` · *judge:* 2 · *priority:* P2

**Next experiment.** Premise reduced by own dev row: sum_T r_m(T) = B^m exactly, and sum_a lambda_a^(2m) ~ B^(2m) + n (2m-1)!! B^m by pairing combinatorics (F = -F), so zeta_F predicts the variance with no spectral input; typical targets T outside F have variance/mean ~ m!. 2-h run: from the lead-4 sample predict mean and variance for m in {3,4}, B in {512,1024,1536,2048}; measure with S_3/S_4 on 10^4 probes; compare with the closed-form pairing prediction and charged-time B*.

**Measurable gates.**
- spectral prediction differs from closed-form pairing prediction by >= 3% at some (B,m)
- measured variance/mean at typical T differs from m! by >= 3%
- predicted B* differs from 1536 by > 10%

**Kill.** Spectral, closed-form pairing and measured variance/mean all agree within 3% (ratio ~ m! at typical T; (2m-1)!! only after including T in F or T = 0) or B* within 10% of 1536: zeta_F is the Poisson-plus-pairings heuristic in disguise; close.

**What a proof will require.** Theorem: sum_T r_m(T) = B^m; sum_T r_m(T)^2 = #{P_1+...+P_m = Q_1+...+Q_m} = m! B^m + (degenerate terms supported on T in F or T = 0) + B^(2m)/n (1 + eps), |eps| <= (lambda_*/B)^(2m-2)... Obligations: identities (trivial); degenerate count by inclusion-exclusion (provable-now); eps small needs a lambda_* bound below B (hardest; heuristic, since proven bounds give sqrt(p) log p).

**Proof status.** heuristic-plus-experiment-only

---

## Haile–Tesser Clifford–Azumaya ideal-class representation of E(F_p)

*id:* `w3-quaternion-ii-3` · *judge:* 5 · *priority:* P2

**Next experiment.** Premise untouched by batch-1 (E5/E7: no 2-torsion, so the only 2-cover with points is E itself; take f from moving an F_p-point P₀ to infinity). Build f, implement C_f with Haile's 4 generators over F_p[x]/(f), map 200 test points to rank-2 modules, verify tensor = addition. Sample 10^8 (not 10^5: null density ≈ 7·10^-7) random points, Cantor–Zassenhaus the norm polynomial, record split type and roots in the 1536-set. 8 h code, 1 h run.

**Measurable gates.**
- 200/200 tensor product = point addition
- at 10^8 samples, density of norm polynomials with a root in the 1536-set ≥ 2·(B/p)·(1024/1536) ≈ 9.5·10^-7 (≥ 95 hits)
- split-type distribution matches random-quartic Chebotarev proportions (1/24 fully split) within 3σ

**Kill.** Any dictionary failure on a test vector, or ≤ 103 hits at 10^8 samples (≤ 1.2·B/p) ⇒ old x-probe in disguise.

**What a proof will require.** Theorem: Haile–Tesser equivalence rank-2 C_f-modules ↔ E(F_p), tensor ↔ addition (citable, provable-now). Neutrality: the norm-root predicate is algebraic of bounded degree in P, so the Lead-2 Weil argument gives density (1+O(p^{-1/2}))·null. Obligations: explicit module↔point map; absolute irreducibility of the incidence variety; Deligne bound. Hardest: irreducibility.

**Proof status.** provable-with-effort

---

## Brandt-module theta-series relation sieve over the isogeny class

*id:* `w3-quaternion-ii-5` · *judge:* 5 · *priority:* P2

**Next experiment.** Same batch-1 damage as Lead 3 (class-number inconsistency; exponent 11596∤n-1 so the Cl-FFT needs F_{n^k} or complex arithmetic). Re-aim: before any build, spot-check the convolution identity on H=⟨[l]⟩ of order 892 (=4·223 | 11596): enumerate H-curves by Vélu chains, build 892 theta vectors (x<1536), brute-force pair-sieve counts for 10^3 random (a,b,ℓ), compare with convolution coefficients. 2 h.

**Measurable gates.**
- convolution coefficient = brute-force relation count on 1000/1000 triples
- nonzero relations across H ≥ 0.5·892·(relations per single curve)
- H setup ≤ 892·1536·400 ns ≈ 0.55 s; amortised setup + online ≤ 60 ms/target

**Kill.** Any mismatch on the 10^3 spot check (expected: the count depends on (a,b), not on a^{-1}b, so the identity is false), or amortised cost ≥ 100 ms/target.

**What a proof will require.** Theorem: relation count between E_a and E_b depends only on a^{-1}b and T_l acts on theta vectors as convolution. Obligations: (1) define Θ_a so coefficients are counts (provable-now); (2) Hecke action commutes with the small-x truncation — false in general since x<1536 is not isogeny-invariant. Hardest and likely false: (2).

**Proof status.** heuristic-plus-experiment-only

---

## Ramified-prime embedding spectrum for the avatar choice

*id:* `w3-quaternion-ii-6` · *judge:* 3 · *priority:* P2

**Next experiment.** Premise damaged by E4: D_K ≡ 1 mod 3, so 3 splits in K (conductor prime of Z[π], not ramified) — q=3 excluded; 952669163 = 773·1232431, so q=773 is the smallest ramified prime. ≤ 1 day Sage/PARI: B_{773,∞}, Eichler level 3 (dim ≈ 258), Hijikata local numbers at 3 and 773, Eichler sum vs h(Z[π])=23192, brute-force embeddings, Brandt B(2),B(5),B(7) mod n, eigenline multiplicity.

**Measurable gates.**
- Eichler sum Σ_O m(Z[π],O)/|O^*| equals 23192 × explicit unit factor exactly
- local embedding number at 773 equals 1
- embedding vector lies in a 1-dimensional Hecke eigenspace mod n
- Brandt build plus eigenline ≤ 60 s

**Kill.** eigenspace multiplicity > 1 mod n, or embedding vector only Eisenstein; or Eichler sum ≠ 23192·c (Hijikata factor at the conductor prime 3 breaks the 'forced line' claim).

**What a proof will require.** Statement: for q=773 ramified in K, Σ_O m(Z[π],O) = h(Z[π]) and the embedding vector spans a unique mod-n Hecke eigenline. Obligations: (i) Eichler trace formula with Hijikata factors at 3 (non-maximal, split) and 773 — provable-now; (ii) multiplicity one mod n — nonvanishing of a weight-2 form mod n, provable-with-effort; (iii) any descent-cost consequence — heuristic. Hardest: (iii), the mechanism itself.

**Proof status.** provable-now for (i); cost claim heuristic-plus-experiment-only

---

## Katz–Sarnak monodromy of the completed-sum sheaf

*id:* `w3-rh-ii-2` · *judge:* 3 · *priority:* P2

**Next experiment.** Premise flaw: Var_j |1_F-hat(j)|^2 equals B by Parseval for every X, so the stated gate is vacuous. Re-aim: tabulate x(P), log P over E(F_p) once (E7 table); for 3 characters j and 600 random a compute K_j(a) (4 s each); test angle equidistribution; predict the fourth moment sum_j |1_F-hat(j)|^4 = n*E(F) (additive energy) for X in {2^12,2^16,2^20} under a-independence and compare with exact E(F).

**Measurable gates.**
- normalized traces K_j(a)/sqrt(p) fit SU(2) or USp(4) trace law, KS p-value > 0.05 on 600 samples
- sorted-angle nearest-neighbour spacing shows level repulsion (non-Poisson) at 600 samples
- predicted versus exact additive energy E(F) within 10% at all three X

**Kill.** Traces take at most 20 distinct values (finite monodromy), or spacing is Poisson, or predicted E(F) deviates over 25% at any X: no analytic prediction exists.

**What a proof will require.** Theorem: for fixed nonzero j, a maps to K_j(a) is the trace of a lisse sheaf (Fourier transform of x_* L_{psi_j}) with big geometric monodromy; Katz FT theory plus Deligne give equidistribution (provable-with-effort). Passing from a-equidistribution to the law of the weighted sum 1_F-hat(j) needs joint moments across a; no theorem, hardest.

**Proof status.** heuristic-plus-experiment-only

---

## Beurling–Selberg weighted base with a Weil-certified coverage threshold

*id:* `w3-rh-ii-6` · *judge:* 2 · *priority:* P2

**Next experiment.** Certificate half is dead by arithmetic (B = 1536 << p^(3/4) ~ 10^7). Constant-factor half, 30 min: X = 1536, minorants w_K for K in {4,16,64}; with the lead-4 sampler compute sup_j |w_F^(j)| and sup_j |1_F^(j)| over 10^4 random j, plus sum w, sum w^2; count fraction of 10^4 targets with r_4 >= 1 sharp vs weighted. Compare sup ratio to sqrt(sum w^2 / B).

**Measurable gates.**
- sup_w / sup_sharp <= 0.80
- sup_w / sup_sharp <= 0.9 * sqrt(sum w^2 / B) (drop beyond pure variance scaling = genuine edge-tail removal)
- weighted r_4 >= 1 fraction >= sharp fraction (minorant has sum w < B, predicted to fall)

**Kill.** sup_w / sup_sharp >= 0.9 * sqrt(sum w^2 / B) at every K (logs of x-interval points carry no edge structure to smooth) or weighted r_4 >= 1 fraction below sharp. Both expected; close as certificate and as device.

**What a proof will require.** Theorem: w_F^(j) = sum_P w(x_P) chi_j(P) satisfies |w_F^(j)| << ||w||_BV sqrt(p) log p (Kohel-Shparlinski completing argument, provable-now), and under equidistribution of logs of x-interval points is asymptotically N(0, sum w^2), so sup ~ sqrt(2 sum w^2 ln n) (hardest; no tool, heuristic). Vacuity of the certificate for B < p^(3/4): trivial arithmetic.

**Proof status.** heuristic-plus-experiment-only

---

## Ray-class-field transfer of E(F_p) ≅ Ẽ[π−1] to a supersingular, pairing-friendly reduction

*id:* `rad-imaginary-quadratic-deep-rad-m52-2` · *judge:* 5 · *priority:* P1

**Next experiment.** E1 already verified the M31 count: |Cl_I(O_K)| = h_K (n-1)/2 with h_K = 11596, gcd with n = 1 (lead's h(n-1)/2 stated for Z[pi]; conductor 3 explains the factor). Finish the E9 analogue in PARI: bnrinit(bnf, (pi-1), 1), bnrisprincipal of P = (pi) trivial, primes of K_I above P counted, Galois action transitive.

**Measurable gates.**
- |Cl_I| = h_K (n-1)/2 = 2283 exactly for D_K = -43, n = 4567
- Frobenius class of (pi) in Cl_I trivial, since pi = 1 mod I
- number of primes of K_I above P = 2283 with simply transitive Galois action

**Kill.** Gate holds: transfers form a torsor under (O/I)^*/{+-1} of size (n-1)/2; choosing one is the DLP; writing K_I explicitly costs >= h_K (n-1) = 1.2e13 ring operations. Closed.

**What a proof will require.** Theorem: Gal(K_I/H) = (O/I)^*/O^* acts simply transitively on O-module isomorphisms E~[I] -> E(F_p) and on primes of K_I above P; (pi) is trivial in Cl_I. Obligations: Lenstra E(F_p) = O/(pi-1); ray class field theory; non-maximal order handled via O_K and conductor 3 (E4). Hardest: none, all standard.

**Proof status.** provable-now

---

## Modular-level "witness recovery" through Hecke-fiber rationality (the only survivable sub-route of #1)

*id:* `rad-modular-cover-transfer-rad-m51-4` · *judge:* 3 · *priority:* P1

**Next experiment.** Conditional premise undercut: E5 killed the Q-lift (conductor 188784, rank 0) and no N≤300 hit exists. Unconditional calibration only: PARI polmodular N∈{101,211,293} mod p; sample 10^4 c, time gcd(Φ_N(c,Y), Y^p−Y); count c with F_p-roots (expect ≈1/2, not 2/N: two roots when disc_c is a square mod N); time one φ-fiber inversion.

**Measurable gates.**
- root-test ≈ 50 µs at N≈300 (measured)
- fraction of c with rational fiber reported ±0.01
- estimated per-target cost ≤ 67 µs to survive (prediction ≥ 12 s)

**Kill.** per-target cost (root test × targets × fiber inversion) > 67 µs, expected margin ≥10^5; with parent lead dead by E5, close.

**What a proof will require.** Lemma: E_c has an F_p-rational cyclic N-subgroup (N prime) iff x^2−t_c x+p has a root mod N: Frobenius eigenvalues on E_c[N], provable-now. Cost theorem: witness recovery needs ≥ #roots × fiber degree (≈N^{7/6}) evaluations; the lower bound on fiber inversion is heuristic (hardest).

**Proof status.** provable-now

---

## Hecke-eigen rows through the modular parametrization φ: X_0(N) → E

*id:* `rad-modular-cover-transfer-rad-m52-1` · *judge:* 4 · *priority:* P1

**Next experiment.** Premise killed by E5: N=188784=2^4*3^3*19*23. Record exactly: mu=414720, nu_2=nu_3=0 (4|N, 9|N), nu_inf=144, g(X_0(N))=34489. Run ellmoddegree with a 30-min cap, else log the lower bound m_E >= N^{7/6}/c ~ 1e6; ellap for l=5,7,11; qfbclassno(-8574022467). Closure row only.

**Measurable gates.**
- g computed = 34489 versus gate g<=12
- m_E >= 1e5 versus gate 850
- V = h(Z[pi]) = 23192 > 3072

**Kill.** g=34489 > 12 already kills; m_E > 850 confirms. Close as priced.

**What a proof will require.** Statement: phi_* T_l = a_l phi_* on J_0(N) (Eichler-Shimura) - proven. Cost obligations: genus formula (elementary), modular-degree lower bound (Watkins, proven), Jacobian-arithmetic cost g^{2+} (heuristic). Hardest: none remaining; the kill rests on the genus formula alone.

**Proof status.** provable-now (kill)

---

## Jacquet–Langlands/Shimura-curve parametrization with quaternionic Hecke orbits

*id:* `rad-modular-cover-transfer-rad-m52-2` · *judge:* 4 · *priority:* P1

**Next experiment.** Premise damaged by E5: N=188784 gives M=N/437=432=2^4*3^3, psi(432)=864, e_2=e_3=0 (4|M, 9|M), so g(X^437_0(432)) = 1 + 396*864/12 = 28513. Optional <=2h: alginit for B_437, verify algramifiedplaces={19,23}, build O(437,432), count optimal embeddings of O_K (h=11596) in one T_5 orbit. Closure row.

**Measurable gates.**
- g_D = 28513 versus gate <=12
- V_D = h(O_c) in {11596, 23192} > 3072
- ramified places exactly {19,23}

**Kill.** g_D = 28513 > 12 kills; no evaluable model exists. Close.

**What a proof will require.** Statement: Jacquet-Langlands/Ribet give X^D_0(M)->E with D=437, M=432 - proven. Shimura-curve genus formula - proven. CM-point orbits computable by Brandt/ideal arithmetic - standard. Hardest: none; the kill is the genus number.

**Proof status.** provable-now (kill)

---

## Zech/index coordinates: F_p^* ≅ Z/2×Z/9×Z/7×Z/11×Z/31×Z/151×Z/331 as the key space

*id:* `rad-novel-field-representation-rad-m51-2` · *judge:* 3 · *priority:* P1

**Next experiment.** Batch-1 left this untouched, but counting kills it: ≈268 base x-values give |T_idx|≈7.2e4, hit rate ≈|T_idx|/n≈1/30000, 33× under gate. Record-the-kill run (≤ 1 h, pari/gp + C): enumerate 536 roots of x^ℓ=1, keep x with x³−3x+21 square, build signed pair table, probe 10^7 random points, log hit rate and rank growth.

**Measurable gates.**
- descent hit rate ≥ 1/900 per probe on 32 targets
- rank 268 reached at ≤ 72704 pair trials
- measured hit rate within 2σ of |T_idx|/n (sanity: no hidden coupling to the group law)

**Kill.** hit rate < 1/900 (prediction ≈ 1/30000); measured rate agreeing with |T_idx|/n within 2σ certifies μ_ℓ-structure is invisible to E's law, the multiplicative twin of the E8 kill (x-span dimension 1).

**What a proof will require.** Statement: for a walk uniform on E(F_p), per-probe hit probability is exactly |x(T)|/p, so any base of ≤ 536 x-values yields ≤ 1.4·10^5/p ≈ 2^{-14} hits/probe. Obligations: (i) exact count of E ∩ x^{-1}(∪μ_ℓ) — finite enumeration; (ii) walk uniformity — standard random-walk heuristic. Hardest: none; the bound is counting.

**Proof status.** provable-now (counting); walk uniformity heuristic

---

## Code-defined terminal base with rotation-invariant witness recovery

*id:* `rad-novel-field-representation-rad-m52-2` · *judge:* 3 · *priority:* P1

**Next experiment.** Counting kills it before running: E[distinct hits] = 2^k(1−(1−2^{-k})^{1024}) ≥ 1020 for k ≥ 16; ≤ 60 distinct hits forces 2^k ≲ 64, hence ≈ 2^25-step walks. Record-the-kill (20 min): 1024 descents on the existing kernel at k=21,16 (cyclic dims) with syndrome probe; log steps, distinct hits, probe ns, row ms.

**Measurable gates.**
- distinct hits ≤ 60 at some k with syndrome-probe row < 63 ms
- hit coincidence rate ≥ 94%
- syndrome probe ≤ 0.5 ns vs 4.24 ns hash (the only possible saving)

**Kill.** distinct hits > 60 at every k (prediction 1020–1024) or row ≥ 63 ms; both predicted, closing non-algebraic terminal bases on this pipeline.

**What a proof will require.** Statement: two-tier cost ≥ 1024·(p/2^k)·t_step + D·t_res with D ≥ 1024 − 1024²/2^{k+1}; its minimum over k exceeds 67 ms. Obligations: (i) birthday bound on distinct hits — provable-now; (ii) bit rotation is not an automorphism of E, so no log sharing — trivial; (iii) step count from hit density — standard. Hardest: none.

**Proof status.** provable-now

---

## Mersenne–cyclotomic representation of F_p: shift-orbit smoothness

*id:* `rad-novel-smoothness-rad-m51-2` · *judge:* 5 · *priority:* P1

**Next experiment.** Premise already damaged by E6 (cyclotomic lifts less smooth) and by the E -> E_j isomorphism argument. Run the 1 h confirmation kill in C/PARI: 10^4 pairs (R,S) with x(R) = 2^j x(S), j in 1..30, logs known by rG/sG sampling; histogram log R - c*log S mod n over c in [-2^12, 2^12] in 2^10 bins.

**Measurable gates.**
- no c with any bin excess >= 5 sigma over uniform (expected 9.8 per bin)
- chi-square p-value > 0.01 for every j class
- fraction of 2^j x(S) landing on E within 0.4995 +/- 0.015 (E7 QR density)

**Kill.** all c give |excess| < 5 sigma; together with E6 this closes the Mersenne-cyclotomic representation for p = 2^31-1.

**What a proof will require.** Theorem: for j not 0 mod 31 and |c| <= 2^12, #{(R,S): x(R) = 2^j x(S), R - cS = T} <= (C_j . Gamma_c) = O(c^2) for every T, so no T concentrates. Obligations: C_j is a correspondence curve on E x E; intersection number from Neron-Severi; counting. Hardest: exact degree and irreducibility of C_j.

**Proof status.** provable-now

---

## Ideal smoothness in the CM order Z[π] and in Z[ζ₃₁]

*id:* `rad-novel-smoothness-rad-m51-3` · *judge:* 5 · *priority:* P1

**Next experiment.** Premise further damaged by E3/E7: gcd(n, p-1) = 1 and Cl(Z[pi]) exponent 11596 coprime to n, so ideal relations live in groups with no Z/n quotient. Run the 2 h ledger pricing only: LLL-reduce (pi) = <p, pi - lambda_0>, record lambda_1, lambda_2; Babai-lift 10^5 random x, histogram N(alpha) bits and B-smooth fraction; time trial division.

**Measurable gates.**
- lambda_1 in [10^6, 10^8] (predict ~10^7), median norm 45-49 bits
- B-smooth fraction >= 2e-3 (Dickman prediction 5e-3)
- test cost <= 10 us per lift

**Kill.** Already killed by theorem: no homomorphism E(F_p) -> F_p^*, Cl(Z[pi]), Cl(O_K) or F_{p^k}^* below the embedding degree. Gate failures only lower ledger density; no gate can reopen.

**What a proof will require.** Theorem: Hom(E(F_p), G) = 0 for G in {F_p^*, Cl(Z[pi]), Cl(O_K), F_{p^k}^* for k < ord_n(p)}. Obligations: order coprimality (E3, E7 data, elementary); embedding degree k = ord_n(p) computed in PARI; smoothness density by Dickman (heuristic, ledger only). Hardest: none; the witness obstruction is elementary group theory.

**Proof status.** provable-now

---

## QM-unit (Fuchsian) walk on E×E — the one non-commutative action that reaches points

*id:* `rad-quaternion-higher-structure-rad-m52-1` · *judge:* 2 · *priority:* P1

**Next experiment.** Own (b) already bounds gain 1.73x against cost 4.6x; batch-1 adds nothing to rescue it. Re-aim to a 1-hour C microbenchmark only: one SL2(Z/n) step (entries |.|<=8, batched inverse) on 10^6 random point pairs, log ns/step. Document admissible B: discriminant 6 (2 inert since D = 5 mod 8; 3 ramified per E4). No walk run.

**Measurable gates.**
- ns/step < 150 (else 15,800-trial gate unreachable even at rank-per-hit 1.0)
- trials-to-rank-49 <= 15,800 requires hit probability >= 3.1e-3 per probe versus measured 85/72,704 = 1.17e-3

**Kill.** Rank-per-hit <= 1.0 is forced, so trials >= 49/(85/72,704) ~ 41,900 > 15,800: killed by arithmetic now; the microbenchmark (expected >= 300 ns/step) only records the measured negative and closes non-commutative actions on E^m.

**What a proof will require.** Theorem: for any walk whose step is a public affine map on E(F_p)^m, the per-probe hit event depends only on the probe distribution and B, so expected trials-to-rank-r >= r/p_hit. Obligations: step bijective mod n (det nonzero, trivial); probe equidistribution under the Fuchsian walk (Markov mixing / spectral gap, hardest); rank <= hits (linear algebra).

**Proof status.** provable-now

---

## Deuring shadow: supersingular image of the canonical lift at an auxiliary prime q

*id:* `rad-quaternion-higher-structure-rad-m52-2` · *judge:* 5 · *priority:* P1

**Next experiment.** Using E4 (conductor 3, 3 splits in K so h_K = 11596, h(Z[pi]) = 23192): identify End(E) by counting F_p-roots of Phi_3(j(E), X) (4 roots: O_K surface; 1 root: Z[pi] floor); find least prime q = -1 mod n with kronecker(D, q) = -1; compute the Eichler embedding number. Skip H_D (degree 23192, exceeds one day); replace by the torsor argument below.

**Measurable gates.**
- End(E) determined: Phi_3 root count exactly 1 or 4
- least inert q = -1 mod n found with q < 2^35 and embedding number > 0
- any map E(F_p) -> E_q[n] eigenline costing <= 10^6 ops, verified by log comparison on 16 targets (expected none)

**Kill.** Only maps factor through lifting to E~(H_D), priced FAIL by xedni; the O-module isomorphisms E(F_p) -> eigenline form an (O/(pi-1))^* torsor of size n-1, so choosing one is the DLP. Deuring correspondence certified curve-level only.

**What a proof will require.** Theorem: E(F_p) and the pi -> 1 eigenline of E_q[n] are both isomorphic to O/(pi-1) as O-modules; Hom_O between them is (O/(pi-1))^* union {0}, no canonical element, and Hom(E, E_q) = 0 across characteristics. Obligations: Lenstra structure theorem; Deuring reduction; module classification. Hardest: none beyond bookkeeping.

**Proof status.** provable-now

---

## Auxiliary-prime Tate circle (quantitative height kill)

*id:* `rad-tropical-nonarchimedean-rad-m51-2` · *judge:* 5 · *priority:* P1

**Next experiment.** Premise damaged by E5: E/Q has rank 0, trivial torsion. Re-aim as kill: for k in [1,200], E_k: y^2 = x^3 - 3x + (21 + kp); ellglobalred at l = 2, 3; keep split multiplicative (v_l(c4) = 0, -c6 square in Q_l); ellrank 2-descent bound; on the 5 largest v_l(q) curves enumerate points of naive height <= 10^8, reduce mod p, count hits in the 1024-target x-set.

**Measurable gates.**
- max rank bound over 200 curves >= 12 (expected <= 4)
- >= 1 collision mod p with the 1024 targets (expected 0; chance about #points * 1024 / p)
- v_l(q) >= 8 on kept curves

**Kill.** max rank bound < 12 or zero collisions on all kept curves; both expected. Closes the tropical Tate-circle invariant for the same lift-density reason as xedni.

**What a proof will require.** Theorem: #{P in E~(Q): h^(P) <= H} ~ c H^{r/2} (Neron), so covering p residues needs H >~ p^{2/r}, exceeding 2^31 operations for r <= 11. Obligations: Neron counting (provable now); per-curve rank bounds (2-descent); family-wide rank bound only heuristic (Bhargava-Shankar average). Hardest: unconditional rank bound over all lifts.

**Proof status.** heuristic-plus-experiment-only

---

## Cl(O)-Fourier correlation of the torsor orbit of a point

*id:* `w3-imaginary-quadratic-ii-4` · *judge:* 5 · *priority:* P1

**Next experiment.** Batch-1: Cl=[11596,2], E1/E2 close all class-group routes; the orbit statistic survives only as a generic-walk variant. Use H=⟨[l]⟩ of order 223 or 892 (smallest split l generating it), isogeny chains via Φ_l. For 64 known (P,kP): orbits F_P, F_{kP} over H as real vectors, complex FFT, S(k')=⟨F̂_{k'P},F̂_{kP}⟩ for true k and 63 wrong k'; record rank of true k. 2 h.

**Measurable gates.**
- true k ranks first in ≥ 10 of 64 trials (binomial null 1 ± 1)
- mean z-score of S(k) against the 63 wrong values ≥ 3
- orbit cost ≤ 20 ms/point at |H| = 892

**Kill.** True k ranks first in ≤ 4 of 64 trials and mean z < 1 ⇒ orbit coordinates are fresh encodings; generic Ω(√n) applies; closed.

**What a proof will require.** Theorem: for fixed a, x(φ_a(P)) and x(kφ_a(P)) are asymptotically uncorrelated uniformly in k. Obligations: (1) orbits well defined, scalars commute with φ_a (provable-now); (2) correlation bound on Σ_Q e(αx(Q)+βx(kQ)) — Weil gives (k+1)√p, vacuous for k ≈ n; no tool for large k. Hardest: (2), equivalent to a DLP-hardness statement.

**Proof status.** heuristic-plus-experiment-only

---

## Gross–Lucianovic ternary-form membership probe

*id:* `w3-quaternion-ii-4` · *judge:* 2 · *priority:* P1

**Next experiment.** Premise fails by arithmetic: a random probe x in F_p gives m(x) ~ 2^31 and a positive ternary form has r(m) ~ sqrt(m) ~ 4e4 representations, so Fincke-Pohst enumerates thousands of candidates, not <= 8; the x-interval base is a 1 ns compare. Run only: tabulate r(m), m <= 10^6, for the Hurwitz trace-zero form (PARI qfrep), fit c*sqrt(m), time Fincke-Pohst at 10^4 random m ~ 2^30.

**Measurable gates.**
- candidates/probe <= 8 at m ~ 2^30 (predicted ~ 10^4)
- ns/probe <= 5 ns (interval-compare incumbent)
- 1536 values with r(m) = 24 found with m <= 10^6

**Kill.** Measured candidates/probe at m ~ 2^30 >= 100 or ns/probe >= 5 ns kills; both follow from r(m) ~ sqrt(m), so the run converts the Siegel-formula bound into a measured negative and closes lattice-membership probes.

**What a proof will require.** Theorem: for a positive-definite integral ternary form T, r_T(m) = c_T sqrt(m) L(1,chi) + O(m^(1/2-delta)) on admissible m (Siegel-Weil mass formula; Duke-Schulze-Pillot error), hence any enumeration-based membership test costs Omega(m^(1/2-delta)) per random probe. Obligations: mass formula (classical); lower bound on the genus L-factor (Iwaniec/Duke, hardest); enumeration lower bound (trivial).

**Proof status.** provable-now

---

## Z/p²-torsion-section packed second chart

*id:* `w3-smoothness-iii-1` · *judge:* 4 · *priority:* P1

**Next experiment.** Premise damaged by counting: {D in J} holds ~|J|=B/2 points and {x in I} ~|I|, so S has ~B points and hit density B/n - identical to an x-chart with |I|=B. Run: (i) s homomorphism on 1e4 pairs; (ii) mod-p^2 vs mod-p add microbench 1e7 reps; (iii) 1e6 walk points: hits for x in I (|I|=B), for S, and for a hash-subset control of density B/n.

**Measurable gates.**
- s(P)+s(Q)=s(P+Q) 1e4/1e4
- add-ratio <=1.6
- hits(S)/hits(x-chart,|I|=B) >=1.85 (expected ~1.0)
- chi-square of D on 64 bins p>0.01

**Kill.** hits(S)/hits(x-chart with |I|=B) within [0.9,1.1] - expected - kills: no density gain at equal unknown count; or add-ratio >1.6.

**What a proof will require.** Statement: for any base F subset E(F_p) and a mixed walk, hit rate = |F|/n independent of the chart defining F. Obligations: (i) s is a well-defined homomorphism (formal group, gcd(p,n)=1) - provable now; (ii) |{D in J}| ~ |J| (equidistribution of D) - provable with effort; hardest: none, the kill is elementary.

**Proof status.** provable-now (kill)
