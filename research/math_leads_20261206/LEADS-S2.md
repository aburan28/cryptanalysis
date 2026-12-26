# math_leads — SAT/SMT second passage (2026-12-07 20:52 UTC, mythos)

24 leads across the two operator-requested directions (SAT/SMT second
passage; principled hyperparameter search for the summation-polynomial
index calculus), judged on mythos-5-1 under the reward-crazy/
penalize-same-old rubric: 4 strict keeps. The hyperparameter-search
angle was killed whole (12/12: generic parameter sweeps, engineering);
the surviving mechanisms are solver-structural. Proposals only
[pcc:unverified]; no speed claim.

---

## Hamming-ball factor base with native cardinality constraints (replaces factor base and membership probe)

*id:* `s2-sat-smt-ii-m52-4` - *angle:* `s2-sat-smt-ii-m52` - *judge:* 5 (novelty 3, crazy 1, same_old 0, solid 1)

(a) Replace the interval base {x < B} with {wt(x) ≤ 3}: |base| = C(31,3)+C(31,2)+32 = 4992, κ = 9.8. Membership becomes a cardinality constraint (totalizer, ~100 clauses per x_i) that CDCL propagates at every decision, and low-weight operands collapse the 31×31 partial-product arrays to ≤3 nonzero rows per factor in the first addition, strongly pruning. Elimination size grows to 4992 but stays trivial.

(b) Instance: three cardinality totalizers (~300 clauses) replace unit-clause bit fixing; x-dependent products shrink from 31×12 to 31×(3 selected bits), ~40% fewer clauses on the first addition; second addition unchanged. Relations needed 4992 at P_sat ≈ 1.

(c) Kissat, 100 R each for interval base at B=4096 (κ=5.3) and Hamming base (κ=9.8); compare median solve time **at matched κ** by also running Hamming wt ≤ 2 ∪ interval padding. Gate: Hamming base median ≤ 0.3× interval base at matched κ.

(d) Kill if matched-κ times are within 2×: weight structure gives the solver nothing beyond solution density, and the density-killed multiplicative base already told us density alone is not a lever.

**Experiment.** Enumerate F_H = {x: wt(x)<=3, x on curve} (~2500 points of 4992 candidates). Three Kissat runs, 100 random R each, 120 s cap: interval B=4096 (kappa 5.3), Hamming wt<=3 (kappa 9.8), control wt<=2 plus interval padding to kappa 9.8. Totalizer membership; record median time, propagations, clause counts.
**Gates.** Hamming median solve time <= 0.3x interval median at matched kappa (vs the padded control) | first-addition clause count reduced >= 35% versus interval encoding | exhaustive 3-sum check: decomposition rate within 20% of |F_H|^3/6n | success rate >= 90% within cap
**Kill.** matched-kappa medians within 2x: weight structure gives the solver nothing beyond solution density, and density alone was already shown not to be a lever.
**Proof requirements.** Statement: #decompositions with x_i in the Hamming ball equals |F_H|^3/6n(1+o(1)). Obligations: equidistribution of x(E(F_p)) over sparse integers (exponential sums over low-weight sets; hardest, no clean tool), partial-product collapse to <=3 rows (provable now, combinatorial). Speedup has only a measurement.
**Proof status.** heuristic-plus-experiment-only

---

## Word-level propagation-based local search with Mersenne-native reduction (replaces the relation walk in the oversaturated regime)

*id:* `s2-sat-smt-ii-m52-5` - *angle:* `s2-sat-smt-ii-m52` - *judge:* 4 (novelty 2, crazy 1, same_old 0, solid 1)

(a) Bitwuzla's `--prop`/SLS engine does not bit-blast; it moves single 31-bit words by inverse-propagating target values through bvmul/bvadd. Mersenne reduction is `(z & (2³¹−1)) + (z >> 31)` — two native ops with trivial inverse propagation. In the κ ≫ 1 regime (lead 2), solution density per 33-bit assignment is κ/2³³, but propagation moves are directed, so the relevant quantity is moves-to-solution, which only measurement gives.

(b) Formula: 6 bv31 variables, ~12 bvmul, ~25 bvadd, 3 bvult. Move cost ≈ 200 ns. Break-even against the 12 ms hash probe: ≤ 6×10⁴ moves per solved R at κ≈5; against 4-sum meet-in-middle (~100 ms/R) ≤ 5×10⁵ moves.

(c) Bitwuzla `--prop`, 200 R at B=4096 (κ=5.3) and 4-sum at B=1536 (κ₄ = B⁴/24n ≈ 110), 60 s cap. Measure moves-to-solution and success rate. Gate: 4-sum median ≤ 5×10⁵ moves with ≥80% success.

(d) Kill if success rate < 20% or moves exceed 10⁷ on the 4-sum: propagation is lost in the modular landscape and the walk stays with the table.

**Experiment.** Bitwuzla --prop, Mersenne reduction encoded as (z & (2^31-1)) + (z >> 31), 3 bvult membership. 200 random R at B=4096 3-sum (kappa 5.3) and 200 R at B=1536 4-sum (kappa_4 ~ 110), 60 s cap, fixed seeds. Record moves-to-solution, success rate, move cost (ns) from solver statistics.
**Gates.** 4-sum: median moves-to-solution <= 5e5 with >= 80% success in 60 s | 3-sum: median <= 6e4 moves (break-even with 12 ms hash probe at 200 ns/move) | measured move cost <= 400 ns | solved R verified by independent re-addition on the curve
**Kill.** success rate < 20% or median moves > 1e7 on the 4-sum: propagation is lost in the modular landscape and the walk stays with the table.
**Proof requirements.** Statement: expected hitting time of the inverse-propagation chain on the solution set of density kappa/2^33 is O(kappa^-1 polylog). Obligations: model the chain as Markov on 2^33 states, bound escape from local minima under modular multiplication (hardest: no metric respected by bvmul mod 2^31-1), mixing estimate. No existing tool; only measurement.
**Proof status.** heuristic-plus-experiment-only

---

## GF(2)-affine factor base with XOR-Gauss membership (replaces: factor base + membership probe)

*id:* `s2-sat-smt-ii-m51-2` - *angle:* `s2-sat-smt-ii-m51` - *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1)

(a) Replace the interval base with F = {x : x ∈ a+V}, V an 11-dim GF(2)-subspace of the 31-bit pattern space, filtered to curve points (~1024 of 2048; take dim 12 → ~2048 ≈ B). Membership becomes 19–20 XOR constraints per point, handled by CryptoMiniSat's Gauss-Jordan in-propagation; density equals the interval base (B/p), so decomposition probability is unchanged at B³/6n ≈ 0.28–0.6, only solver friendliness changes.

(b) Arithmetic clauses as in §1; add 3×20 XOR rows of ~15 literals; Gauss-Jordan matrix 60×93, negligible. Interval base costs 3 comparators (~90 clauses) but gives no XOR propagation. Hypothesis: XOR layer prunes the 93-bit assignment space by 2⁶⁰ exactly, vs comparators pruning only via unit propagation on top bits.

(c) Pick V = span of random 12 vectors; build both encodings; 100 targets each; measure median solve time, decisions/instance, and conflicts. Gate: affine base ≥2× faster in median and ≥4× fewer decisions.

(d) Kill if speedup <1.5× or if the affine base's decomposition rate deviates from B³/6n by >20% (hidden structure, bad).

**Experiment.** Sample V = span of 12 random 31-bit vectors, a random; enumerate a+V, keep x with x^3-3x+21 a QR (~2048 points). Encode R=P1+P2+P3 with XOR membership (CryptoMiniSat, Gauss-Jordan on) and with interval comparators; 100 random R each, 120 s cap; log median time, decisions, conflicts, XOR-propagation counts.
**Gates.** affine median solve time <= 0.5x interval median (>=2x speedup) on same 100 R | decisions per instance <= 0.25x interval (>=4x fewer) | decomposition rate over 2000 R, checked exhaustively by 3-sum hash, within 20% of |F|^3/6n ~ 0.28 | Gauss-Jordan overhead <= 10% of runtime
**Kill.** median speedup < 1.5x, or exhaustive decomposition rate deviates > 20% from |F|^3/6n (then V carries hidden additive structure and the base is not interval-equivalent).
**Proof requirements.** Statement: for random dim-12 affine V, E[#decompositions of R] = |F|^3/6n(1+o(1)) with Var = O(mean). Obligations: pairwise-independence of membership x in a+V (random-subspace averaging, elementary), equidistribution of x(E) over affine GF(2)-subsets (Weil/Bourgain-type sums, hardest). Solver speedup has no theorem; only measurement.
**Proof status.** heuristic-plus-experiment-only

---

## Assumption-partitioned incremental CDCL (replaces the relation walk)

*id:* `s2-sat-smt-ii-m52-1` - *angle:* `s2-sat-smt-ii-m52` - *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1)

(a) Encode R = P1+P2+P3 as two affine additions with curve constraints; keep base membership and curve constraints as the *permanent* formula and inject R's coordinates only via 62 assumption literals. Learned clauses derived without the assumption literals in their antecedents describe base-only structure (impossible (x1,x2) pairs, λ-ranges) and persist across R; the question is whether that persistent fraction amortizes per-relation cost. Honest baseline: the 3-sum hash method is 12 ms/R, so raw CDCL (seconds) loses unless reuse is ≥100×.

(b) Interval base ⇒ x_i has 11 free bits (bits 11–30 unit-clausified). Instance: 3 curve checks + 2 additions ≈ 8 full 31×31 Mersenne modmuls (~15k clauses each) + cheap 31×12 products ≈ 40k vars, 120k clauses, 33 search bits. Per-R cost: t_1 for first solve, t_k for k-th; relations needed ≈ B/0.28 ≈ 5500 R-trials (0.28 = B³/6n).

(c) CaDiCaL with `assume`, 500 sequential R's, same base. Measure (i) fraction of learned clauses whose antecedent set excludes all assumption literals (instrument via proof tracer), (ii) median t_k for k∈[400,500] vs k∈[1,10]. Gate: persistent fraction ≥30% **and** t_500/t_1 ≤ 0.1.

(d) Kill if t_500/t_1 > 0.5 or persistent fraction < 10%: the learned database is R-specific and encodes nothing reusable.

**Experiment.** Build permanent CNF: interval base (bits 11-30 unit), 3 curve checks, 2 Mersenne additions (~40k vars/120k clauses). CaDiCaL incremental: 500 sequential random R injected as 62 assumptions, 60 s cap each. Attach proof tracer; tag each learned clause by whether any antecedent contains an assumption literal.
**Gates.** fraction of learned clauses with assumption-free antecedent sets >= 30% after 500 R | median t_k for k in [400,500] <= 0.1 x median t_k for k in [1,10] | absolute: median t_k (k>=400) <= 50 ms, i.e. within ~4x of the 12 ms hash probe | persistent clauses actually fire: >= 20% of propagations at k>=400 use them
**Kill.** t_500/t_1 > 0.5 or persistent fraction < 10%: learned database is R-specific and encodes no reusable base structure.
**Proof requirements.** Statement: assumption-free learned clauses are implicates of the permanent formula (provable now via resolution soundness). Amortization needs: residual search after reuse is o(t_1); this is a resolution-size lower bound for modular-multiplication CNFs restricted by base structure, which proof complexity (hardest) currently only suggests is large. No theorem path for the rate.
**Proof status.** heuristic-plus-experiment-only
