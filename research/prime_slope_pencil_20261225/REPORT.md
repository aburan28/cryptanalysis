# Secant-slope pencil six-summand microgate

**Outcome:** scoped negative for the explicit fixed-slope pencil and its complete 2+1 pair-atom selector. This is a toy component screen on ordinary prime-field curves. It neither supplies the six-summand oracle of workspace PR #354 nor proves a lower bound against other algebraic selectors. [pcc:unverified]

## Mechanism and cost boundary

Let $B$ be the least integer with $B^6\ge4096r$. Take $B$ full points with small rational abscissae. For each unordered pair, compute its actual secant slope $m=(y_j-y_i)/(x_j-x_i)\pmod p$. Keep a pair when $m<L$, where $L=\min(p-1,8B^2)$. Its full-point sum is an atom. A six-summand relation is a sum of three atoms whose six original base-point labels are distinct. Pair sums are hashed, and each coordinate-only target is tested by $K$ residual lookups, where $K$ is the number of retained atoms. The matched structural control uses the same points, targets, pair tests and cardinality $L$, but a frozen uniform random set of slopes. [pcc:unverified]

Every curve-root attempt, nonsquare rejection, secant inversion, atom and table construction, failed residual, successful full-point witness, and target root is counted through $\mathbb F_p$ additions, multiplications and squares. Inversions and square roots expand into those operations once; separate call counts remain in raw records. Integer mask/match work and retained objects are also recorded, and peak process memory is reported below. The exact support census and target-universe census are validation work, not a step available to the selector; charging them to a cold solve would only increase its cost. Sparse linear algebra, target descent and final verification are nonnegative costs omitted from the deliberately optimistic gate. [pcc:unverified]

For this complete pair-table implementation, the cold table has $O(K^2)$ entries and a mostly failed query takes $\Omega(K)$ residual probes. The support of six-distinct-point relations has at most $\binom K3$ points, so a uniform eligible target has $p_{\rm rel}\le\binom K3/U$, where $U=\Theta(r)$ is the eligible target universe. Granting each hit one independent useful row, $B$ rows need at least $\Omega(B r/K^3)$ trials when $K=o(r^{1/3})$. Thus this selector has optimistic time $\Omega(K^2+B r/K^2)$, minimized at **$\Omega(\sqrt{Br})=\Omega(r^{7/12})$** for $B=\Theta(r^{1/6})$. The bound applies to this table and residual-scan routine; it does not exclude a genuinely sublinear non-indexed algebraic oracle. The table uses $\Theta(K^2)$ words when most pairs are vertex-disjoint, plus the $\Theta(L)$-word slope mask in this implementation. [pcc:unverified]

For the uniform random-slope control, the exact expected retained atom count is $\binom B2 L/p=\Theta(B^4/p)=\Theta(r^{-1/3})$ when $p\asymp r$ and $L=8B^2$. Thus its fixed mask eventually yields no atoms with high probability by Markov's inequality. The deterministic initial-slope window has no established equidistribution theorem here; the measured four-point ladder is toy-only and is not extrapolated. [pcc:unverified]

## Frozen microgate

The public seed, child streams, curve law, target law and gate were committed in `freeze.json` before curve selection or relation outcomes. Four distinct $p,a,b,r$ families appear in `curves.json`; the last two were final holdouts. FactorDB reported **P**, with fid equal to each $p$ and $r$, before selection and on recheck **2026-12-25 01:48:37 UTC**. Independent integer arithmetic recomputed every curve order and $[r]G=O$. All have prime order $r\ne p$ and are ordinary. [pcc:unverified]

| Stage | $p/r$ | $B,L,K$ selected | Exact target-law $p_{\rm rel}$ selected / random slope | Selected gate $\mathbb F_p$ ops | Random-slope gate $\mathbb F_p$ ops | Cold plain rho mean $\mathbb F_p$ ops |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Development | 4099 / 4007 | 16, 2048, 53 | 0.661274 / 0.816987 | 44,891 | 62,203 | — |
| Development | 16411 / 16553 | 21, 3528, 47 | 0.365205 / 0.399233 | 89,861 | 90,238 | — |
| Final | 65543 / 65393 | 26, 5408, 27 | 0.027472 / 0.042646 | 779,840 | 582,097 | 31,251 |
| Final | 131101 / 131617 | 29, 6728, 33 | 0.026473 / 0.002629 | 1,280,608 | 7,260,224 | 52,229 |

The gate is shared cold setup plus atom/table setup plus $(\text{mean query} + \text{mean accepted-target selection})B/p_{\rm rel}$. It grants independent rank at every hit and charges no matrix/descent. In the final curves, the selected arm found 3/64 and 2/64 natural coordinate-target witnesses; the random-slope control found 5/64 and 0/64. All 128 final target logs were recovered separately from cold start by both plain and negation-aware rho. Independent arithmetic replay verified each $[d]G=Q$, each six-distinct-point witness, every curve order, and exact support counts. The faster applicable rho control is plain rho on both final curves. These samples do not establish a speedup or a growing-size exponent. [pcc:unverified]

The final run's maximum resident set size was **32,505,856 bytes**, including Python runtime and validation census; the retained selected table/atom/pair objects alone accounted for at least 36,512 and 59,664 bytes, excluding the slope mask and runtime overhead. The final micro run was byte-identical on replay. Raw operation counters and every failure are in the GCS objects listed in `ARTIFACTS.md`. [pcc:unverified]

## Correctness correction after development

The frozen gate text omitted accepted-target root work from each projected trial, and the first implementation divided support by all group points instead of the frozen upper-half coordinate target law. The source was corrected before interpreting the outcome; development and final micro results were rerun, and the corrected code reports target-selection work per trial and exact support within the eligible target universe. The correction did not change the curve/base/mask/target streams, the candidate algorithm or any witness. The raw corrected records and independent replay are retained; the original numbers are not used for the verdict. [pcc:unverified]
