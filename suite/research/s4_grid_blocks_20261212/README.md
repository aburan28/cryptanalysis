# Degree-block elimination for finite multiset grids

[blocks.rs](blocks.rs) implements a deterministic change of coordinates, elimination by total degree and descending recovery of the reduced coefficients in the original term order. The resulting upper bound is $O(w^{2+\log_2 7})$ field operations for every quartic on the finite grid. This is independent of experimental results. The companion [boundary algorithm](../s4_grid_boundary_20261212/README.md) gives $O(w^4)$ at maximal rank. [pcc:unverified]

The experiment is standalone Rust. It concerns polynomial ideals in the three cubic coefficients. It is separate from the production CLI. [Protocol](protocol.txt) and [input hashes](inputs.sha256) were frozen at `fa14226b6`. Use `./verify.sh --test` for the small controls. The full verification script uses the previous Rust kernels, GNU coreutils and Bash with no downloaded solver dependencies.

## Degree blocks for an arbitrary fixed quartic

Write $N=\binom{w+2}{3}$, $s_*=2w^2-4w+4$, $\delta=s_*-s$ and $\omega=\log_2 7$. As in [the grid proof](../s4_grid_relations_20261212/README.md), the retained multisets form $s$ distinct coefficient points, evaluation has kernel the desired grid ideal plus $(Q)$ and standard monomials have degree below $w$. Keep the original $n=2w^2+3$ columns of degree at most $w$ excluding proper multiples of $M=\operatorname{LM}(Q)$. These include every standard monomial and every minimal head, including $M$ if minimal. All original columns are ordered by increasing grevlex.

### Choose coordinates for evaluation

Make the invertible substitution $u=t,\ v=y+a t,\ r=z+b t$. Choose $a,b$ from a five-by-five subset of the field so that $Q_4(1,a,b)\ne0$ where $Q_4$ is the top homogeneous part. This bivariate polynomial is nonzero by homogeneity. Its individual degrees are at most four, so univariate interpolation in each variable shows that such a pair exists. No characteristic restriction beyond the existence of five distinct elements is necessary. This substitution need not preserve the original term order.

In these coordinates the quartic is monic in $t$ after scaling. Use the auxiliary monomials $t^i y^j z^l$ with $i<4$ through degree $w$. The map $C$ from original candidates to auxiliary coefficients modulo the quartic is block upper triangular in increasing degree. Construct a column from any one immediate predecessor by multiplying by the corresponding linear form. A predecessor always exists in the list for a nonconstant candidate. The $t$ exponent then reaches at most four. One use of the monic relation reduces it below four, including when other terms have degree four. With $O(w^2)$ auxiliary monomials this costs $O(w^4)$ field operations in total.

The columns through original degree $d$ span the degree-at-most-$d$ part of the quotient by $Q$. Indeed, the discarded multiples reduce to earlier terms by the original grevlex division. The linear substitution and its inverse preserve the degree filtration. Reducing monic in $t$ does not increase it. Hence the diagonal block $C_{dd}$ maps onto the entire auxiliary degree-$d$ block. This is true even for $d=4$, where there is an extra original column for $M$.

### Extract rows one degree at a time

Let $A$ evaluate the auxiliary monomials. Let $Z$ send a column index with positive $z$ exponent to its immediate $z$ predecessor, sending all other indices to zero. With $D$ diagonal in the point values of $z$, the residual $A-DAZ=GH$ has width $k=4w-2$. Initially $G$ evaluates the auxiliary monomials with $z$ exponent zero, and $H$ places these columns into their positions. The shift decreases degree strictly. In particular $D$ may have zeros and repeated entries.

Maintain this identity on the active Schur complement and the trailing submatrix of $Z$. The whole first degree block is $F=GH_0$ because the corresponding columns of the shift vanish. Choose independent columns $J$ spanning $F$, and row indices $I$ so $P=F[I,J]$ is invertible. Let $r_0$ be their count. Permute those rows to the top and put $Y=H_0[:,J]$. With $G_t,G_b$ the top and bottom generators, let $L=(G_bY)P^{-1}$. Then $F_b=L F_t$ because the selected columns span. If $r_0=0$, the whole block is zero and can be dropped. If all rows are selected, record them and stop. Empty blocks require no inverse.

Recover the selected full rows $U_d$ by first computing $G_t H$ with fast rectangular multiplication and then adding $D_t U_d Z$ in ascending column order. This second step has at most one previous entry per cell. Store $U_d$ with zeros at earlier degrees. For the suffix write $B$ and $E$ for the top and bottom row blocks and $R=(U_d Z)_{\rm suffix}$. The next active matrix is $S=E-LB$. Direct substitution gives

$$
S-D_b S Z_{\rm suffix}=(G_b-LG_t)H_2+(D_b L-LD_t)R .
$$

Here $H_2$ denotes the trailing right generator. Compress this representation without increasing $k$. Write $W=G_b-LG_t$ so $WY=0$. Because $G_tY=P$ is invertible, choose $r_0$ rows $K$ with $Y_K$ invertible. Set

$$
V=H_2-Y Y_K^{-1} H_2[K,:].
$$

Then $WV=WH_2$ and $V[K,:]=0$. Replace $W[:,K]$ by $D_bL-LD_t$ and $V[K,:]$ by $R$ in matching order. This gives the required right side exactly. These steps are block row operations on $A$. The stacked matrix $U$ of recorded rows is block upper triangular, and $UC$ is row-equivalent to the original evaluation. No information is lost on removing a zero or dependent column block. All $s$ rows are selected eventually because evaluation is surjective.

### Preserve the original grevlex decisions

Compute $B_d=U_{dd}C_{dd}$ for each degree. Its row rank is the number selected at that layer since $C_{dd}$ is onto. Inductively the earlier selected columns span every coordinate in the earlier row blocks and vanish in the later ones. Modulo that span, the original columns of degree $d$ are exactly the columns of $B_d$ with zeros below. Thus the greedy column rank profile of $B_d$ in the original order gives exactly the standard monomials of that degree. This is why auxiliary pivots are never used as original monomials. Other candidates with all immediate predecessors standard are precisely the minimal heads.

### Solve for all coefficients without forming the full product

Let $g$ be the number of minimal heads. Each lies outside $(M)$ except possibly $M$ itself. In each of the four slices outside $(M)$, a fixed second exponent leaves at most one minimal head by divisibility. Thus $g\le1+4(w+1)$. Form a coefficient matrix $T$ with one column per head. Prescribe its rows on nonpivots to be the head indicators and solve for its remaining rows so $UCT=0$. Maintain $X=CT$ and descend in degree. Let $T_d^0$ contain the prescribed entries of degree $d$ and zero pivot rows. Set

$$
X_d^0=C_{dd}T_d^0+C_{d,>d}T_{>d},\qquad
Y_d=U_{dd}X_d^0+U_{d,>d}X_{>d}.
$$

Solve $B_d[:,J_d]T_d[J_d,:]=-Y_d$ on the original pivots $J_d$, and finish $X_d=X_d^0+C_{dd}[:,J_d]T_d[J_d,:]$. All higher blocks are already known. Each square solve is nonsingular, including the vacuous case with no pivots. At termination $UCT=0$ on every row. Greedy dependence and uniqueness force each tail to use only earlier standard monomials. These are exactly the monic reduced relations. Empty input produces the unit basis.

### Arithmetic

The scan costs $O(w^3)$ and coordinate conversion costs $O(w^4)$. Every degree has $O(w)$ columns, every generator has $O(w)$ coordinates, and there are $O(w)$ layers. Every product in the elimination and descending solves has at most one dimension of order $w^2$ and the other two of order $w$. The [rectangular seven-product bound](../s4_rank_profile_20261212/README.md) gives $O(w^{1+\omega})$ per such product, including odd dimensions. Rank profiling on at most $s$ rows and $O(w)$ columns costs $O((s+w)w^{\omega-1})$ per layer by the same recurrence. Local inversions and rank tests of order $O(w)$ fit this budget. The sparse shifts cost $O(w^3)$ per layer. There are constantly many products per layer. The total is $O(w^{2+\omega})=O(N^{(2+\omega)/3})$ field operations including $O(w^3)$ output and $O(w^2)$ inversions. With $\omega=\log_2 7$ the exponent in $N$ is about $1.60245$. This is strictly below $5/3$. There is no multiplication of the two full change-of-basis and evaluation matrices. [pcc:unverified]

## Three comparison arms

- **Previous** calls the selected kernels from [PR #2730](https://github.com/isogeny-labs/cryptanalysis/pull/2730) and checks all stage counts against the earlier data in [PR #2733](https://github.com/isogeny-labs/cryptanalysis/pull/2733).
- **Blocks** uses the block algorithm on every input. The empty grid returns the unit ideal immediately.
- **Selected** uses the boundary algorithm for $s=s_*$, the original scalar streaming calculation for $s^2\le w(4w-2)^2$ at positive defect, and blocks otherwise. In the scalar branch $s=O(w^{3/2})$, so its $O(1+s^3)$ cost is $O(w^{9/2})$ and fits the same general bound. The switch is an arithmetic upper bound and cannot predict all finite-size crossovers.

The fixed panels consist of 18 earlier inputs plus 20 cases declared prospectively for the boundary study. Those latter inputs were already observed on the earlier methods. They test transfer across widths and quartics here, with no claim of a new unseen holdout set. All prefixes within families are correlated. The accounting includes target construction, scan, coordinate and generator setup, elimination, recovery and the final relations. Executed subtractions and additions have the same cost. The Fermat inversion multiplications are counted and inversion markers are listed separately. Indexing, copying, diagnostics and serialization are outside the arithmetic count. There are no wall-clock comparisons.

[Small controls](tests.rs) intentionally form the otherwise avoided dense product for validation only. They compare both the generated and transformed evaluation matrices with direct point evaluation, the complete ordered profile with a separate full-matrix factorization, and the final coefficient vectors with scalar elimination. These tests include all degree-four monomial heads with and without lower terms, the first four choices of a shear coordinate failing, an empty set, a triple root and a maximal grid. The prototype handles the pinned prime fields with checked fixed-width arithmetic. The theorem permits any field with at least $w$ distinct nodes.

## Measured field counts

Run `./verify.sh` to check all input hashes, run the Rust controls, rebuild the three calculations, and compare [totals](results.tsv) and [stage counts](stages.tsv) byte for byte. The [one-page comparison](report.pdf) and [vector version](report.svg) include all rows. The shared-host wrapper places compilation and tests in `exp build` and the comparison in `exp compute`. The recorded run used commit `f0868c394db5adc5c0169cd8b890d66364ca246d`.

All 38 ordered lists of polynomials agreed, including every coefficient. Every returned polynomial also evaluated to zero on every surviving point. The driver checked all 18 prior stage records from PR #2730 and all 38 prior records from PR #2733. It checked the ten older serialized bases and performed independent scalar elimination at width eight. The general calculation executed at least one seven-product split on 18 of the 38 inputs. [pcc:unverified]

| Panel | Method | Lower | Equal | Higher | Total additions and multiplications |
|---|---|---:|---:|---:|---:|
| Original 18 | Previous | | | | 40,875,072 |
| Original 18 | Blocks | 0 | 2 | 16 | 319,048,891 |
| Original 18 | Selected | 4 | 12 | 2 | 78,190,010 |
| Boundary study 20 | Previous | | | | 312,824,947 |
| Boundary study 20 | Blocks | 0 | 0 | 20 | 1,654,888,948 |
| Boundary study 20 | Selected | 10 | 5 | 5 | 496,340,256 |

Each comparison uses Previous on that same row. The sums weight each input once, so large cases dominate. The two ties for Blocks are precisely the empty sets. Every improvement in Selected comes from the maximal-rank boundary algorithm. Every time the selection rule chose Blocks the total increased. These data favor the previous positive-defect path throughout the measured range. They provide no evidence for a finite crossover. [pcc:unverified]

### All seven selector regressions

| Panel | Family | Width | Defect | Previous | Selected | Seven-product nodes |
|---|---|---:|---:|---:|---:|---:|
| Original | interior | 16 | 190 | 6,670,384 | 15,729,317 | 14 |
| Original | interior | 20 | 313 | 20,159,322 | 51,198,190 | 65 |
| Boundary study | near | 8 | 14 | 597,778 | 859,863 | 0 |
| Boundary study | near | 12 | 41 | 4,979,375 | 7,298,256 | 11 |
| Boundary study | near | 16 | 79 | 22,434,156 | 34,377,807 | 51 |
| Boundary study | near | 20 | 128 | 71,426,744 | 116,537,676 | 133 |
| Boundary study | near | 24 | 186 | 181,557,160 | 316,021,604 | 350 |

The smallest near case regresses even with zero seven-product splits. Raising the recursion threshold alone cannot address that row. At the largest regressing width in each panel, both the profile and the recovery steps already exceed the corresponding previous cost. Coordinate conversion accounts for less than 2% of each new total. [pcc:unverified]

| Stage | Interior 20 previous | Interior 20 blocks | Near 24 previous | Near 24 blocks |
|---|---:|---:|---:|---:|
| Quartic and enumeration | 45,111 | 45,111 | 247,829 | 247,829 |
| Coordinates | 0 | 695,592 | 0 | 2,578,104 |
| Generators | 49,770 | 43,975 | 278,436 | 110,096 |
| Profile | 16,899,200 | 31,056,695 | 133,811,218 | 197,398,612 |
| Recovery | 3,165,241 | 19,356,817 | 47,219,677 | 115,686,963 |
| Columns and emission | 0 | 0 | 0 | 0 |
| Total | 20,159,322 | 51,198,190 | 181,557,160 | 316,021,604 |

Zero means that the corresponding step used no counted field arithmetic. Emission still visits the coefficients and writes a polynomial for each head. The stage file distinguishes adds, multiplies and inversions.

## Proof coverage and limits

[GridBlocks.lean](GridBlocks.lean) contains three finite-matrix statements in namespace `GridBlocks`. The hypotheses in `schur` use $x$ and $v$ for the shifted rows of the bottom and top blocks. The conclusion is the displacement update in [the elimination](blocks.rs). In `reuse`, $i$ selects the slots, $j$ inserts them and $p$ inverts the selected minor. The product of the two revised generators equals the sum before compression. In `backward`, $x$ is the current $X_d^0$ and $z$ is the solution on the pivot rows. The update makes the residual zero. [pcc:unverified]

For a local check run `lake env lean /absolute/path/to/GridBlocks.lean` from a prepared checkout of crypto-lean `d3eb3b2a661637f7ee708cb247935cafb0fb10e6` with Lean 4.35.0 and Mathlib `cfc55fc58714a59dc06e6e79edc6d1d95140d3c2`. [Axiom output](lean-axioms.txt) lists `propext`, `Classical.choice` and `Quot.sound`. The [repository corpus](../../../tools/lean/registered-mathlib-sources-20261117.json) separately pins Lean 4.35.0-rc4 and Mathlib `021c46bdd042f67b538b9f9871d556a93713a9a9`. The local environment lacks `lean4checker --fresh`. The field bound, existence of the invertible pivot minors, degree filtration, original column profile, and correspondence with the code have written arguments only.

The bounds assume field inversion as one operation. The measured prime-field code instead charges the actual exponentiation products, adding at most $O(w^2 \log p)$ operations at prime $p$. Both full rectangular arrays $U$ and $C$ can occupy $O(w^4)$ words. The code is a finite experiment for $w\ge5$ and the supplied primes. It assumes a degree-four target and distinct domain entries. A constant-size direct calculation suffices at smaller widths. No assumption of square-free cubic roots, generic rank or invertible point coordinates enters the bound. [pcc:unverified]

## Next question

First determine whether there can be arbitrarily large grids of positive defect $o(w^2)$. Try removing the factors $H(d)$ with $d$ in the domain and count repeated-root multisets separately, especially in characteristic two.

Can we correct the boundary calculation in $O(w^4+\delta w^3+\delta^2 w^2)$ operations when $\delta$ dimensions are missing? Try constructing tentative multiplication matrices on the maximal staircase. Start with their commutator images and the residuals of seven polynomials from [the boundary proof](../s4_grid_boundary_20261212/README.md). Use the traces of $T^iP(T)$ and $T^iL$ for $i=0,1,2$ together with $C$. Test whether closure under multiplication gives exactly $\delta$ independent rows. The companion relation suggests these seven generators suffice even in small characteristic. Retain a fallback with the general bound and use new prefixes to evaluate any revised selector.
