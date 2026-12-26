# Reduced grevlex bases on a cubic multiset grid

The structured algorithm in [structured.rs](structured.rs) computes the exact reduced basis in **$O(N^{5/3})$ field operations** for an arbitrary degree-four polynomial on this grid. For the largest possible surviving set, [direct.rs](direct.rs) bypasses rank extraction altogether. Neither requires generic pivots or probabilistic choices. These are written upper bounds for this finite-grid ideal in coefficient coordinates. They do not concern an ordered-coordinate ideal, bit complexity or any production CLI. [pcc:unverified]

## Reproduce the comparison

Run `./verify.sh` from this directory with Bash, Rust (edition 2021), GNU coreutils and awk. The script uses `exp build` and `exp compute` when available. The Rust code has no external dependencies. It checks all input hashes, runs five tests, replays all field counts and checks complete, ordered exponent and coefficient vectors. Both experiments use the same deterministic, correlated input prefixes. There is no timing comparison.

- [Protocol](protocol.txt) and [hashes](inputs.sha256) frozen at `406b14a47`. The ten [original inputs](../s4_rank_profile_20261212/baseline/fixtures.tsv) and baseline Rust kernels come from [PR #2728](https://github.com/isogeny-labs/cryptanalysis/pull/2728) at `b026ffc69925e6b913f12d4a3ccd0cf375033ef8`. The [driver](main.rs) calls the same scalar or recursive kernels with the frozen switch. It checks the earlier hybrid stage counts and snapshots on every original row.
- [Eight extra inputs](extra.tsv) at widths 8, 12, 16 and 20 use $D=\{0,\ldots,w-1\}$ over $\mathbb F_{101}$. The maximal family uses $Q=\prod_{d=0}^3 H(d)$ and the interior family uses $Q=H(0)H(1)uv$. These inputs also receive an independent sequential elimination check. Every method evaluates each emitted polynomial on every surviving point.
- [Original totals](results.tsv), [stages](stages.tsv) and [report](report.pdf) at `3a6e708ab`. The [follow-up rule](refinement.txt) was fixed at `cf612d964` **after** seeing the original comparisons. See the [selected totals](selected-results.tsv), [stages](selected-stages.tsv) and [report](selected.pdf). The new selection results are exploratory.

## Algebra, head count and rank

Let $K$ be a field and let $D$ have $w\ge5$ distinct elements. Multisets of size three have cardinality $N=\binom{w+2}{3}$. A triple $x,y,z$ gives the coefficient point $(u,v,r)=(x+y+z,xy+xz+yz,xyz)$ of $H(T)=T^3-uT^2+vT-r$. Factorization of a monic cubic distinguishes the multisets including repeated roots. Let $Q$ be of degree exactly four in these coefficients. We compute the reduced basis for the grid ideal plus $(Q)$ with grevlex $u>v>r$. Field inversions are unit cost in the proof. For an unbounded prime $p$ the program's exponentiation adds $O((s+1)\log p)$ products, already included in the measurements. The Rust prototype targets the pinned prime fields and sizes with checked machine arithmetic.

Here is the [interpolation argument](../s4_rank_profile_20261212/README.md) in brief. Each multiset indicator is the sum over its distinct orderings of products of univariate Lagrange indicators. It is symmetric of individual degree below $w$, without division by the number of orderings. Any such symmetric polynomial can be written in $u,v,r$ in ordinary degree below $w$. Cancel its leading lexicographic term of exponents $i\ge j\ge k$ with a multiple of $u^{i-j}v^{j-k}r^k$, preserving the individual bound. This terminates in the finite monomial box. Since there are exactly $N$ monomials of coefficient degree below $w$, their evaluation is an isomorphism onto the full product of $N$ fields.

Quotienting by $Q$ leaves exactly the $s$ zero factors, found by scanning all $N$ points. The leading ideal contains the leading monomial $M$ of $Q$ and every degree-$w$ monomial. Therefore

$$
s\le s_*=\binom{w+2}{3}-\binom{w-2}{3}=2w^2-4w+4.
$$

At equality, **every** monomial of degree below $w$ outside $(M)$ is standard. The minimal heads are $M$ and the degree-$w$ monomials outside $(M)$, totaling $4w-1$. The maximal family attains equality since exactly $\binom{w-2}{3}$ multisets avoid its four marked entries. This example is sufficient for stress tests. The equality algorithm needs only the count and never assumes a factorization of $Q$.

For any defect $\delta=s_*-s$, keep all monomials through degree $w$ except proper multiples of $M$, in increasing grevlex order. This gives $n=\binom{w+3}{3}-\binom{w-1}{3}+1=2w^2+3$ candidates, including all standard monomials and all minimal heads.

## Direct construction at equality

Write $P(T)=\prod_{d\in D}(T-d)$ and $H(T)=T^3-uT^2+vT-r$. For each head $m=u^iv^jr^k$ of degree $w$ outside $(M)$, define

$$
\begin{aligned}
A_{jk}&=\sum_{x} P(x)(y+z)^j(yz)^k,\\
B_k&=\sum_{x} P(y)P(z)x^k,\qquad C=P(x)P(y)P(z),\\
F_m&=A_{jk}-[i=0]B_k+[k=w]C.
\end{aligned}
$$

The sums distinguish three **positions**. In each term $y,z$ are the other two entries. These are universal symmetric polynomials before specialization. The result vanishes on the entire grid since every summand contains a factor $P$ evaluated at an entry.

To see why the leading homogeneous part is exactly $m$, work in the three independent root variables. In $m$, the coefficient of $x^w$ is $(y+z)^j(yz)^k$. Replacing $x^w$ by the monic polynomial $P(x)$ gives the corresponding term of $A$. The two other terms have individual $x$ degree at most $j+k$. They can contribute to $x^w$ only when $i=0$, and then contribute $P(y)z^k+P(z)y^k$. Those terms cancel against the terms of $B_k$ containing $P(x)$. The last term of $B_k$ contributes only for $k=w$, when it cancels against $C$. Every expression used has individual degree at most $w$. By symmetry $F_m-m$ has individual degree below $w$, so it has ordinary degree below $w$ in $u,v,r$ by the lexicographic conversion. The identity is integral. Specializing to repeated roots or small characteristic requires no inverses of multiplicities.

In [direct.rs](direct.rs), work modulo $Q$ throughout. Since $m$ is outside $(M)$, the normal form of $F_m$ retains $m$ and only lower-degree standard tails. Together with monic $Q$ these polynomials are the reduced basis at equality. Equivalently, the resulting head ideal is contained in the actual leading ideal and the two ideals have exactly the same finite colength. [pcc:unverified]

### Computing the symmetric sums

Use the free rank-three algebra with basis $1,T,T^2$ modulo $H$, with coefficients reduced by $Q$. Compute $P(T)$ by successive multiplications by $T-d$. The trace of an element with coefficients $a,b,c$ is $3a+ub+(u^2-2v)c$. For $A_{jk}$ multiply successively by $u-T$ and $T^2-uT+v$ before taking traces. Walk the triangle $j+k\le w$ one $k$ at a time, restarting each row from the saved element for $j=0$. Compute only the needed traces.

Let $L$ be the multiplication matrix of $P(T)$. Its columns are the three products by $1,T,T^2$. Its determinant gives $C$. Apply the adjugate to $1$ using the three cofactors. Multiply this element by successive powers of $T$ and take traces to obtain $B_k$. To justify the adjugate formula first work over the rational function field in three independent roots over the integers. Evaluation diagonalizes multiplication there. The adjugate has diagonal entries $P(y)P(z)$ in the evaluation basis. The stated trace and determinant identities are polynomial identities over the integers, hence descend to every field and quotient, including singular specializations. The implementation never forms an inverse of $L$.

All intermediate degrees are $O(w)$, since the number of sparse multiplications on a path is linear and the number of products of two growing polynomials on a path is constant. Modulo a fixed quartic, a normal form through degree $O(w)$ has $O(w^2)$ terms. Each sparse step costs $O(w^2)$ before reduction. Grevlex reduction uses a decreasing queue with $O(w^3)$ possible monomials, processing each at most once with at most 34 tail terms. A constant number of general polynomial products for cofactors and determinant cost $O(w^4)$ each before reduction. There are $O(w^2)$ sparse steps, so the whole method costs $O(w^5)$ field operations. This includes the $O(w^3)$ scan and $O(w^3)$ output. Ordered dictionary operations are outside the field count and cost at most logarithmic overhead per lookup.

## A structured algorithm for every quartic

The following approach uses the idea behind [Gaussian elimination with pivoting for matrices with displacement structure](https://www2.math.uconn.edu/~olshevsky/papers/geppdsam.pdf). The particular quotient construction, handling of skipped columns and costs are derived here. No priority claim is intended.

### Divide by one linear form in the quotient

Let $A$ contain evaluations of the $n=2w^2+3$ candidates on the $s$ surviving triples. We will never need to build $A$ in this arm. Choose a field element $c$ such that $Q_0(v,r)=Q(cv,v,r)$ has degree four. At least one among any five distinct field elements works. Otherwise the degree-four homogeneous part would have five distinct linear factors $u-cv$. The field contains at least $w\ge5$ elements. The prime-field prototype tries $0,1,2,3,4$. Put

$$
X=u-cv,\quad Q=Q_0+X Q_1,\qquad D_X=\operatorname{diag}(X(P_i)).
$$

Here $P_i$ denotes a surviving point in coefficient coordinates. No diagonal entry needs to be nonzero or distinct. Write $Q_0=a b+T$ with leading monomial $b$ and coefficient $a$. For every monomial through degree $w$ define

$$
m=X z_m+R_m \pmod{Q},
$$

where $z_m$ has degree strictly below $\deg m$ (zero is allowed) and $R_m$ lies in the span of binary monomials through degree $w$ outside $(b)$. Extend $z,R$ linearly. These recurrences give the decomposition in increasing grevlex order.

* If $u$ divides $m=u t$, use $z_m=t+c z_{vt}$ and $R_m=c R_{vt}$. The monomial $vt$ is earlier.
* For binary $m$ outside $(b)$ use $z_m=0$ and $R_m=m$.
* For binary $m=t b$, use $z_m=-(tQ_1+z_{tT})/a$ and $R_m=-R_{tT}/a$. Every term of $tT$ is earlier. The identity follows by subtracting $tQ/a$.

Reducing $z_m$ by $Q$ does not increase its degree. All its terms have columns, and lie strictly before $m$. Assemble those coefficients as columns of a strictly upper triangular matrix $Z$. Put the binary coefficients of $R_m$ into columns of $H_R$. The number of binary terms is

$$
k=\binom{w+2}{2}-\binom{w-2}{2}=4w-2.
$$

Let $G$ evaluate those terms on the surviving points. The identity is

$$
A-D_X A Z=G H_R.
$$

The column for $M$ itself is included. In the recurrence for the **normal form** of any monomial, $M$ is still reduced by $Q$. Confusing its raw column with this normal form can spoil the shift on later columns.

The program stores the $O(w^3)$ recurrence steps and the two generators. Precompute the $O(w^2)$ binary remainders and use $R_{u^iv^jr^l}=c^i R_{v^{i+j}r^l}$ for candidate columns. This costs $O(w^3+sk)$ field operations including the initial powers, or zero generator work on the empty case.

### Recover a row without forming the shift

Maintain the identity on the active suffix with the corresponding trailing principal submatrix of $Z$. To obtain a row $b$ for a point with diagonal entry $d$ and current generator row $g$, solve

$$
b=gH_R+d b Z
$$

left to right. Set earlier entries of $b$ to zero. Define a functional $\phi$ on monomials as the value given by $b$ on their normal forms modulo $Q$. One pass through the stored steps computes $\phi(z_m)$ by the three rules above, using the values already computed on lower degrees and earlier quotients. If $m$ is an active candidate, its entry of $b$ is the generator dot product plus $d\phi(z_m)$. Finally store $\phi(m)$ using that entry for a normal monomial or using the smaller terms from a single leading-term reduction for a multiple of $M$. This works for a row of any Schur complement. It needs no assumption that such a row is itself point evaluation. The pass returns both $b$ and $bZ$ in $O(w^3+nk)$ operations.

### Eliminate in order

The active first column is just $G h$ where $h$ is the first column of $H_R$, since the first column of the active $Z$ is zero. If $G h=0$, delete that column. Its contribution to every later column of $AZ$ is zero, so the invariant remains true with the smaller shift. This includes dependencies that arise after elimination. Otherwise swap any nonzero pivot row to the front, permuting $G$ and $D_X$ identically. Partition

$$
A=\begin{pmatrix} a & b \\ a l & E\end{pmatrix},\quad
D_X=\operatorname{diag}(d,D_2),\quad
Z=\begin{pmatrix}0&z\\0&Z_2\end{pmatrix},\quad
G=\binom{g}{G_2},\quad H_R=(h\;\;H_2).
$$

Here $(a,b)$ is the recovered full row and $t=a z+b Z_2$ is the recovered shift on the trailing columns. Substitution gives the invariant for $S=E-lb$,

$$
S-D_2 S Z_2 = (G_2-l g)H_2+(D_2-dI)l t .
$$

There is room for the outer product without increasing the generator width. Indeed $U=G_2-l g$ satisfies $Uh=0$. Choose $r$ with $h_r\ne0$. For each column $v$ of $H_2$ replace it by $v-h v_r/h_r$. This preserves $Uv$ and sets its $r$-th coordinate to zero. Replace column $r$ of $U$ by $(D_2-dI)l$ and row $r$ of the new right generator by $t$. Their product is exactly the right side. No division by an entry of $D_X$ or by a difference of diagonal entries occurs. A zero row is never a pivot. The zero-column, zero-row and repeated-coordinate cases therefore need no generic rank assumption.

Store the pivot rows with their original column indices. Each step is ordinary row elimination or the deletion of a dependent column. Consequently a prefix gains rank at exactly the stored pivot indices. These are the standard monomials since a leading relation is exactly dependence on earlier evaluations. Skipped proper multiples of $M$ already reduce to earlier monomials, so they cannot affect the decision. The nonpivots whose immediate predecessors are all pivots are precisely the minimal heads. Back substitution in the recorded upper triangle gives the negative coefficients for each such column, using only earlier pivots. The selected columns span every evaluation and the triangular coordinates are unique, so the result holds on all original rows. The tails are standard, the heads minimal and the coefficients monic. For an empty set emit the single polynomial $1$ directly.

### Rank and defect in the cost

Set $s_*=2w^2-4w+4$ and $\delta=s_*-s$. There are $s$ pivots. Testing all columns costs $O(nsk)$ and each pivot takes $O(w^3+(n+s)k)$ for its row and generator updates. For $M=u^\alpha v^\beta r^\gamma$, every minimal head other than $M$ lies in the union of the first $\alpha,\beta,\gamma$ coordinate slices respectively. In each of those four slices, fixing a second exponent permits at most one minimal head by divisibility. Thus the number $g$ of heads satisfies $g\le 1+4(w+1)$. Recovery costs $O(gs^2)$ and output $O(g(s+1))$. Including construction the field bound is

$$
O\!\left(w^3+(s_*-\delta)w^3+w(s_*-\delta)^2\right)
=O\!\left((1+s_*-\delta) w^3\right)
\subseteq O(w^5)=O(N^{5/3}).
$$

This is a rank-sensitive estimate. It decreases as the defect grows. There is no assumption that small positive defect alone makes the profile cheap. The active generators and recurrence take $O(w^3)$ words and recorded pivot rows take $O(sn)$ words. No generic fast matrix multiplication exponent is used in this construction. [pcc:unverified]

## Selecting the calculation by rank

The follow-up removes the general polynomial products from the direct construction. On the branch corresponding to $x$, form the pair product by multiplying $w$ sparse factors

$$
P(y)P(z)=\prod_{d\in D}\left((T^2-uT+v)-d(u-T)+d^2\right)\bigg|_{T=x}.
$$

Its trace after multiplication by $T^k$ is the same $B_k$. Compute $C=\prod_{d\in D}(-H(d))$ since $(x-d)(y-d)(z-d)=-H(d)$. The proof uses only multiplication and addition, and remains valid in small characteristic.

The selected method uses the rank obtained from the scan. At zero defect it uses this factored construction. Otherwise if $s^2\le w(4w-2)^2$ it uses the earlier streamed elimination. A nonconstant standard or minimal head is one variable times a standard, so that path visits at most $1+3s$ columns and uses $O(1+s^3)$ operations. Under the test this is $O(1+sw^3)$. Otherwise it uses the structured method. At equality $s=\Theta(w^2)$, so all three branches satisfy the same $O((1+s)w^3)$ bound. The rule uses no fixture identifier and makes no promise about pointwise performance. [pcc:unverified]

## Observed operations

Each total counts executed additions (including subtractions) and multiplications. Inversion markers are separate and the individual products used to invert are included once. Indexing, allocation, comparisons, serialization, diagnostic evaluation and independent reference checks are excluded consistently. The hybrid is the frozen baseline. Direct means the original adjugate implementation. Factored means the sparse-product version used by the selector.

| Family | $w$ | $s$ | $\delta$ | $g$ | Hybrid | Structured | Direct | Selected | Branch |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| dense | 8 | 24 | 76 | 15 | 25,695 | 107,498 | — | 25,695 | stream |
| dense | 12 | 75 | 169 | 24 | 369,071 | 1,481,813 | — | 369,071 | stream |
| dense | 14 | 124 | 216 | 30 | 1,533,305 | 4,328,449 | — | 1,533,305 | stream |
| dense | 16 | 126 | 326 | 30 | 1,604,072 | 6,226,283 | — | 1,604,072 | stream |
| dense | 20 | 132 | 592 | 29 | 1,825,388 | 11,594,890 | — | 1,825,388 | stream |
| empty | 8 | 0 | 100 | 1 | 17,681 | 17,681 | — | 17,681 | stream |
| empty | 12 | 0 | 244 | 1 | 44,117 | 44,117 | — | 44,117 | stream |
| mixed | 8 | 2 | 98 | 3 | 17,750 | 27,510 | — | 17,750 | stream |
| mixed | 16 | 5 | 447 | 6 | 93,619 | 348,298 | — | 93,619 | stream |
| mixed | 20 | 33 | 691 | 15 | 226,293 | 3,118,960 | — | 226,293 | stream |
| maximal | 8 | 100 | 0 | 31 | 675,318 | 654,824 | 251,144 | 99,702 | factored |
| maximal | 12 | 244 | 0 | 47 | 9,686,667 | 5,585,783 | 1,439,474 | 549,880 | factored |
| maximal | 16 | 452 | 0 | 63 | 51,713,432 | 25,255,347 | 4,754,853 | 1,782,664 | factored |
| maximal | 20 | 724 | 0 | 79 | 212,498,652 | 79,346,667 | 11,780,142 | 4,358,999 | factored |
| interior | 8 | 64 | 36 | 18 | 136,322 | 200,308 | — | 136,322 | stream |
| interior | 12 | 147 | 97 | 29 | 1,360,808 | 1,498,202 | — | 1,360,808 | stream |
| interior | 16 | 262 | 190 | 38 | 7,053,885 | 6,670,384 | — | 6,670,384 | structured |
| interior | 20 | 411 | 313 | 47 | 52,257,986 | 20,159,322 | — | 20,159,322 | structured |

Structured elimination alone costs more on every nonempty original grid and on interior widths 8 and 12. For example, at dense width 20 the profile stage alone costs 11,087,158 operations, compared with 1,825,388 for the entire previous hybrid. It ties on the two empty sets and reduces counts on the four maximal grids and the two larger interior grids. The selected method reproduces the hybrid totals on all ten original grids and the two smaller interior ones. It uses fewer operations on the other six. There is no independent holdout sample for this selection rule. [pcc:unverified]

### Width 20 at maximal rank

| Stage | Hybrid | Structured | Direct | Factored |
|---|---:|---:|---:|---:|
| Construct quartic | 153 | 153 | 153 | 153 |
| Scan | 112,840 | 112,840 | 112,840 | 112,840 |
| Matrix or generators | 1,393,700 | 131,086 | — | — |
| Profile | 162,481,176 | 54,272,880 | — | — |
| Recovery | 48,475,418 | 24,829,708 | — | — |
| Root products | — | — | 8,196,775 | 775,632 |
| Pair traces | — | — | 523,013 | 523,013 |
| Degree-$w$ relations | — | — | 2,947,342 | 2,947,342 |
| Emit | 35,365 | 0 | 19 | 19 |
| **Total** | **212,498,652** | **79,346,667** | **11,780,142** | **4,358,999** |

Here the 724 surviving points attain the bound. All 79 minimal heads and their ordered tails match. The factored version uses about 2.05% of the baseline field operations. The interior width-20 case has 411 points and defect 313. The structured method uses 20,159,322 operations against 52,257,986 there. These are operation ratios on two specific quartics. They do not estimate an exponent or elapsed time. [pcc:unverified]

### Checks and a failed test

[Small controls](tests.rs) compare the full generator rows before elimination, the final basis and the selected branch with scalar elimination. They include all 15 degree-four leading monomials with and without lower terms, an empty set, a single triple root, four unusable shears in succession and scaled maximal examples. In the first implementation the cofactors were taken along a column instead of a row. The maximal test failed its lower-degree assertion at `4342a47db`. Commit `a3ab09e65` corrected the transpose before measurement and added the [companion matrix regression](direct.rs) in characteristics 2, 3, 5 and 7. Characteristics 2 and 3 apply only to this identity in the prime-field tests. The grid theorem itself requires at least five distinct field elements.

## Partial Lean proof map

[GridDisplacement.lean](GridDisplacement.lean) concerns the three identities at the center of the generator update. Over any field, with no distinctness or nonvanishing hypothesis on the two diagonal entries, the declarations in namespace `GridDisplacement` have these meanings.

| Declaration | Hypotheses and conclusion |
|---|---|
| `schur` | Given the original and pivot displacement equations at one position, derive the corresponding Schur displacement including its outer product. |
| `annihilate` | Given the pivot-column dot product relation in a finite coordinate space, subtracting the pivot multiple leaves a row annihilating the first generator column. |
| `recycle` | Given that zero dot product and one nonzero coordinate of the column, the updated dot product is the original dot product plus the specified outer product entry. |

From a prepared checkout of crypto-lean `d3eb3b2a661637f7ee708cb247935cafb0fb10e6`, use `lake env lean /absolute/path/to/GridDisplacement.lean`. The [local output](lean-axioms.txt) is from Lean 4.35.0 and Mathlib `cfc55fc58714a59dc06e6e79edc6d1d95140d3c2`. The printed audits list only standard foundations among `propext`, `Classical.choice` and `Quot.sound`. The local environment did not provide `lean4checker --fresh`. The [repository corpus](../../../tools/lean/registered-mathlib-sources-20261117.json) separately pins the adjacent Lean 4.35.0-rc4 project and Mathlib `021c46bdd042f67b538b9f9871d556a93713a9a9`.

The proof remains partial. The grid argument, trace identities, initial displacement representation, induction over the entire elimination, complexity bounds and correspondence to the Rust code have written arguments only. The three lemmas do not certify the complete algorithm. [pcc:unverified]

## Next question

At equality, the degree-$w$ walk now dominates. It visits a triangle of $O(w^2)$ triples to return only $4w-2$ traces. Can one compute all these traces and normal forms in $O(w^4\,\mathrm{polylog}\,w)$ operations by using the four boundary slices directly? For positive defect, can the generator updates and coefficient recovery be batched to go below $w^5$ without losing the ordered rank decisions? On the interior width-20 case those two stages cost 16,899,200 and 3,165,241 operations. Any follow-up should keep both panels and use new held-out grids to test the dispatch rule.
