# Four slices for a maximal cubic multiset grid

For the coefficient-grid ideal defined in [the previous study](../s4_grid_relations_20261212/README.md), the maximal case admits a deterministic **$O(w^4)=O(N^{4/3})$** field-operation algorithm, including coefficient recovery and output. The key step is polynomial division by a single monomial in a free module. No root, discriminant or grid coordinate has to be invertible. This bound concerns the maximal branch. At positive defect this first comparison calls the previous algorithm unchanged. [pcc:unverified]

## Hypotheses and output

Let $D$ have $w\ge 5$ distinct elements of any field $K$ and $N=\binom{w+2}{3}$. A multiset of three entries $x,y,z$ is encoded by $(u,v,r)=(x+y+z,xy+xz+yz,xyz)$ and the monic cubic $H(T)=T^3-uT^2+vT-r$. Write $P(T)=\prod_{d\in D}(T-d)$. The ideal is the vanishing ideal of the coefficient grid plus a degree-four polynomial $Q(u,v,r)$. Let $M=u^\alpha v^\beta r^\gamma$ be the grevlex leading monomial of $Q$ for $u>v>r$.

The full grid has $N$ different coefficient points by unique factorization. Its function algebra is the product of $N$ copies of $K$. For each multiset sum the products of univariate Lagrange indicators over its distinct orderings. This symmetric indicator has individual degree below $w$. Any symmetric polynomial of that individual degree has coefficient degree below $w$. Indeed cancel its largest lexicographic term of exponents $a\ge b\ge c$ using $u^{a-b}v^{b-c}r^c$, preserving the individual bound. There are exactly $N$ coefficient monomials of degree below $w$, so they evaluate isomorphically on the full grid.

Quotienting by $Q$ retains the $s$ points where it vanishes. A scan finds these in $O(w^3)$ field operations. The leading ideal contains $M$ and every degree-$w$ monomial, so

$$
s\le s_*=N-\binom{w-2}{3}=2w^2-4w+4 .
$$

If equality holds the degree-below-$w$ monomials outside $(M)$ are exactly the standard monomials by dimension. Thus the minimal heads consist of $M$ and the $4w-2$ degree-$w$ monomials outside $(M)$. This reasoning uses the observed cardinality only. It applies to any quartic attaining equality. No classification of those quartics is needed.

## A trace for each head

Work **before** imposing $Q$ in the free rank-three algebra $K[u,v,r][T]/(H)$. Set $A=u-T$, $B=T^2-uT+v$ and

$$
S_{jk}=P(T)A^j B^k,\qquad
L=\prod_{d\in D}(B-dA+d^2),\qquad C=\prod_{d\in D}(-H(d)).
$$

For $i+j+k=w$ form

$$
F_{ijk}=\operatorname{Tr}(S_{jk})-[i=0]\operatorname{Tr}(LT^k)+[k=w]C.
$$

Trace on $a+bT+cT^2$ is $3a+ub+(u^2-2v)c$. Over independent roots, trace sums the three substitutions, and at $T=x$ we have $A=y+z$, $B=yz$, $L=P(y)P(z)$. The trace therefore gives a polynomial identity over the integers that specializes even to repeated roots and characteristics two and three. The three summands vanish on the grid.

Every summand has individual root degree at most $w$. For the coefficient of $x^w$, the trace's $T=x$ term contributes $(y+z)^j(yz)^k$, precisely the coefficient in $u^iv^jr^k$. Contributions from the other two terms can occur only for $i=0$. They equal $P(y)z^k+P(z)y^k$ and are subtracted by the pair trace. Its remaining term contributes only for $k=w$, when $C$ cancels it. By symmetry the difference from $u^iv^jr^k$ has individual degree below $w$, hence coefficient degree below $w$.

For each required head, normalize just this difference modulo $Q$ and restore the head with coefficient one. The normalized difference consists of standard monomials. Together with the monic normalization of $Q$, the resulting relations have exactly the minimal heads, hence are the reduced grevlex basis. This last conclusion uses $s=s_*$.

## Walking the boundary

A degree-$w$ head outside $(M)$ has $i<\alpha$ or $j<\beta$ or $k<\gamma$. This is a union of four slices since $\alpha+\beta+\gamma=4$. Skip duplicates at intersections. A slice at fixed $j$ or fixed $k$ needs only successive multiplications by $B$ or $A$. At fixed $i$ start at $(j,k)=(0,w-i)$ and move diagonally. In the cubic algebra

$$
TB=r,\qquad T S_{jk}=r S_{j,k-1}\quad(k>0).
$$

All three polynomial coordinates of $T S_{jk}$ are therefore divisible by $r$. Multiplication by $r$ is injective on the free module since $r$ is an indeterminate over the field. Decrement the $r$ exponent of every term, then multiply by $A$ to get $S_{j+1,k-1}$. The program asserts this exact divisibility on every step. No field division occurs. Premature reduction by a quartic containing a factor $r$ could lose the information needed for this operation.

All starts and transitions together require $O(w)$ sparse companion steps. Building $P(T),L,C$ and walking the pair trace take another $O(w)$ such steps. Every intermediate has coefficient degree $O(w)$ by the constant-degree companion formulas, so even a dense triple has $O(w^3)$ entries. A step takes $O(w^3)$ field operations. At output, decreasing grevlex reduction of each tail visits each of $O(w^3)$ possible terms at most once. Each visit creates at most 34 smaller terms. There are $O(w)$ tails and $O(w^3)$ output coefficients in total. This gives $O(w^4)$ field operations including construction, the rank test, coefficient reduction and output. A single inversion normalizes $Q$, with the exponentiation products also counted in the prime-field example. Ordered maps can add logarithmic indexing overhead outside the field model. The prototype retains the unreduced tails until emission, so it uses at most $O(w^4)$ words. [pcc:unverified]

## Reproduction and measurements

Use `./verify.sh` from this directory with Rust (edition 2021), Bash and GNU coreutils. On the shared host this uses `exp build` and `exp compute`. The Rust prototype operates on the pinned primes and bounded fixture sizes with overflow checks. [Protocol](protocol.txt), [frozen hashes](inputs.sha256) and [fresh inputs](heldout.tsv) were committed at `ee11b2d35` before the comparison. Original inputs come from [PR #2730](https://github.com/isogeny-labs/cryptanalysis/pull/2730) at `c0b929087dd0ab32f618398bf10596d5a1c1207a`. The driver calls those original Rust kernels, replays all 18 previous stage counts and checks the older ten basis snapshots. It compares every ordered coefficient, evaluates the relations at all surviving grid points and also runs independent scalar elimination at width eight.

One counted operation is an addition, subtraction or multiplication actually executed. Inversions are marked separately, and their exponentiation products count once. There are no timing comparisons. Selection uses the observed number of points. Verification, allocation, data movement, indexing and comparisons are excluded. Input prefixes within each family are correlated and deterministic. All family names, including marked and unmarked, refer to the formulas in the protocol. Marked includes zero among the four required nodes. Unmarked leaves zero outside that set.

[All totals](results.tsv) · [All stages](stages.tsv) · [One-page comparison](report.pdf)

| Panel | Family | Width | Surviving | Previous | Slices | Saved |
|---|---|---:|---:|---:|---:|---:|
| Original | maximal | 8 | 100 | 99,702 | 51,551 | 48.29% |
| Original | maximal | 12 | 244 | 549,880 | 292,304 | 46.84% |
| Original | maximal | 16 | 452 | 1,782,664 | 1,020,785 | 42.74% |
| Original | maximal | 20 | 724 | 4,358,999 | 2,643,742 | 39.35% |
| Held out | marked | 8 | 100 | 91,302 | 48,805 | 46.55% |
| Held out | marked | 12 | 244 | 486,636 | 259,727 | 46.63% |
| Held out | marked | 16 | 452 | 1,577,085 | 914,620 | 42.01% |
| Held out | marked | 20 | 724 | 3,869,396 | 2,402,870 | 37.90% |
| Held out | marked | 24 | 1,060 | 7,993,300 | 5,249,490 | 34.33% |
| Held out | unmarked | 8 | 100 | 91,907 | 48,672 | 47.04% |
| Held out | unmarked | 12 | 244 | 563,468 | 281,041 | 50.12% |
| Held out | unmarked | 16 | 452 | 1,915,863 | 1,121,043 | 41.49% |
| Held out | unmarked | 20 | 724 | 4,783,885 | 3,161,468 | 33.91% |
| Held out | unmarked | 24 | 1,060 | 10,004,874 | 7,305,296 | 26.98% |

All four original maximal cases and all ten held-out maximal cases cost fewer operations. The other 14 original and ten held-out cases ran the unchanged branch and tied. No regressions appeared in the totals. At width 24 the final reduction and emission cost 3,014,419 operations on marked and 4,930,837 on unmarked. They are now the largest stage. The field-count ratios do not establish an asymptotic exponent. [pcc:unverified]

[Controls](tests.rs) include a repeated-root grid, scaled quartics and the 15 possible degree-four heads. The comparisons in characteristics two and three deliberately reuse entries to check polynomial identities over the small prime fields. They test neither the size of the grid nor maximality for those root lists. The theorem permits any field with enough distinct nodes, including extensions. An initial build failed under `-Dwarnings` because the earlier stream eligibility helper was unused. The ten-snapshot branch replay now checks that earlier decision explicitly.

## Partial Lean proof map

[GridBoundary.lean](GridBoundary.lean) models the three companion operations by maps on triples over a commutative ring. In namespace `GridBoundary`, `root_pair` proves the scalar product identity, `exact_shift` gives uniqueness of the quotient given injectivity of scalar multiplication by $r$, and `commute` shows the two companion maps commute. [pcc:unverified]

For local replay use `lake env lean /absolute/path/to/GridBoundary.lean` in a prepared checkout of crypto-lean `d3eb3b2a661637f7ee708cb247935cafb0fb10e6` with Lean 4.35.0 and Mathlib `cfc55fc58714a59dc06e6e79edc6d1d95140d3c2`. The [audits](lean-axioms.txt) list only `propext` and `Quot.sound`. The separate [repository corpus](../../../tools/lean/registered-mathlib-sources-20261117.json) pins Lean 4.35.0-rc4 with Mathlib `021c46bdd042f67b538b9f9871d556a93713a9a9`. The local environment lacks `lean4checker --fresh`. The polynomial-ring specialization of injectivity, the full grid and trace argument, operation bound and correspondence with Rust have written proofs only.

## Next question

Can a change of variables make the degree blocks simple enough for fast matrix multiplication at positive defect? Try computing rank in coordinates where one variable has fourth power as the quartic head, then converting the pivot decisions to the original order one degree at a time. Computing the full product of both dense transformations would lose the intended bound.
