# Exact reduced bases on the cubic multiset grid

A rectangular rank computation gives a worst-case exponent of about **1.872** in grid size. On these ten fixed inputs it costs more field operations than the quadratic baseline in six cases. The follow-up uses a bounded streaming algorithm whenever the solution set is small enough. It matches all coefficients, saves operations on the eight nonempty inputs and ties on the two empty ones. Every one of those ten runs selected streaming. [pcc:unverified]

This is a standalone finite-grid study. The executable handles the pinned prime-field fixtures and a synthetic test. The proof allows any field and a fixed polynomial of degree exactly four. No change to the production CLI is involved.

## Reproduce

Run `./verify.sh` here with Rust, Bash, GNU coreutils and sed. Tested with rustc 1.100.1, edition 2021. It checks source and coefficient hashes, compiles the standard-library Rust code with overflow checks, runs the tests, then recomputes and compares all four results tables byte for byte. No input download or dependency build is required.

- [Original protocol](protocol.txt) and [follow-up decision](refinement.txt). The latter was written after inspecting the initial panel. Both comparisons are exploratory and reuse related prefixes.
- [Frozen inputs](baseline/fixtures.tsv), [basis snapshots](baseline/basis/), [hashes](sources.sha256) and [reference stages](baseline/stages.tsv) come from the local quadratic experiment `s4-quadratic-20261212` at `11dd2deee09a893836ea0d11f36e1ba8598dd878`. The copy here makes that local commit unnecessary for replay.
- [Profile and reference counts](results.tsv), [breakdown](stages.tsv), [plot](report.pdf). [Hybrid counts](hybrid.tsv), [breakdown](hybrid-stages.tsv), [plot](hybrid.pdf).
- [Driver](main.rs), [matrix operations](matrix.rs), [streaming](stream.rs), [tests](tests.rs). Field arithmetic uses the same counters as the original. The prime and size limits in the example protect the fixed-width representation. Asymptotic statements concern the algorithm with adequate index and arithmetic ranges.

## Why the exponent is strictly below two

**Claim.** Let $D$ consist of $w\ge 5$ distinct elements of a field $K$. Put $N=\binom{w+2}{3}$. For any polynomial $Q$ of ordinary degree four in the three cubic coefficients, the reduced grevlex basis of the multiset grid cut out by $Q$ can be computed in

$$
O(N^{2\log_2(7)/3})=O(N^{2-\varepsilon}),\qquad
\varepsilon=2-\tfrac{2}{3}\log_2(7)\approx 0.12843005
$$

field operations. The result covers rank-deficient evaluations, arbitrary multiplicities of the three coordinates, and an empty zero set. One field inversion has unit cost in the theorem. With the exponentiation implementation, add $O(s\log p)$ field multiplications for $s$ surviving multisets over a prime field. The printed counts include these multiplications. This is a field-operation upper bound for the coefficient ideal. Bit complexity, an ordered-coordinate basis and comparisons with the CLI's fiber solver are outside its scope. [pcc:unverified]

The derivation combines [Buchberger–Möller evaluation](https://www.sciencedirect.com/science/article/pii/S0747717100904115), [rank-profile elimination](https://arxiv.org/abs/1112.5717) and [Strassen's seven products](https://doi.org/10.1007/BF02165411). These are established techniques. The argument below specializes them to the grid and accounts for this program's handling of rectangular matrices. There is no claim of priority.

### 1. Bound the matrix before eliminating

Represent a triple by $(u,v,r)=(x+y+z,xy+xz+yz,xyz)$. Equivalently its entries are the roots, counted with multiplicity, of $H(T)=T^3-uT^2+vT-r$. Distinct multisets give distinct monic cubics. For the fixed S₄ example, [the parent calculation](../s4_shared_grid_20261212/README.md) gives a quartic $Q$ in these variables. Its resultant and symmetric conversion use constant work independent of $w$.

Here is an independent interpolation argument. On $D$, let $\lambda_a$ be the degree-$(w-1)$ univariate Lagrange indicator at $a$. For a multiset of size three, add $\lambda_a(x)\lambda_b(y)\lambda_c(z)$ over its **distinct** orderings. This is its indicator, even with repeated coordinates, with no division by an orbit size. The polynomial is symmetric of individual degree below $w$. Its largest lexicographic monomial has exponents $i\ge j\ge k$. Subtracting the appropriate multiple of $u^{i-j}v^{j-k}r^k$ cancels that term and preserves the individual degree bound. Iterating expresses the indicator in ordinary coefficient degree below $w$. The number of such monomials is $N$, the dimension of the function space. Hence evaluation in degree below $w$ is an isomorphism.

The multiset-grid coordinate algebra is the product of $N$ fields. Modding out by $Q$ keeps exactly the $s$ factors where $Q$ vanishes. Evaluation on these factors has kernel the desired ideal $I$. A full scan constructs and filters the grid in $O(N)$ operations without any solution oracle.

Every monomial of degree $w$ agrees on this set with a lower-degree polynomial, so belongs to the leading ideal. The quartic head $M$ is also in the leading ideal. The number of standard monomials equals $s$, hence

$$
s\le \binom{w+2}{3}-\binom{w-2}{3}=2w^2-4w+4.
$$

No minimal leading generator has degree above $w$ or is a proper multiple of $M$. Retain the monomials through degree $w$, deleting just the proper multiples of $M$. Keeping $M$ itself leaves

$$
C=\binom{w+3}{3}-\binom{w-1}{3}+1=2w^2+3
$$

candidates. The optional pruning rule drops $u^iv^jr^k$ when $(i+1)(j+1)(k+1)>s+1$. Every proper divisor of a standard monomial or a minimal leading generator must be standard. This proves the rule, including for $s=0$. [pcc:unverified]

### 2. Find the greedy column profile without permuting monomials

Let $A$ be the matrix with one row per surviving multiset and one column per retained monomial in **increasing** grevlex order. The profile is the sequence of column indices at which the prefix rank increases. Dependence on smaller evaluations is equivalent to being a leading monomial of a polynomial in $I$. Skipped monomials are in the leading ideal, so their evaluations are already in the span of smaller ones. Induction in monomial order proves that the profile gives exactly the standard monomials. [pcc:unverified]

For any $m\times n$ input, the recursive factorization returns ordered profile $J$, row permutation $P$, lower trapezoid $L$ with a unit lower square top, and invertible upper triangle $U$ such that

$$
(PA)_{:,J}=LU.
$$

Zero rows or columns require no pivots. For a single column choose any nonzero entry, move its row first and divide the column by that pivot. A zero column contributes nothing.

For a split into consecutive left and right column blocks, factor the left block first. Write its rank as $a$, its selected columns after the row permutation as $\binom{L_0}{L_1}U_L$, and the permuted right block as $\binom{B_0}{B_1}$. The top blocks have $a$ rows. If $a=m$, return immediately. Otherwise compute

$$
X=L_0^{-1}B_0,\qquad R=B_1-L_1X .
$$

The map $b\mapsto b_1-L_1L_0^{-1}b_0$ has kernel exactly the left column span. Thus every right prefix adds precisely the rank of its residual prefix, even when leading columns are zero or dependent. Recurse on $R$ to get $J_R,P_R,L_R,U_R$. Append the shifted right indices to the left indices. Apply $P_R$ to the bottom rows of the previous permutation and combine

$$
L=\begin{pmatrix}L_0&0\\P_RL_1&L_R\end{pmatrix},\qquad
U=\begin{pmatrix}U_L&X_{:,J_R}\\0&U_R\end{pmatrix}.
$$

Block multiplication verifies the invariant. No column pivoting or assumption about generic leading minors is involved. [pcc:unverified]

### 3. Recover the reduced coefficients

The nonpivot candidates whose immediate monomial predecessors are all pivots are precisely the minimal generators of the leading ideal. For their evaluation columns $B$, use just the top $a=|J|$ permuted rows to solve

$$
L_{0}Y=(PB)_{0},\qquad UZ=Y .
$$

Every column of $B$ lies in the selected span, and those top rows determine the unique coefficients. Consequently $A_{:,J}Z=B$ on **all** rows. Greedy order implies that a head uses only earlier pivots, since dependence on earlier columns was already true when that head appeared. Emit each head minus its combination of pivot monomials. The output is monic, every head is minimal and every tail is standard. This is exactly the reduced basis, with no further polynomial divisions. The empty solution set gives a matrix with zero rows, empty profile and the single relation $1$. If there are redundant rows the same argument uses the independent top rows.

### 4. Charge the actual rectangular recursion

Put $\omega=\log_2 7>2$. For an $a\times b$ by $b\times c$ product let $t=\min(a,b,c)$. A zero dimension needs no field arithmetic. The other products use

$$
O\!\left((ab+bc+ac)t^{\omega-2}\right)
$$

operations. Indeed, recursively split the even part in all three dimensions, forming seven half-size products. An odd inner index contributes one outer product, an odd output row a row of dot products, and an odd output column the remaining column entries. All additions and these disjoint fringes cost $O(ab+bc+ac)$ per node. At level $j$ the total is at most a constant times $(ab+bc+ac)(7/4)^j$. Depth is at most $\log_2 t$ up to a constant. The fixed cutoff of 32 permits the same bound at the leaves. Rectangles are never padded to the original square size.

A triangular solve of order $k$ with $b$ right-hand sides splits its rows in half. Each of the two subsolves uses the same $b$, and the update is a product with two dimensions at most $k$ and one at most $b$. Thus a node costs $O((k+b)k^{\omega-1})$ outside its children. The sum over levels converges geometrically because $2/2^{\omega-1}<1$. The solve costs $O((k+b)k^{\omega-1})$. The upper solve reuses pivot inverses.

A profile node with $m$ rows and $n$ columns costs $O((m+n)n^{\omega-1})$ outside recursion. Its triangular solve has order at most $n$ and the residual update has only one dimension possibly larger than $n$. The children split the columns roughly in half and have at most $m$ rows. At depth $j$ there are at most $2^j$ nodes of width at most $\lceil C/2^j\rceil$. Bounding their row counts by $s$ gives a convergent sum bounded by $O((s+C)C^{\omega-1})$. This also covers columns of zeros and rank-deficient subblocks.

With $s,C=O(w^2)$, the profile and the two recovery solves cost $O(w^{2\omega})$. Enumerating exponent triples takes $O(w^3)$ index steps. The scan takes $O(N)$ field operations, powers and matrix take $O(ws+Cs)$ and emission needs at most $O(Cs)$ negations. There are at most $s$ inversions. This proves the stated bound since $N=\Theta(w^3)$. No empirical scaling assumption enters the derivation. [pcc:unverified]

### 5. Spend the same asymptotic budget on a smaller calculation

Write $g$ for the number of minimal heads. Use streaming when

$$
s^3\le 7^{\lfloor\log_2 C\rfloor}\le C^\omega.
$$

The switch uses checked integers and defaults to recursion on overflow. It does not predict which algorithm is cheaper on any particular input.

Process candidates in the same order, starting at $1$. Skip those with any nonstandard immediate predecessor. For each remaining nonconstant candidate, multiply one cached, unreduced parent vector by the corresponding variable pointwise. Retain raw vectors only for standards. Reduce a copy by normalized pivot vectors in order of discovery, performing identical operations on its formal monomial combination. A pivot vector is zero at all earlier pivot positions. Each subtraction therefore clears one position without undoing an earlier step. A nonzero remainder supplies a new pivot. A zero remainder expresses the current head in terms of earlier standards with coefficient one on the head. The predecessor test above makes this exactly the desired basis.

There are $s+g$ visits, including the constant. Each nonconstant visit is a variable times a standard monomial, so $s+g-1\le 3s$. Building the vectors requires exactly $s(s+g-1)$ products. Each visit uses at most $s$ pivots and each update touches $O(s+1)$ entries, including formal coefficients. Thus the additional work including output is $O(1+s^3)$. The switch keeps the worst-case bound from section 4. When $s=0$ only the constant is visited and it gives the unit ideal. [pcc:unverified]

## Measured field operations

One unit is an executed field addition, subtraction or multiplication. Inversion is recorded separately. Products used by exponentiation are included exactly once. Tests, hash checks, copying, indexing, allocation and comparisons are outside the field count. The baseline combines elimination and emission, so streaming reports the same combined stage. All arms include constructing the quartic, enumeration and output. Here $s$ counts retained multisets, $g$ counts minimal heads and the final column compares the hybrid to the baseline.

| Fixture | Width | $s$ | $g$ | Baseline | Profile | Pruned | Hybrid | Saved |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| dense | 8 | 24 | 15 | 32,151 | 32,674 | 35,403 | 25,695 | 20.08% |
| dense | 12 | 75 | 24 | 415,796 | 626,050 | 548,709 | 369,071 | 11.24% |
| dense | 14 | 124 | 30 | 1,637,589 | 2,049,557 | 1,956,538 | 1,533,305 | 6.37% |
| dense | 16 | 126 | 30 | 1,749,728 | 2,723,289 | 2,448,324 | 1,604,072 | 8.32% |
| dense | 20 | 132 | 29 | 2,078,432 | 2,555,274 | 3,534,613 | 1,825,388 | 12.17% |
| empty | 8 | 0 | 1 | 17,681 | 17,681 | 17,681 | 17,681 | 0.00% |
| empty | 12 | 0 | 1 | 44,117 | 44,117 | 44,117 | 44,117 | 0.00% |
| mixed | 8 | 2 | 3 | 18,356 | 18,342 | 17,784 | 17,750 | 3.30% |
| mixed | 16 | 5 | 6 | 100,124 | 100,084 | 93,874 | 93,619 | 6.50% |
| mixed | 20 | 33 | 15 | 293,283 | 425,924 | 374,888 | 226,293 | 22.84% |

Both recursive variants cost more on **every dense row and mixed width 20**. Both tie on the empty sets and save operations at mixed widths 8 and 16. The divisor test is correct but changes where the recursive blocks split. On dense width 20 it removes 196 columns, yet the profile costs 1,056,955 more operations than with all candidates. Recursive multiplication is exercised on the panel. The counts of seven-product nodes are recorded even when zero. [pcc:unverified]

### Dense width 20 in detail

Here $p=23$, $t=0$, $N=1{,}540$, $s=132$ and $g=29$. Each method performs 132 inversions. Candidate selection takes zero field operations.

| Stage | Baseline | Profile | Pruned | Hybrid |
|---|---:|---:|---:|---:|
| Quartic | 2,318 | 2,318 | 2,318 | 2,318 |
| Scan | 128,240 | 128,240 | 128,240 | 128,240 |
| Matrix | 274,164 | 274,164 | 196,548 | 21,120 |
| Eliminate and emit together | 1,673,710 | — | — | 1,673,710 |
| Profile | — | 1,596,128 | 2,653,083 | — |
| Recover | — | 551,684 | 551,684 | — |
| Emit | — | 2,740 | 2,740 | — |
| **Total** | **2,078,432** | **2,555,274** | **3,534,613** | **1,825,388** |

Comparing the profile alone with baseline elimination would miss the cost of solving for the coefficients. The hybrid saves 253,044 products by generating only 160 nonconstant columns of length 132. The driver asserts that the remaining counts agree with the baseline for every streamed fixture. These measurements give no estimate of the crossover for the recursive method. [pcc:unverified]

### Verification and limitations

All arms compare the full ordered exponent and coefficient lists against the same ten snapshots. The recursive arms also multiply every recovered combination back into the original evaluation matrix. The small matrix tests exhaust binary matrices of shapes $3\times4$ and $4\times3$, compare every prefix with independent scalar elimination, check the two factors and reconstruct all columns. An early error in the test reference undid pivot normalization when no row swap was needed. The stationary pivot regression over $\mathbb F_5$ covers that case. Tests include odd rectangular products, empty shapes and repeated roots. [pcc:unverified]

For a separate stress test let $Q=H(0)H(1)H(2)H(3)$ on $D=\{0,\ldots,7\}$ over $\mathbb F_{11}$. Exactly the multisets meeting the first four elements survive. Thus $s=120-20=100$, and $100^3>7^7$ forces recursion. The test compares that branch and streaming with scalar elimination. This is a correctness case outside the measured panel. Three structural steps have partial formalization. [pcc:unverified]

### Partial Lean proof map

[OrderedProfile.lean](OrderedProfile.lean) treats the chosen columns after the row permutation as a linear map from coefficients to pairs of row blocks. Its top part $T$ is a linear equivalence and the bottom part $B$ is an arbitrary linear map. For the left recursion, $T=L_0U_L$ and $B=L_1U_L$, giving $BT^{-1}=L_1L_0^{-1}$. The hypotheses allow trivial spaces, any field and an arbitrary set of earlier columns.

| Declaration in GridProfile | Locally checked statement |
|---|---|
| `kernel` | Subtracting the bottom prediction from the top solve gives zero exactly on the chosen column span. |
| `prefixDecision` | Membership in that span plus the earlier right span is equivalent to membership in the span of the earlier residuals. |
| `recover` | For a target in the chosen span, matching every row is equivalent to having the unique coefficients obtained from the top rows. |

The partial check does not yet derive $T$ from the recursive implementation, identify the selected monomials with a Gröbner staircase, prove the grid interpolation theorem or formalize the operation recurrences. Those steps have written arguments above. No formal verification of the Rust code is claimed. [pcc:unverified]

For local replay use a prepared checkout of crypto-lean at `d3eb3b2a661637f7ee708cb247935cafb0fb10e6` with Lean 4.35.0 and Mathlib `cfc55fc58714a59dc06e6e79edc6d1d95140d3c2`. Run `lake env lean /absolute/path/to/OrderedProfile.lean` there. The [local output](lean-axioms.txt) lists only `propext`, `Classical.choice` and `Quot.sound` for all three declarations. The separate [repository corpus](../../../tools/lean/registered-mathlib-sources-20261117.json) uses the adjacent Lean 4.35.0-rc4 toolchain pin and Mathlib `021c46bdd042f67b538b9f9871d556a93713a9a9` in `lakefile.toml`. The local environment did not provide `lean4checker --fresh`.

## Next question

Can the quartic and grid structure bring the worst case down to $O(N^{5/3}\,\mathrm{polylog}\,N)$ with an executable algorithm? Start with the high-rank family $Q=\prod_{d\in E}H(d)$ for four distinct grid entries. It attains the bound on $s$ since exactly $\binom{w-2}{3}$ multisets avoid $E$. Here the dimension already determines the standard monomials. Try constructing the degree-$w$ relations directly, then tackle the missing pivots when the dimension drops. Freeze this hybrid as the comparator and report any restricted result separately from the arbitrary quartic case.
