# The sharp leading term of the positive defect

Let $D$ consist of $w$ distinct elements of an arbitrary field. Each multiset of three elements of $D$, allowing repetition, gives a different coefficient triple

$$
(u,v,r)=(x+y+z,xy+xz+yz,xyz).
$$

Write $H(d)=d^3-ud^2+vd-r$, so $H(d)=(d-x)(d-y)(d-z)$. For **any** polynomial $Q(u,v,r)$ of total degree exactly four, let $s$ count the multisets where it vanishes. Put $N(w)=\binom{w+2}{3}$ and $\delta=N(w)-N(w-4)-s=2w^2-4w+4-s$. The [grid dimension argument](../s4_grid_boundary_20261212/README.md) gives $\delta\ge0$ for $w\ge5$.

**Theorem.** For $w\ge13$, exactly one of the following holds. [pcc:unverified]

- The defect is zero. Up to a nonzero scalar, $Q$ is a product of four $H(d)$ for distinct $d\in D$, or, in characteristic two, $(uv+r)H(a)H(b)$ with distinct $a,b\in D$.
- The defect satisfies $3\delta\ge w(w-12)$.

Thus no family with unbounded widths can have positive defect $o(w^2)$. The constant $1/3$ in the leading term cannot be raised, even over prime fields. The threshold 13 and the linear error are sufficient bounds. Their optimality is open here. This settles the small-defect question in [PR #2734](https://github.com/isogeny-labs/cryptanalysis/pull/2734). It does not preclude gains from special factors at quadratic defect. [pcc:unverified]

## Remove complete root slices

Let $A$ be the set of all $d\in D$ for which $H(d)$ divides $Q$ **as a polynomial**. These linear factors are pairwise nonassociate since their coefficients of $r$ agree and those of $v$ distinguish them. Divide once for each distinct factor to obtain $R$. Put $h=|A|$, $t=4-h$, $E=D\setminus A$, $n=w-h$. All multisets meeting $A$ are accounted for. If $s'$ counts the remaining zero multisets of $R$, then

$$
\delta=B_t(n)-s',\qquad B_t(n)=N(n)-N(n-t).
$$

In particular $h=4$ gives equality. Assume $1\le t\le4$. No $H(d)$ with $d\in E$ divides $R$. Repeated factors at removed nodes do not affect this condition.

Write $F(x,y,z)=R(x+y+z,xy+xz+yz,xyz)$. This substitution is injective and sends total degree to individual degree in each root. Indeed the leading term in lexicographic order of $u^i v^j r^k$ after substitution is $x^{i+j+k}y^{j+k}z^k$ with coefficient one. These exponents distinguish every input monomial, and symmetry gives the other two individual degrees.

For $d\in E$ the polynomial $F(d,y,z)$ cannot vanish identically. The kernel of this substitution on the coefficient ring is exactly $(H(d))$. Eliminate $r=d^3-d^2u+dv$. The remaining $u,v$ are obtained from $y+z,yz$ by an invertible affine substitution and are algebraically independent. This reasoning is formal over the field, regardless of its size.

## Bound the ordered fibers

Write $O$ for the number of ordered zero triples on $E$. For fixed $x$, at most $t$ values of $y$ make the polynomial in $z$ identically zero, by taking any nonzero coefficient in $z$ and bounding its roots. All other fibers have at most $t$ entries. As $n\ge t$,

$$
O\le n\big(tn+(n-t)t\big)=2tn^2-t^2n.
$$

The estimate also holds with $t$ replaced by the actual degree of any residual polynomial with no remaining root slice.

### The linear case needs a sharper estimate

For $R=a+bu+cv+dr$, the equation at fixed $x$ is

$$
A+B(y+z)+Cyz=0,\qquad (A,B,C)=(a+bx,b+cx,c+dx).
$$

If $AC-B^2\ne0$, the two coefficients in $z$ cannot both vanish for any $y$. Thus there are at most $n$ solutions. At an exceptional $x$ the preceding bound gives at most $2n-1$. Unless the determinant is identically zero it has at most two roots, giving

$$
O\le n^2+2(n-1).
$$

An identically zero determinant gives $ac=b^2$, $ad=bc$, $bd=c^2$. If $d=0$, these force $c=b=0$, contradicting degree one. Otherwise $d^2 F=(dx+c)(dy+c)(dz+c)$. Its root $-c/d$ is outside $E$ by the slice condition. There are no solutions, and the same estimate applies. No divisions by two or three are used.

## Return to multisets

Suppose first that $F(x,x,z)$ is a nonzero polynomial. Its individual degrees are bounded by $2t$ and $t$. It vanishes on at most $3tn$ ordered pairs by the same fiber argument. Write $P$ for that pair count and $L$ for the count with all three entries equal, which is at most $n$. Then

$$
6s'=O+3P+2L.
$$

Indeed the three multiset types contribute $(6,0,0)$, $(3,1,0)$ or $(1,1,1)$ to $(O,P,L)$. This is integer counting in every characteristic. Subtracting the upper bounds from $6B_t(n)$ gives the following lower bounds. [pcc:unverified]

| $t$ | $6B_t(n)$ | Lower bound on $6\delta$ |
|---:|---:|---:|
| 1 | $3n^2+3n$ | $2n^2-10n+2$ |
| 2 | $6n^2$ | $2n^2-16n$ |
| 3 | $9n^2-9n+6$ | $3n^2-29n+6$ |
| 4 | $12n^2-24n+24$ | $4n^2-46n+24$ |

## When the entire repeated-root locus vanishes

If $F(x,x,z)=0$ identically then the three pair differences divide $F$ by symmetry. Write $V=(x-y)(x-z)(y-z)$. In odd characteristic or characteristic zero, $F/V$ is alternating and vanishes on each diagonal, so $V^2$ divides $F$. Since its individual degree is four, $t=4$ and $F$ is a scalar multiple of $V^2$. There are exactly $n^2$ repeated multisets, specified uniquely by the repeated entry and the other entry including the all-equal case.

In characteristic two, $V=uv+r$ and $F/V$ is symmetric with individual degree $t-2$. A symmetric polynomial of individual degree $j$ comes from a coefficient polynomial of total degree $j$. Cancel successive lexicographically largest terms $x^\alpha y^\beta z^\gamma$ using $u^{\alpha-\beta}v^{\beta-\gamma}r^\gamma$. The individual bound is preserved and the finite set of possible terms ensures termination. Therefore $R$ is divisible by $uv+r$. For $t=2$ this gives the other maximal pattern, since $B_2(n)=n^2$. For $t=3,4$ the quotient still has no root slice on $E$.

All repeated multisets contribute $n^2$. Every additional multiset gives six ordered zeros of the quotient. For $t=3$ use the sharpened linear bound. For $t=4$ use the quadratic bound, which also covers the odd-characteristic case with zero additional multisets. Thus

| $t$ | Upper bound on $6s'$ | Lower bound on $6\delta$ |
|---:|---:|---:|
| 3 | $6n^2+n^2+2(n-1)$ | $2n^2-11n+8$ |
| 4 | $6n^2+4n^2-4n$ | $2n^2-20n+24$ |

In every row of both tables substitute $n=w-4+t$. Subtracting $2w(w-12)$ from the lower bounds gives, in order, $2w+50$, $40$, $w^2-11w+38$, $2w^2-22w+24$, $9w+21$ and $4w+24$. All are positive for $w\ge13$. This proves the dichotomy. The argument works for nonreduced quartics, including powers in small characteristic. [pcc:unverified]

## An infinite family attaining the leading constant

Take $D=\mathbb F_p$ for primes $p\ge7$ and $Q=H(0)H(1)H(2)u$. After removing the three marks we count zero sums on the remaining $p-3$ values. There are $p^2$ ordered solutions before exclusions. Fixing one coordinate to a forbidden value gives $9p$ incidences. Fixing two gives 27 pair intersections. The only triple intersection is $(0,0,0)$ because the sum of three forbidden entries is at most six. Hence $O=p^2-9p+26$. On the repeated diagonal $z=-2x$ the excluded $x$ are $0,1,2,-1/2,-1$, all distinct, giving $P=p-5$. There are no surviving all-equal triples. Consequently

$$
s'=(p^2-6p+11)/6,\qquad
\delta=(2p^2-9p+7)/6 .
$$

This is positive and $\delta/p^2\to1/3$. It also gives an infinite class with three complete root slices and quadratically many residual solutions. [pcc:unverified]

## Verification

The [test protocol](protocol.txt) was committed at `276a502fd`. Run `./verify.sh` with Bash and Rust edition 2021. The script builds and runs [the five Rust tests](gap.rs) through `exp build` on the shared host, using checked overflow. The local compiler was rustc 1.100.1. These are deterministic algebra checks. There are no performance measurements at this milestone.

- Direct evaluation visits the sorted triples including repetitions. Separately, the factor test substitutes $r=d^3-d^2u+dv$ in the formal polynomial and checks the remainder coefficient by coefficient. With exactly two marks in characteristic two it compares the original quartic to the exceptional form up to scale.
- On the full fields of orders 8, 9, 13, 16 and 27 the tests cover all 27,615 projective quartics with one or two terms across these fields. There are $15+405(q-1)$ per field. The second family takes the first three domain entries as marks and exhausts all $q^3+q^2+q$ projective nonconstant affine linear residuals per field, 28,589 in total. An independent ordered calculation solves for the third root and checks the two fixed counts. At widths below 13 the tests check the dimension bound and sufficiency of the maximal patterns, without assuming their necessity. [pcc:unverified]
- Other tests cover every multiset of four marks at widths eight and nine, nonmonic scalings, repeated factors, the discriminant, characteristic-two products, restricted domains and the formula for the matching family for the 15 primes from 7 through 61.
- The initial run at `7e9fbe5b5` failed in `every_linear_residual`. That test applied the residual bound before removing a fourth root slice. At `d7639ee8f` it checks the exact fourth-factor counts $O=n^3-(n-1)^3$, $P=2n-1$, $L=1$ separately. All five tests then passed with the original input families. [pcc:unverified]

## Partial Lean proof map

[GridGap.lean](GridGap.lean) checks the following steps in namespace `GridGap`.

| Lemma | Hypotheses and conclusion |
|---|---|
| `fibers` | With at most $t$ exceptional indicators in a row and the stated regular and exceptional caps, the row sum is at most $2tn-t^2$. |
| `orbits` | The three orbit sizes and their fixed counts give the integer identity for $6s'$. |
| `singular` | In any commutative ring, two determinant coefficient identities imply the factorization after clearing $d^2$. |
| `gap` | Given the residual degree, width condition and the indicated ordered and fixed-count bounds in the ordinary or repeated case, the integer inequality for the defect follows. |

Run `lake env lean /absolute/path/to/GridGap.lean` in a prepared checkout of crypto-lean `d3eb3b2a661637f7ee708cb247935cafb0fb10e6` with Lean 4.35.0 and Mathlib `cfc55fc58714a59dc06e6e79edc6d1d95140d3c2`. The initial local build lacked the import for `Finset.sum_mul`. The checked file imports that module and the [axiom output](lean-axioms.txt) lists only `propext`, `Classical.choice` and `Quot.sound`. The separate [corpus](../../../tools/lean/registered-mathlib-sources-20261117.json) pins Lean 4.35.0-rc4 and Mathlib `021c46bdd042f67b538b9f9871d556a93713a9a9`. The local environment lacks `lean4checker --fresh`.

The polynomial and symmetry arguments yielding those census hypotheses, their interpretation as counts of actual multisets, the maximal patterns and the sharpness family have written proofs only. The Rust comparisons cover finite cases. Neither is a formalization of the full theorem. [pcc:unverified]
