---
title: "How much can grouping pairs save?"
subtitle: "An exact cover bound for ordered triples"
---

# Two costs, two tight bounds

With 27 indices, grouping up to 16 pairs per certificate reduces the
minimum from **169 individual pair exclusions to 16 grouped exclusions**.
Writing out the pair lists still takes **at least 169 entries**, even if
we allow arbitrary grouping. A compact symbolic check may avoid that cost.
The [Lean proof](MultiPair.lean) establishes these bounds for all base sizes
$B\ge3$ and all integer widths $h\ge1$ under the definitions below.

![Packing and construction on the largest fresh case](cover.pdf)

# What a certificate can exclude

An increasing triple $0\le i<j<k<B$ has normalized coordinates
$(x,y,z)=(i,j-1,k-2)$ with $0\le x\le y\le z\le B-3$. A guard selects one
projection, $XY$, $XZ$ or $YZ$, and a set of pairs. It covers a triple
exactly when its projection belongs to that set. A proof may mix projections
and overlap its guards. We assume every increasing triple must be covered.

For the **guard count**, each guard's pairs must be distinct modulo $h$
in their two coordinates jointly. Each guard can thus name up to $h^2$
pairs. For the **entry count**, we drop this restriction and count all
listed pairs with multiplicity. Let $n=\lfloor(B-3)/h\rfloor+1$ and
$C(n)=\lfloor(n+1)^2/4\rfloor$. The two minima are $C(n)$ guards and
$C(B-2)$ entries. The guard bound is quadratic for fixed width. Setting
$h$ near $\sqrt B$ makes it linear. The explicit entry bound stays quadratic.

# Why the bounds match

**Packing.** Take every normalized arithmetic progression
$(ah,(a+d)h,(a+2d)h)$ with $a,d\ge0$ and $a+2d<n$. Zero differences are
essential because the original triple was strictly increasing before the
coordinate shift. All projected values have residue zero. A legal guard
can accept only one such projected pair. Any two positions and their values
determine the progression. Summing $n-2d$ over $0\le2d<n$ gives $C(n)$.

**Construction.** Divide the normalized coordinates by $h$ and round down
to obtain $u\le v\le w<n$. If $2v<n$, use an $XY$ tile labeled $(u,v)$.
Otherwise use a $YZ$ tile labeled $(v,w)$. Each tile fixes both quotients
so residues recover the original pair. The first tile corresponds to the
progression $(u,v,2v-u)$ and the second to $(2v-w,v,w)$. Each progression
generates one tile, giving exactly the lower bound. The search also tests
the other central cut when the two choices tie.

**Explicit lists.** Expand every entry into a singleton guard and apply the
first bound at $h=1$. This allows arbitrary batches, repeated pairs, and
different choices of slots. Conversely use the construction at $h=1$ and
list one pair per guard. This is an optimum for explicit entries, with no
assumption about how expensive it is to verify one. The two optima need
not be achieved by the same tiling on every input.

## Three ways to group pairs

Fix residues $r,s$ and let $a,b$ be the label of a guard. A quotient pair
$(q_1,q_2)$ denotes the point $(h q_1+r,h q_2+s)$. The following maps all
obey the restriction. Remove points outside the ordered pair domain.

| Family | Quotient pair | What varies |
|:--|:--|:--|
| Rectangle | $(a,b)$ | independent coordinates |
| Shear | $(a,(b+r)\bmod n)$ | second block depends on first residue |
| Nonlinear | $(a,(b+rs)\bmod n)$ | both residues interact |

The proof permits **any** function of the two residues per guard and any
subset of its graph. The lower bound applies even to mixtures of all three.
Rectangles attain it. The other two families were checked as fixed $XY$
partitions. We make no separate optimality claim for either restricted family.

## Where the argument stops

A guard fixing only the middle value covers an entire row. This violates
residue uniqueness once a row repeats a residue. For arbitrary pair sets
containing no two points increasing strictly in both coordinates, the
$B-2$ consecutive triples give a lower bound of $B-2$ guards. Their
projections increase strictly for each choice of slots. Middle rows attain
it. One unrestricted universal rectangle covers every triple. These are
written controls checked finitely in [replay.py](replay.py). Verifying
that any of these exclusions is semantically true is a separate problem.

# Independent checks

The [protocol](PROTOCOL.md) was committed at **aca72739b**. The
[producer](panel.py) and [independent audit](audit.mjs) were frozen at
**c832ad581**. [Tiny evidence](tiny.json) was pushed at **0da60031a**
before the [fresh cases](fresh.json) were evaluated. No older sealed panel
was accessed. All inputs are synthetic and deterministic. [pcc:unverified]

| $B,h$ | Triples | Packed | Guards | Listed pairs | XY rectangle / shear / nonlinear |
|:--|--:|--:|--:|--:|--:|
| 13, 2 | 286 | 12 | 12 | 36 | 21 / 25 / 25 |
| 19, 3 | 969 | 12 | 12 | 81 | 21 / 29 / 31 |
| 27, 4 | 2,925 | 16 | 16 | 169 | 28 / 40 / 42 |

The two checkers agreed on 28 exhaustive tiny cells and three fresh cells,
covering 5,020 triples. The audit rebuilt the packing using the original
strict indices. It checked all 66,251 guard/triple incidences, independently
reconstructed each dispersed partition and checked deletion mutations.
The producer also rejected duplicate residues and reversed indices.

On $y^2=x^3+3$ over $\mathbf F_7$, the producer used affine addition in
three orders. The auditor reconstructed the cyclic group by line intersections.
All 252 signed witnesses agreed across 44 positive and four negative targets.
Removing guards that contain a witness rejected all 176 false negative
certificates across four widths. This control uses exhaustive truth.

## Accounting and interpretation

| $B$ | Setup triples | Search projections | Extracted pairs | Verification cells | Rank |
|--:|--:|--:|--:|--:|--:|
| 13 | 286 | 12,012 | 36 | 3,432 | 12 |
| 19 | 969 | 40,698 | 81 | 11,628 | 12 |
| 27 | 2,925 | 140,400 | 169 | 46,800 | 16 |

The search counts one projected lookup per triple per cut and wire permutation.
The six permutations relabel the same logical slots. The three field addition
orders are separate correctness checks. The guard-versus-triple binary matrix
uses one bit per cell. Its disjoint nonempty rows give full row rank over
$\mathbf F_2$. The dense bipartite evaluation graph has maximum degree equal
to the number of triples. Each guard reads two indices. Exact indices use
4, 5 and 5 bits, respectively. These are structural counts. They exclude
interpreter overhead, auxiliary audits and semantic verification work.
The finite replay used a peak of 39,656 KiB across child processes in one run.

## Proof and scope

Run **make check** here, then **make proof** with Lean 4.34.1.
[MultiPair](MultiPair.lean) proves the guard bounds in **lower** and
**upper**, arbitrary residue lifts in **dispersed**, and the unrestricted
list result in **expanded** and **attained**. See the
[final kernel replay](lean-final/stdout.bin). The original ten-declaration
[replay](lean-replay/stdout.bin) predates the post hoc explicit-list result.

This extends [the exact pair argument](https://github.com/isogeny-labs/cryptanalysis/pull/2749)
and is separate from [the sparse-jet study](https://github.com/isogeny-labs/crypto/pull/7752).
The abstract cover assumption needs a separate argument for each proof system.
No field solver, relation collector, or end-to-end speedup follows.
