# Quadratic-twist relation generation: retrospective protocol

Date: 2026-12-26. Status: retrospective exploratory operation-count study;
not a preregistered performance benchmark, an ECDLP speedup, or a PCC claim.
[pcc:unverified]

## Question

Can the quadratic twist serve only as an auxiliary source of index-calculus
relations for an ordinary prime-field curve, without transferring the ECDLP to
the twist? Raw mixed decompositions are not the acceptance metric. The metric
is the set of unique projected ordinary target--row pairs, their rank, target
coverage, and exact polynomial-evaluation cost against direct lower-arity
searches. [pcc:unverified]

## Frozen mathematical setup

The public toy instance is E/F_103: y^2 = x^3 + 2x + 11, with
#E(F_103) = 97 and quadratic-twist order 111. The nonsquare delta = 3 defines
F_(103^2) = F_103[u]/(u^2 - 3). For x in the interval boxes 0..7 and 0..11,
a square x^3 + 2x + 11 supplies an ordinary factor-base x-position; a
nonsquare supplies a twist x-position. All 96 affine ordinary targets and all
sign choices are examined. Targets with the same x are paired because Semaev
polynomials depend only on x(R). [pcc:unverified]

The candidate is the twist-augmented four-summand equation
S5(x1,x2,x3,x4,xR) = 0, evaluated by
S4 = Res_z(S3(x1,x2,z), S3(x3,X,z)) and
S5 = Res_X(S4(x1,x2,x3,X), S3(x4,xR,X)). The ordinary-only arm filters the
same polynomial search to four ordinary x-positions. The direct lower-arity
arm uses one-summand membership and S3(x1,x2,xR). No scalar logarithm is used
to construct a relation. [pcc:unverified]

## Projection and acceptance criteria

For ordinary R and a mixed relation R = S_E + S_T, Frobenius gives
pi(S_E) = S_E and pi(S_T) = -S_T. Trace therefore gives 2R = 2S_E, while
anti-trace gives O = 2S_T. Both group orders are odd, so R = S_E and S_T = O.
Every projected mixed row must consequently occur in the union of direct
lower-arity ordinary searches. [pcc:unverified]

The candidate would be interesting only if it produced additional independent
ordinary rows or coverage after deduplication and degeneracy filtering, or if
an exact root solver recovered the same rows at lower fully charged cost.
Raw relation count alone is explicitly insufficient. [pcc:unverified]

## Required controls and outputs

1. Exhaustive S5 zero evaluation and sign recovery for both box sizes.
2. Exact equality tests between projected mixed rows and direct lower-arity
   rows, including the nondegenerate three-twist case if present.
3. Unique (target,row) counts, rank modulo 97, failed-target counts, and
   ordinary-union equality.
4. Separate repeated-twist-x and nonrepeating-three-twist accounting.
5. Polynomial-evaluation counts for ordinary S5, twist-augmented S5, and
   direct lower arities; no wall-time or speedup claim.
6. Independent resultant controls and explicit group-law verification of
   every accepted mixed relation.
7. A Rust reproduction with deterministic expected-count tests, a source-
   linked report, an explanatory visual, and a combined PDF.

## Scope limits

This is a finite toy validation of the stated mixed-relation mechanism. It is
not an asymptotic impossibility proof, a large-curve benchmark, a new general
ECDLP algorithm, or a statement about unrelated uses of twists. The exact
Frobenius projection argument is separate from the finite operation counts.
[pcc:unverified]
