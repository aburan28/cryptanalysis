# P-192 bielliptic line sweep protocol

## Question

Can the exact plane quartic `C: v^4=x^3-3x+b`, with projection
`(x,v)->(x,v^2)` to NIST P-192, produce complete base-field line
relations at useful yield, and do those relations close over a reusable
factor base?

This is a relation-collection diagnostic. It neither attempts a target
discrete log nor compares against rho. It does not borrow results from the
distinct degree-six P-192 transfer construction.

## Fixed input and enumeration

- Curve parameters come from OpenSSL's named `prime192v1` group and are
  checked against the P-192 field prime and subgroup order.
- Inspect exactly `x=0,...,9999` for rational quartic points. For each
  fourth-power right-hand side, keep both rational lifts `v` and `-v`.
- Enumerate pairs in increasing gap, then increasing left index, and count
  exactly 10,000 distinct-abscissa pair trials. Horizontal and duplicate
  lines still count against the budget.
- For each other secant, divide the complete degree-four line polynomial
  by both seed abscissae, solve the residual quadratic in the original
  P-192 field, and retain only four distinct rational intersections.
  Never change the budget or reorder candidates based on observed yield.

The initial 4,096-by-2,000 development replay was used to debug code and
showed 965 complete relations. It is separate from this frozen run.

## Checks and accounting

The producer reconstructs every retained quartic point from the line,
checks `v^4=x^3-3x+b`, maps it to `(x,v^2)`, and requires OpenSSL's
P-192 group sum of all four images to be infinity. It aborts on the first
failed relation. It counts duplicate quartic lines, conjugate line norms,
and duplicate projected four-point rows separately. Only unique projected
rows enter sparse linear algebra. The producer computes row rank modulo
the P-192 subgroup order, verifies any dependency against the original
rows, and reports private projected columns, especially newly generated
residual columns.

For a full index-calculus gate, freeze the factor base to the projected
images of the rational lifts found at `x=0,...,9999`. A row is usable
only if all four projected terms lie in that fixed base. Compute the
rank of those closed rows separately. Even with one independently known
anchor logarithm, a necessary condition for solving all factor-base
logs is `closed_rank + 1 >= fixed_base_columns`. Report this gate as a
necessary condition only; target decomposition and final log replay
are separate obligations.

Also treat every off-base projected point as a large-prime column.
Eliminate the residual-only submatrix over the P-192 subgroup order.
For each left-kernel witness, replay its combination against the
original complete rows and require every residual column to cancel.
Count nonzero resulting fixed-base relations and their rank separately
from direct closed rows, then apply the same necessary rank gate.
Built-in controls cover a shared single large prime, a cancelling
even cycle, and an odd all-positive cycle that does not cancel over
odd order. This is exact modular recombination; graph cycles alone
are not counted as relations.

The first execution of the frozen 10,000-by-10,000 candidate schedule
showed that raw sections were being counted as if all projected rows were
distinct. The row-accounting correction above retains the exact same
candidate schedule and every elliptic verification; it adds canonical
projected-row deduplication before rank and private-column counts.

The direct elliptic parabola is `y=(mx+t)^2` for a line `v=mx+t`.
Thus the experiment tests implementation and factor-base closure of this
exact relation family; its yield alone cannot establish an algorithmic
advantage over generating the same elliptic parabola directly.

The accepted output is the single JSON record from:

```sh
g++ -std=c++17 -O2 -Wall -Wextra -Werror p192_bielliptic_line_sweep.cpp \
  -lgmpxx -lgmp -lcrypto -o /tmp/p192-bielliptic-line-sweep
/tmp/p192-bielliptic-line-sweep 10000 10000
```

Record the compiler, GMP/OpenSSL versions, source SHA-256, exact command,
exit status, full JSON, and whether every row has a private column.
Wall time and peak RSS are local resource observations, not performance
comparisons. The P-192 arithmetic checks and rank are producer-side
evidence; no separately implemented checker or signed PCC verdict is
claimed. [pcc:unverified]

## F103 geometric positive control and GitHub artifact

The separate toy control `toy_quartic_factor_base_graph.py` uses
`C: v^4=x^3-3x+15` and `E: y^2=x^3-3x+15` over F103, with
`#E(F103)=113` prime and a nonsingular cubic. It enumerates every
quartic and elliptic point, then takes the first B liftable x values
for B in `8,12,16,20,24,28,36,44` as the fixed projected base.
All nonvertical lines through two base lifts are enumerated; accepted
lines have four distinct rational intersections. Elliptic point
addition checks every projected row before deduplication. Exact
mod-113 residual elimination, independent unsigned-incidence graph
rank, closed-row rank and a fully anchored logarithm solve are
checked at each B. At B=12 the acceptance control is 14 nonzero
recombinations of closed rank 11; at B=20 it is closed rank 19,
full rank 55 on 56 signed points, and target `(102,29)` has log 20
against anchor `(0,18)`. Every recovered point is checked by scalar
multiplication. This is a small-field positive control and does not
change the P-192 candidate schedule or its zero-closure result.
[pcc:unverified]

The paired `p192-quartic-factor-base-artifact.yml` workflow regenerates
the JSONL, verifies the source and output SHA-256 values, and stores
both plus `SHA256SUMS` as a GitHub Actions artifact. Its retention
request is 90 days; record the actual artifact ID, run URL, expiration,
and downloaded hashes in the report. The workflow does not use S3.

## Horizontal residual-completion pilot (frozen 2026-11-29)

Question: can a second, deliberately chosen quartic line through each
private residual of the fixed P-192 secant panel make that residual recur
and yield closed relations? This pilot tests a concrete construction,
not a full P-192 DLP. The original 10,000-by-10,000 secant schedule,
projected-row deduplication and P-192 group checks remain unchanged.
[pcc:unverified]

For every off-base quartic intersection `(x,v)` in every unique split
secant, take the horizontal line `v=c` with `c=v`. Its affine
intersection polynomial is `X^3+aX+b-c^4`. Divide by `(X-x)` to get
`X^2+xX+(x^2+a)`. Attempt the two other rational roots only when
`Delta=-3x^2-4a` is a nonzero quadratic residue; for P-192 `a=-3`,
this is `3(4-x^2)`. Reject repeated roots. Form the projected
three-point row and verify its sum independently with elliptic point
addition. Deduplicate horizontal rows by sorted projected points.
The two companions of every accepted horizontal row enter an
*expanded* projected factor base; charge both even when a row does not
help close a secant. Also report the smaller support of rows that
actually close. [pcc:unverified]

For a secant with residual points R and U, if both horizontal rows
exist, subtract those rows from the secant row and require exact
cancellation of R and U modulo the P-192 subgroup order. Count the
nonzero resulting rows, deduplicate, and compute their sparse rank.
For completeness, eliminate all residual columns from the combined
secant and horizontal matrix and replay every witness against full
rows; report its closed-row rank as the primary outcome. The necessary
rank gate is `closed_rank+1 >= expanded_base_size`; report the same
comparison for the active support. No scalar recovery claim follows
from positive closure alone. [pcc:unverified]

Frozen budget: `x_limit=10000`, `pair_limit=10000`, at most one
horizontal attempt per distinct residual image, one deterministic run.
Record original split/unique counts, horizontal attempts and accepts,
new base columns, rows with both residuals completed, exact residual
nullity and closed rank, wall time and peak RSS as local resource
observations. The unchanged original panel with zero closed rank is
the negative control; the F103 geometric control in this directory is
the positive cancellation/solve control. Use the same source and report
bytes in crypto and cryptanalysis. [pcc:unverified]

Sources checked: the existing `FACTOR_BASE_ANALYSIS.md` and
`REPORT.md` for the cover and fixed panel, and Claus Diem,
[On the discrete logarithm problem for plane curves](https://www.numdam.org/article/JTNB_2012__24_3_639_0.pdf),
Sections 3.2–3.3 on stagewise large-prime trees and factor-base
expansion. The repository research-kb MCP and wrapper are unavailable
in this workspace; no novelty claim is based on their absence.

## Antipodal horizontal-fiber secant pilot (frozen 2026-11-29)

Start from the unchanged 10,000-abscissa / 10,000-pair P-192 secant
panel and its 7,328 distinct off-base residual quartic points. For each
residual `R=(x,v)` whose horizontal fiber has two distinct rational
companions `U=(u,v)` and `V=(w,v)`, try the two nonhorizontal lines
through `R` and `tau(U)=(u,-v)`, and through `R` and `tau(V)=(w,-v)`.
Divide the quartic line polynomial by the two chosen linear factors;
accept only if the remaining quadratic has two distinct rational roots
with four distinct abscissae. Verify every four-point projected elliptic
sum, deduplicate rows by sorted elliptic points, and check that
subtracting the horizontal three-point row gives the ordinary elliptic
chord identity `A+B-V=O` (or `A+B-U=O`). This forces an original
residual to recur; whether the two new intersections recur remains the
question. [pcc:unverified]

Predeclare two residual-elimination matrices: (1) the fixed 4,946-column
seed base, and (2) the seed base expanded by *all* accepted horizontal
companions, exactly as in the previous pilot. Each matrix includes the
original unique secant rows, distinct horizontal rows, and new distinct
antipodal rows. Eliminate every other elliptic column modulo the P-192
subgroup order with witness replay. Report row counts, exact residual
rank/nullity, nonzero closed-row rank, and the necessary gate
`closed_rank+1 >= base_size` in each matrix. Count overlap of the new
antipodal intersections with the original residuals, horizontal
companions and with one another. Report wall time and RSS separately
from deterministic output. Do not promote the new intersections into
the base or infer a target solve from forced incidence alone.
[pcc:unverified]

Budget: at most two antipodal lines per distinct original residual with
a split horizontal fiber, no adaptive resampling or changed original
pair schedule, one deterministic run and one byte-for-byte replay.
The previous original panel (zero fixed-base closure), horizontal pilot
(936 expanded-base closed rank), and F103 exact solve are controls.
Store the producer and deterministic JSON in a GitHub Actions artifact
in both repositories. Sources checked: this directory's
`FACTOR_BASE_ANALYSIS.md` and `REPORT.md`, the residual-flip screen's
`REPORT.md` in crypto, and Diem's published
[plane-curve article](https://www.numdam.org/article/JTNB_2012__24_3_639_0.pdf)
on large-prime trees. The construction is an elliptic chord identity,
not a claimed new algorithm. [pcc:unverified]

## Horizontal-fiber-complete factor-base pilot (frozen 2026-11-29)

Question: does choosing a P-192 projected factor base as whole rational
horizontal fibers provide enough built-in closure and reuse to improve
on the 4,946-column small-`x` base? This is a bounded incidence test,
not a target-log attempt. Diem's published stagewise line/tree method
is the source for charging base growth and checking residual recurrence;
the prior P-192 horizontal and antipodal results and the F103 solve are
controls. [pcc:unverified]

Scan `x=0,...,9999` in order. For each `f(x)=x^3-3x+b` that is a
fourth power, take the existing deterministic fourth root `v` and
compute the horizontal companions from
`X^2+xX+(x^2-3)=0`. Keep the first 1,648 rational,
nondegenerate horizontal triples whose three projected elliptic points
are all outside previously selected triples. If the scan supplies fewer,
report the shortfall and use all available triples without changing
limits. Add all three projected points of each accepted fiber to the
factor base and its verified three-point row to the relation matrix.
This charges three columns for every built-in row; no residual is
promoted later. [pcc:unverified]

For each selected quartic point include both deck signs `(x,v)` and
`(x,-v)` in the lift list, ordered by fiber selection then abscissa.
Consider pairs in the existing gap-major order, skipping equal-`x`
and same-fiber pairs. Stop at exactly 10,000 eligible pair trials.
For each, intersect the nonhorizontal quartic secant, accept only two
distinct rational residual intersections and four distinct abscissae,
verify every quartic point and projected elliptic zero sum, and
deduplicate sorted projected rows. Do not adapt the base or pair order
after observing results. [pcc:unverified]

Eliminate all off-base columns from the combined horizontal and secant
matrix modulo the P-192 subgroup order, replay every dependency on
full rows, and compute nonzero closed-row rank. Report horizontal-only
rank, secant-added closed rank, residual rank/nullity, direct closed
secants, private off-base columns, base size, split and duplicate yields,
and `closed_rank+1 >= base_size`. Record deterministic output separately
from wall/RSS. Run a second byte-identical replay. Store source, JSON,
resource receipt and checksums in paired GitHub Actions artifacts.
[pcc:unverified]

Sources checked before the protocol: this directory's
`FACTOR_BASE_ANALYSIS.md` and `REPORT.md`, and Diem,
[On the discrete logarithm problem for plane curves](https://www.numdam.org/article/JTNB_2012__24_3_639_0.pdf),
Sections 3.1-3.2 on line relations, staged factor-base expansion and
large-prime trees. The proposed 4,944-point base, if all 1,648 fibers
exist, is a bounded structural comparison; it is far below the
published `sqrt(p)` scale. [pcc:unverified]
