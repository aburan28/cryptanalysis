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
