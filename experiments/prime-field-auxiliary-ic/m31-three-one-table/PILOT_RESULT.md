# Cold 3+1 table cost admission

The frozen single-process pilot generated the first 195 liftable M31 factor
base points, enumerated 5,019,560 signed triple descriptions up to global
negation and retained 4,932,383 distinct x keys with one first payload each.
It then probed 320 coordinate-only points: the five public targets shifted by
`[j]G`, `j=0..63`. Ninety-four queries found a noncancelling witness and
replayed the complete four-point group sum. This is a table and probe cost
admission, **not a completed discrete-log solve**. [pcc:unverified]

| Observed measure | Value |
| --- | ---: |
| In-process table build | 153.298 ms |
| In-process 320 probes | 1.370 ms |
| Mean fixed probe | 4.283 µs |
| Fresh-process external wall / child CPU | 286.902 / 142.259 ms |
| Peak resident set from `/usr/bin/time -l` | 145,948,672 bytes |

The protocol's arithmetic projection `build + 517 × mean probe` is 155.512 ms,
below its 220 ms cost gate; the table build is below its 180 ms gate. The
external wall clock is much larger than the internal elapsed time under this
launch, so neither projection nor this single launch establishes a full cold
speedup. The first-payload table can reject a valid four-summand relation
when its chosen triple cancels the outer term, and its actual rank trajectory
is still unmeasured. The next required step is the full cold collector,
elimination and certificate comparison with the same public targets and a
matched rho control. [pcc:unverified]

The pilot source and protocol were committed before the run at `fed955143`.
`MANIFEST.json` pins source and binary hashes. The raw record SHA-256 is
`a86e7f089b9f0d7bfdc29af111a2c8539738b87c6a4365e86184675ed21868ba`.
This 3+1 construction is a generic table trade-off already covered by the
lead atlas `LEAD-ICP-generic-table-decomposition`; a favorable implementation
cost would be a constant-factor pipeline result, not a new asymptotic
prime-field index calculus method. [pcc:unverified]
