# Cubic-torus seed rows on toy fields

Use the first nonsingular curves with coefficient `a = -3`, nonnegative
`b`, and prime group order on the two fields. The generator is the lift
of the first rational x coordinate with the smaller ordinate. Choose
two split-torus subgroup orders per field before drawing targets.

| Field | b | Group order | Generator | Subgroup orders |
| ---: | ---: | ---: | --- | --- |
| 8191 | 3 | 8221 | (1, 1) | 42, 90 |
| 131071 | 38 | 130639 | (1, 6) | 30, 102 |

The seeded arm builds the split-torus trace base and one horizontal
three-term row for each liftable cubic orbit. The unseeded arm uses the
identical ordered base with shared lifting and no seed rows. The random
arm constructs an unseeded direct base with the same number of columns
as its paired torus arms. All three use the shared pair index and
three-summand sparse collector. Pollard rho with negation and BSGS
solve the same public instances with the C library, one thread and an
operation budget of 1,000,000. The IC arms have a 100,000-target walk
cap, eight lanes and the native relation/proof limits. Charge base
generation, seed-row construction, index construction, solving, and
certificate or scalar replay inside each call. Fixture and target
generation are outside the timer. One warm process on one CPU performs
two cold calls per arm and case, in rotated and then reverse order.

Two panels contain 16 distinct random nonzero scalars each. Share
targets and generic seed across the orders on each field. Share all
IC walk seeds across the three IC arms within a case. Draw a separate
width-matched random base per case with its own seed. The study ID is
`aux-cubic/v1`. To derive a child seed, use the first eight bytes of
SHA-256 over the master bytes `2ee6c54634904935776f43a814a59efd`,
a zero byte, and the ASCII string
`aux-cubic/v1/<p>/<scope>/<panel>/<trial>/<stream>`, parsed big-endian.
Scope is `all` for target and rho; use the decimal subgroup order for
walk and random. Panels are 0 and 1 and trials are 0 through 15. The
frozen SplitMix64 rejection rule resamples repeated targets within
each field and maps a zero C rho seed to one.

The primary cell is field 131071 and order 102. Take the mean of the
two cold times per arm and target, and the median of paired ratios
comparator over seeded. A comparison passes when all attempts complete,
the median ratio exceeds 1.10, and the seeded arm wins at least 12 of
16 targets in each panel in both executions. Assess against each
comparator separately. A pass only against unseeded or random IC is
an index-calculus improvement. The end-to-end objective also requires
a pass against the faster generic reference. Show every cell and
retain every exhausted attempt. The two runs must agree exactly in
fixtures, signed witnesses, scalars and non-timing counters. Replay
timing measures repeatability rather than additional independent
target samples.
