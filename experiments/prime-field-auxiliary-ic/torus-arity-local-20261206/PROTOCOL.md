# Cold auxiliary torus arity sweep

The fixed synthetic instances are the curves (y^2=x^3+2x+b) in the table.
Test full norm-one subgroup trace sets at depths 4 and 5. Match each random
base to the number of affine representatives in that trace set.

| Field prime | (b) | Prime group order | Generator |
| ---: | ---: | ---: | --- |
| 8191 | 15 | 8167 | (1, 384) |
| 131071 | 21 | 130699 | (5, 31015) |

For every curve and depth, try every arity 2 through 9. The two index-calculus
arms use the same curve and public target, sampler seed, arity and walk budget.
Both use the native signed pair index for arities 2–4 and the toy signed
half-sum index for 5–9. Pollard rho with negation and BSGS are the C-library
one-thread baselines with a ceiling of 1,000,000 operations and 1,048,576 rho
table entries. Each timed index-calculus attempt builds the base, prepares
the validated solver and index, collects rows, runs sparse elimination, and
replays the native certificate. Keep the additional scalar multiplication
inside the timer for every successful arm. Target generation and fixture
validation take place outside the timer. Generic preparation includes
initializing the C group and public inputs.

Limit each factor-base sample to 100,000 draws, the walk to 100,000
processed queries with eight lanes and the native relation and proof
budgets, and the index build to 262,144 candidate pairs or half multisets.
Run cold calls in one pinned process. Use 12 targets in each of two
independent panels A and B. Perform two timed calls per arm per case. Rotate
the order by field, depth, panel, trial and arity, then reverse the order
for the second call. Retain exhausted and refused attempts. Keep signed rows,
weights, recovered logs, selected representatives and work counters.

## Seeds and decision rule

The study ID is aux-arity/v1. With master bytes
`2d20d2aafc22054f1670c54aeca6ebca`, take the first eight bytes of SHA-256
of the master, a zero byte, and ASCII
`aux-arity/v1/<p>/<scope>/<panel>/<trial>/<stream>` as a big-endian u64.
Panels are 0 and 1 and trials are 0 through 11. Scope is the literal
`all` for target and rho, and the decimal depth for walk and random-base
selection. Target and walk streams are intentionally shared across
compatible arms, arities and counters. In one field the target and rho
seeds are shared across depths. The random seed fixes the random base
for both calls and all arities of that case. Only the rho arm uses the
rho seed, with a zero seed mapped to one. The SplitMix64 generator uses
the frozen Rust implementation, with rejection sampling for target
scalars. In the unlikely case that a target repeats within a field,
resample from its original stream. The side-index hash map uses the
pinned Rust standard-library hasher with a fixed initializer. The
existing pair-index traversal order comes from the signed base order.
The source, compiler, dependency lock and expanded seed table are pinned
in the replay manifest.

The primary cell is field 131071, depth 5, arity 5. A comparison passes
only when all attempts complete, the median paired comparator/torus
ratio exceeds 1.10 and the torus wins at least nine of 12 paired targets
in both panels in both executions. For a trial, average the two cold
wall times within an arm before taking the paired ratio. Test the
random-base and two generic references separately. Interpret any other
passing cells as exploratory and show the whole grid. For replay, repeat
the full sweep and require byte-identical fixtures and certificates
and identical non-timing records. The repeated execution checks
repeatability. Independent target variation comes from the two panels.

Table timings are medians of completed calls in the first execution.
Completion counts include both calls per trial. The preregistered
paired test uses the two-call averages and is separate from these
descriptive medians.
