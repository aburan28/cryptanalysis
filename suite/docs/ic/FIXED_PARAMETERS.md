# Fixed-parameter index calculus

`ic fixed` runs a persistent CPU workflow on fixed K_0 parameters. It defaults
to the checked-in ECC2K-130 profile over GF(2^131). Pass `--params FILE` to use
a custom profile. The default ECC2K-130 pair-based run initializes the campaign,
builds or resumes its pair table, and collects relations in Rust. Other fixed
stages and solvers use the Python arbitrary-width normal-basis engine behind the
Rust CLI. The Rust symbolic
implementation's degree-63 limit still applies to the older `run` and
`workflow` commands.

The fixed workflow supports selection, resumable pair-table construction,
target-independent relation collection, factor-base logarithms, and target
relations. A target can finish once its logarithm is determined even when the
full factor-base database is incomplete. Every returned scalar is checked in
the group. Replaying an existing relation does not count as new rank.

## Run and resume

Start or resume the built-in ECC2K-130 campaign by name.

```sh
crax ic run ecc2k130
```

This runs in your terminal and saves its state under `$HOME/runs/ecc2k130`.
Repeat the command to continue from that directory. The alias `ecc2k-130`
selects the same run. Supply `--dir` to use a different run directory, or
append `--stage status` to inspect the saved state.

The default command checks any existing checkpoint, builds missing pairs, and
then collects continuously until a scalar is checked against the
public target or the process is interrupted. Completed attempts and relations
are committed locally. `--engine native` explicitly selects the Rust
ECC2K-130 pair workflow; `--engine python` selects the existing Python workflow.

To validate the profile, initialize the database, or inspect saved progress,
choose a stage explicitly.

```sh
crax ic run ecc2k130 --stage preflight --json
crax ic run ecc2k130 --stage select --json
crax ic run ecc2k130 --stage status --json
```

A source build from the `suite` directory also supports
`target/release/ca-ic fixed ecc2k130`.

`preflight` does not invoke Python or create campaign state. It constructs the
exact binary curve from the published polynomial, checks the point count,
prime subgroup, generator, and target, derives the Frobenius
eigenvalue, reconstructs the polynomial/ONB conversion, and materializes the
same signed Frobenius-orbit factor base used by the durable workflow. The
acceptance check requires exactly 14 orbit columns and 3,668 signed points.

`select` initializes `campaign.sqlite3` in the run directory. The
Python-backed stages require Python 3 and the engine and
profile files in the checkout used to build the binary. ECC2K-130 `status`
uses a read-only Rust query, reports whether the campaign writer lock is held,
and does not create a campaign if none exists. It reports saved attempts,
relation counts, and pair-table progress. Its `checkpoint_verified: false`
means the status query did not scan the full pair checksum; the collector does
that before reusing the table. Repeat a persistent stage with the same directory to resume
from committed work. Reports for this profile include the native checks as
`rust_native_preflight` when the Python workflow is used. The profile uses the public polynomial-basis
coordinates and basis image already present in the upstream
[`ecc2k130/codegen/gen.py`](https://github.com/aburan28/crypto/blob/main/ecc2k130/codegen/gen.py)
and
[`ecc2k130/generated/eccF131.h`](https://github.com/aburan28/crypto/blob/main/ecc2k130/generated/eccF131.h).

Build a bounded number of new pair candidates and save the cursor:

```sh
crax ic run ecc2k130 --stage pairs --pair-budget 10000 --json
```

Repeat to continue construction. `pair_budget` means the invocation reached
its pair-candidate limit before the table was complete. The CLI exits with
status 1 and retains the committed work. Pairs that sum to the identity consume
a candidate slot and are omitted from the table. Only a complete
pair table can certify that an exhaustive query has no decomposition. Table
construction uses SQLite on disk, so it does not allocate all pair entries in
RAM. This first implementation stores every admissible signed pair and all
collision buckets; it does not implement the Rust folded-table representation.

Use the small fixed profile to exercise the complete pipeline:

```sh
target/release/ca-ic fixed --params docs/ic/params/k0n9-fixed.json \
  --dir runs/k0n9-fixed --attempts 256 --pair-budget 10000 --json
# Same command: verify and reuse the completed results.
target/release/ca-ic fixed --params docs/ic/params/k0n9-fixed.json \
  --dir runs/k0n9-fixed --attempts 0 --pair-budget 0 --json
```

Other stages are `collect`, `logs`, `solve`, `status`, and `all` (default).
`collect` produces target-independent equations and certifies base logarithms
when rank is sufficient. `solve` reuses those logarithms or collects equations
containing the requested target directly. `all` attempts both stages. `--attempts`
is the maximum **additional** attempts per collection stream or target in the
current invocation. Omit it to continue collection in batches until the stage
completes or the process is interrupted. Attempts, including failures and
timeouts, are retained. Changing budgets does not invalidate the campaign.

Use `--stage status --json` with the same parameters and directory to check
input and checkpoint status without collecting relations. `base_point` is
`known` after validating the subgroup generator. A missing or null `generator`
returns an error with `base_point: "missing"`.

For each target, `scalar_known` is true after checking a saved scalar or the
optional `known_log` field on that target against `Q = kP`, or after confirming
a candidate below. `scalar_source` is `checkpoint` for a saved result,
`provided` for a matching `known_log`, and `null` when the scalar is unknown.
Omit `known_log` or set it to `null` for a target specified only by coordinates.
A `known_log` that fails the check is an input error. The supplied value is a
status annotation. Native ECC2K-130 status includes a saved scalar only after
checking it against the public target.

`in_base_subgroup` answers whether some scalar could generate the target from
the validated generator. An on-curve target outside that subgroup returns an
input error with `in_base_subgroup: false` for its target ID.

To check a particular scalar against a target, add `"candidate_log": "..."`
to that target alongside `id`, `x`, and `y`. Use a decimal or hexadecimal
integer in the range from zero through subgroup order minus one. Status
reports `candidate_residual`, the point `Q - [candidate_log]P`. If
`is_identity` is true, the candidate generates `Q` and `scalar_source` is
`candidate` when no checkpoint or `known_log` already supplies the answer.
A nonidentity residual gives the difference in `type-ii-onb` coordinates
and rules out that candidate. Omit `candidate_log` for the subgroup check alone.
See [What the candidate residual proves](#what-the-candidate-residual-proves).

For bounded Semaev SAT queries, use `--solver sat --pair-budget 0` and select an
interpreter with `--python /path/to/python`. It needs `python-sat` and
`pycryptosat`; the pair-table workflow uses the Python standard library only.
`--query-seconds` optionally bounds pair searches cooperatively and supplies the native SAT
solve budget. The shared SAT engine additionally has a one-second process
watchdog covering encoding, solving and lifting; timeout is never reported as
unsatisfiability. SAT requires a Hamming-weight factor-base recipe. It uses Linux
`fork`. Run without Python `-O`, because the underlying arithmetic uses assertions.

The Semaev / Trimoska WDSat oracle for Frobenius-invariant subspace
bases lives on the Rust ladder (`ic run --solver wdsat --wdsat-binary
PATH`), not in this ONB / Hamming-weight fixed workflow. See
[`RESEARCH_WDSAT_IC_UNIFICATION.md`](https://github.com/aburan28/crypto/blob/main/research/notes/ecc2k130/RESEARCH_WDSAT_IC_UNIFICATION.md).
ECC2K-130's field is prime-degree (`n = 131`); the unified Semaev path
applies to that family on toys. Full-size `n = 131` remains bounded by
the free-oracle floor in
[`RESEARCH_ECC2K130_DECOMPOSITION.md`](https://github.com/aburan28/crypto/blob/main/RESEARCH_ECC2K130_DECOMPOSITION.md).

## What the candidate residual proves

Let $P$ have odd prime order $n$ and let the observed point be $Q=[k_0]P$.
For a candidate $k$, the residual is $Q-[k]P=[k_0-k]P$. A multiple of $P$
is the identity $\mathcal{O}$ exactly when its scalar is divisible by $n$,
so the residual is the identity exactly when $k\equiv k_0\pmod n$.

Another generator in the same subgroup has the form $P'=[a]P$ with $a$
invertible modulo $n$. The scalar $k'=k_0a^{-1}\pmod n$ gives
$[k']P'=[k'a]P=[k_0]P=Q$. Both pairs pass the residual check for the same
observed point. With the scalar unknown, subgroup membership establishes
that a matching scalar exists for each generator in that subgroup.

```mermaid
flowchart LR
    A["Base P<br/>Scalar k₀"] --> Q["Same output Q"]
    B["Base 2P<br/>Scalar k₀ × 2⁻¹ mod n"] --> Q
    C["Base P<br/>Scalar (k₀ + 1) mod n"] --> W["Different output Q + P"]
    Q --> R["Residual Q − Q = identity<br/>Match"]
    W --> S["Residual Q − (Q + P) = −P<br/>Mismatch"]
```

## Live progress

Work stages print the current phase, elapsed time, and committed pair, attempt,
and relation counts to stderr by default. Pair construction reports its
percentage of candidate pairs considered and their average rate per second
during the current invocation. The rate includes worker computation and
checkpoint writes, and excludes checkpoint verification. Updates appear at phase changes and
about every five seconds as work commits. Slow operations can delay an update
until the next checkpoint. With `--json`, stdout still contains one final
report. Use `--progress-every SECONDS` to change the interval or
`--progress-every 0` to turn off progress output. The `status` and `preflight`
stages return a single report.

During native relation collection, progress reports durable attempt and
relation counts, matrix rank, worker count, and attempts per second. The pair
percentage describes pair-table construction only; it is not a percentage of
the work needed to solve the challenge. With the current 3,668-point base and
three summands, the counting bound on a uniform probe's chance of having a
decomposition is about 1.21 × 10⁻²⁹. Continuous operation and more workers
do not by themselves make a solution practically likely.

To calculate pairs using multiple CPU cores, pass a worker count.

```sh
crax ic run ecc2k130 --workers 8
```

The main process writes the checkpoint in order. Native workers divide each
relation search among CPU cores. You can resume an existing campaign with any
worker count. The default worker count is one.

## What is stored

`campaign.sqlite3` is the durable record, with full SQLite transactions and
synchronous commits. It contains:

- Fixed mathematical parameters and the ordered factor base.
- The pair index, checksums and construction cursor, committed in chunks of at
  most 256 candidates. Interrupted chunks roll back together.
- Every completed probe's stream, counter and outcome. A relation witness and
  its probe commit in the same transaction.
- Verified sparse-support equations, factor-base logarithms and target results.
- Python workflow invocation reports with phase timings, logical counters,
  reuse counts and source hashes.

The manifest identity includes the curve, basis, generator, factor-base recipe
and summand count. Target IDs are bound separately to their coordinates. Adding
a target can reuse the same precomputation; rebinding an existing ID or changing
the mathematical setup is rejected. Existing witnesses and scalar certificates
are checked before reuse. Completed target replay does not require a pair-table
rebuild or new decomposition queries.

One writer owns a campaign directory at a time. Use separate directories for
independent experiments. Distributed work allocation and cross-directory relation
merging are not implemented in this command. SQLite is the persistent store;
the expiring Redis artifact cache and GPU/RDMA reducers are not used by this CPU
workflow.

## Parameters and mathematical scope

The version-1 JSON format requires `curve`, `generator`, `factor_base`,
`summands`, and `targets`; `name` is optional. See the two checked-in profiles.
Coordinates and scalars accept decimal or hexadecimal strings without word-size
truncation. Unknown fields and duplicate JSON keys are rejected.

Supported curves have equation `y^2 + x*y = x^3 + 1`, odd degree between 3 and
131 admitting the existing type-II normal basis, and group order four times a
prime. Coordinates may be `type-ii-onb` or `polynomial`. Polynomial coordinates
require the polynomial and `onb_root`, the image of its generator in ONB
coordinates; the root equation and full-rank basis conversion are verified.

Factor bases are either `{"kind":"hamming-weight","weight":2}` or
`{"kind":"explicit-orbits","representatives":[{"x":"...","y":"..."}]}`.
Explicit representatives use the declared input basis, belong to the prime
subgroup, and must have disjoint signed Frobenius orbits. No logarithms are
supplied with the base. Materialized Hamming weights are limited to two above
degree 31 and four below; explicit bases accept at most 4096 orbit representatives.
Two or three summands are supported. All inverse-cancelling witnesses are excluded.

The supplied ECC2K-130 weight-two profile has **14 orbit columns and 3,668 signed
points**. Its three-summand coverage ceiling is about **1.21e-29** for uniform
nonzero subgroup targets. This is a functional fixed-parameter profile, with
an extremely low-yield base. The implementation reports this counting bound and
preserves incomplete runs. Practical completion at degree 131 has not been
established. A wider or differently structured base still needs measured yield
and affordable decomposition. The exact remaining obligation is tracked in the
[ECC2K-130 relation-yield problem record](../../../problems/ecc2k130-index-calculus-relation-yield.md).

The separate `projected_hamming_weight_two_factor_base` control starts from
the same normal-coordinate weight-two x candidates, lifts all curve points,
and maps them through the public cofactor `[4]` before closing their abscissae
under Frobenius. The native builder obtains **32 signed orbit columns and
8,384 subgroup points**, matching an independently written Rust control in
`aburan28/certicom-ecc-challenges` PR #1. [pcc:unverified] Projection changes
the x-coordinates: this is an explicit nonlinear orbit domain, not the
supplied 14-column fixed campaign profile, and its larger size does not
establish a cheaper relation query or an ECC2K-130 logarithm. The suite unit
test checks the count and each signed-orbit representative's subgroup order.

`ProjectedNormalWeightMembership` avoids storing that domain for membership
queries: it computes the subgroup preimage under `[4]`, adds each of the four
points in `E(F₂)=ker[4]`, and checks normal-coordinate weight. Its query uses
two subgroup-order-length scalar multiplications, one `[4]` verification,
at most four additions and four basis conversions. Tests compare it with the
materialized weight-two signed orbits and a weight-three seed; it does not
produce a point-sum witness. [pcc:unverified]

For base construction, `cofactor_four_abscissa` composes the binary-curve
identity `x([2]P)=x(P)²+b/x(P)²` twice after confirming that the seed x lifts.
It obtains `x([4]P)` without a y-coordinate or group scalar multiplication;
exact group-law tests and the weight-two/three census tests agree. This changes
construction operations, not the relation-yield bound. [pcc:unverified]

The native weight-at-most-three projected census enumerates 2,862 normal-basis
x-orbits and obtains 1,392 signed orbit columns and 364,704 subgroup points
without materializing that full base. It is a counting control, not a relation
query; its five-summand uniform-target coverage ceiling is below `9.49e-12`.
[pcc:unverified]

The SAC 2020 slide controls are integrated through the Rust modules:
binary `S₃` and symmetric `S₄` Weil descent in `binary_semaev` and
`binary_semaev_s4`; the five-slot `S₆` Sylvester resultant and bounded Boolean
descent in `binary_semaev_s6`; linearized-polynomial invariant bases, signed
Frobenius orbit columns, shifted orbit bases, relation verification, and
Gröbner/SAT decomposition in `koblitz_index_calculus`; and the exact challenge
curve, ONB conversion, and both weight-two base recipes in
`ecc2k130_index_calculus`. The toy `S₆` exhaustive ANF builder has 32 input
assignments and does not serve as the degree-131 relation oracle. A separate
unit test checks its resultant on a known five-point sum over the exact
ECC2K-130 field. [pcc:unverified]
`binary_semaev_s3_circuit` separately encodes the two-summand `S₃` equation
over all 131 field bits with finite polynomial-coordinate domains. An exact
ECC2K-130 constructed pair gives SAT, while a perturbed target coordinate
gives UNSAT; the positive pair is checked by group addition. This is an
encoding control, not ordinary-target relation yield or a five-summand
oracle. [pcc:unverified]
`projected_weight_sat` encodes projected normal-weight membership without
listing the orbit domain: 131 normal-coordinate bits, a weight counter,
the rational-lift trace condition, and exact multiplication constraints for
both x-only doublings. At weight two the encoding has 35,499 Boolean
variables, 103,614 CNF clauses, and 918 native XOR rows before fixing a
witness. A release control fixed the full arithmetic witness
and checked SAT, a perturbed projection, and a stricter weight bound. A
seed-only solve was stopped after more than two minutes without a verdict,
so this gadget has no demonstrated practical free membership query or
relation yield. [pcc:unverified]
An inversion-free alternative uses
`x([4]P)*(u^12+u^4)=u^16+u^8+1` for `u=x(P)`, with a verified
nonzero prime-subgroup target point. It has 18,076 variables, 52,131 CNF
clauses, and 655 native XOR rows at normal weight two. The exact-curve
fixed-wire control passed; a free constructed positive query returned SAT
and replayed a rational seed in 0.19 s for the whole test, while the
published target returned UNSAT in 29.62 s for the whole negative-control
test and agreed with the group-preimage predicate. These single runs on
an unisolated editing VM are correctness controls, not a cost comparison
or ordinary-target relation yield. [pcc:unverified]
An exact-width joint S3 circuit now constrains two variable projected
normal-weight abscissae through the inversion-free identity and a single
binary Semaev S3 equation. Candidate models are replayed by rational lifting,
cofactor multiplication, and exact group addition; rejected models are
blocked before another SAT solve. On the exact curve, a fully fixed-wire
constructed pair passed SAT and group replay, while the same wires with an
altered target were UNSAT (0.64 s for the whole control test). Fixing only
the seeds in an earlier version and leaving the complete constructed-pair
query free each exceeded a 30 s cap without a verdict. These censored runs
establish no free-query cost or ordinary-target relation yield, and S3 here
handles two summands, not the needed five. [pcc:unverified]
The exact-curve five-summand verifier now accepts five normal-coordinate
seeds, projects their rational lifts, checks binary S6, and accepts only a
direct group sum to the coordinate-input target. It reduces accepted points
to canonical signed Frobenius columns and independently replays that row.
A constructed weight-five witness passed in the focused release test (0.10 s
for the whole test), while those fixed seeds did not verify against the
published target. This is witness verification, not candidate generation or
ordinary-target relation yield. [pcc:unverified]
At weight at most five, the projected base has at most 619,388,176 points;
for a uniform target, each fixed four-point complement test hits it with
probability at most `619388176/N < 9.11e-31`. [pcc:unverified]
An exact-width five-summand candidate circuit chains four binary S3
equations across five implicit projected weight-five domains. The public-Q
construction has 390,224 Boolean variables, 1,122,681 original CNF clauses,
and 8,777 native XOR rows; cold construction took 2.92 s and peaked at
679,104 KB RSS in one unisolated run. A fully fixed constructed five-point
witness passed exact S6/group replay and an altered fixed target was UNSAT
(11.05 s for both encodings). Unrestricted public-Q queries, with and without
priority on the 655 seed bits, each exceeded a 30 s cap without a verdict;
the priority run peaked at 1,107,844 KB RSS. These are censored solver runs,
not relation absence, yield, or an advantage over rho. [pcc:unverified]
The same exact public-Q circuit was exported as 27,679,916 bytes of extended
DIMACS (SHA-256 `a9140940de7eb577e63ebf7f33ee35ab6549db5fb801b00be37e58b20d7e2e8f`)
in 3.088 s wall and 702,404 KB peak RSS. PyCryptoSat 5.19.0 loaded its
1,122,681 CNF clauses and 8,777 XOR rows in 1.917 s, then returned `unknown`
after a 31.066 s one-thread solve under a 30 s internal limit; the full
process took 33.177 s wall and peaked at 302,596 KB RSS. There was no model
to replay. This is one censored backend screen, not ordinary-target relation
yield or a comparative speed result. [pcc:unverified]
An equivalent characteristic-two S3 form,
`((x+y)z+xy)^2+xyz+1=0`, reduced the chained exact-width circuit to
389,700 variables, 1,105,520 stored CNF clauses, and 8,253 XOR rows.
The fixed five-point witness still passed independent S6/group replay and
the altered fixed target was UNSAT (9.145 s for that whole control test).
Cold public-Q construction took 2.510 s wall and 648,132 KB peak RSS in a
separate test. The unrestricted public-Q query again reached a 30 s external
cap without a verdict (30.076 s wall, 1,052,596 KB peak RSS). This is a
smaller circuit, not a successful ordinary-target relation query or a speed
comparison. [pcc:unverified]
The hybrid pilot fixed the first rational projected weight-two normal seed
(`0x3`) and all seven field registers implied by its `[4]` projection,
leaving four projected weight-five seeds free in the five-S3 circuit. A
constructed fixed-wire five-point control passed S6/group replay and rejected
an altered target (9.654 s for the whole control). The unrestricted public-Q
pilot reached a 30 s cap without a verdict (30.059 s wall, 1,052,780 KB peak
RSS). For any one fixed point, the four-summand uniform-target coverage
ceiling is `(619388176)^4/N < 0.00021627`; this is an upper bound, not a
yield estimate. The pilot establishes no relation or noncoverage. [pcc:unverified]
An opt-in mixed parity backend lowered the revised five-S3 circuit's 3,003
XOR rows of arity at most four into 13,108 stored CNF clauses, leaving 5,250
native XOR rows and 389,700 variables for public Q. Exhaustive three- and
four-bit parity equivalence controls and a fixed five-point S6/group witness
with altered-target negative control passed. The unrestricted public-Q run
again reached a 30 s external cap without a verdict (30.048 s wall,
746,028 KB peak RSS, including 2.446 s of setup). This one run does not
establish a timing improvement, relation yield, or noncoverage. [pcc:unverified]
The exact projected normal-weight-at-most-five census now uses cyclic-gap
necklaces and 37 resumable cursor shards, avoiding materialization of all
309,694,088 candidate abscissae. All 2,364,078 candidate Frobenius x-orbits
were processed on ECC2K-130: 1,181,808 had rational lifts, one projected
to the identity, and the remaining 1,181,807 gave distinct projected
Frobenius columns. No projected key belongs to the proper subfield `F₂`, so
every nonidentity x-orbit has length 131 and two rational signs. The base
therefore has exactly 309,633,434 signed points and 1,181,807 columns.
All shard indices, end markers and SHA-256s were validated, and the weight-three
prefix reproduced the independent 1,392-column census. The 37 cold shard
runs took 546.910 s aggregate wall, 541.937 s child user and 1.828 s child
sys, with 11,648 KB peak child RSS; the global dedup merge took 2.461 s
and peaked at 126,124 KB RSS. Shards and manifests/audit occupy
133,704,268 bytes. The ordered five-tuple count divided by the subgroup
order is about 4,181.86, which is the average representation count over
uniform targets, not a measured relation yield or per-target coverage
probability. No ordinary-target relation or independent relation rank was
found by this census. [pcc:unverified]
The [census run report](runs/ecc2k130-weight5-census-20261225/README.md)
contains the shard manifests, checksums, reproduction commands, and archival
limit.
An exact [adjacent-Frobenius union screen](runs/ecc2k130-adjacent-union-20261225/RESULT.md)
maps every projected point `P` to `P+Frob(P)` using the K0 identity
`x(P+Frob(P))=x(P)+1/x(P)`. The transformed base is disjoint from the
original on all 1,181,807 tested orbits, giving a union of 619,266,868
signed points with the same 1,181,807 factor-log columns. The complete
hash-checked run took 450.555 s wall and 280,488 KB peak child RSS.
There were no direct overlap relations, decomposition queries, or measured
ordinary-target yield. [pcc:unverified]
A [two-arm S3 circuit control](runs/ecc2k130-adjacent-union-sat-20261225/RESULT.md)
now encodes `x*z=x²+1` for selected adjacent-Frobenius leaves and folds
accepted rows onto the original log columns. A constructed exact-group/S6
witness and altered-target negative control passed at a separately declared
4-GiB cap (11.617 s wall, 2,470,128 KB peak child RSS). The full five-arm
native and mixed-XOR controls and the masked two-arm control each failed at
the initial 2-GiB address-space cap before a solver verdict. The passing
control is planted; it establishes no ordinary-target relation yield or
practical query cost. [pcc:unverified]
A subsequently frozen [four-target ordinary panel](runs/ecc2k130-two-arm-ordinary-20261225/RESULT.md)
ran the same masked two-arm circuit in fresh 35-second/4-GiB processes.
All four constructed the 425,072-variable system and timed out without a
solver verdict or model. Verified relation yield and independent rank are
zero under this budget; this is censored solver evidence, not a proof of
noncoverage or an index-calculus speedup. [pcc:unverified]
The [fixed-target S3 reduction](runs/ecc2k130-fixed-target-s3-20261225/RESULT.md)
specializes the last equation to one general field multiplier, reducing the
masked circuit by 35,108 variables, 68,775 clauses and 655 XOR rows. Exact
constructed positives and altered-target negatives passed. In a
[matched four-target ordinary A/B](runs/ecc2k130-fixed-target-ordinary-20261225/RESULT.md),
peak RSS fell about 12.3% per target, but all four still reached the same
35-second cap without a verdict or relation. No solve-time or rho speedup
is established. [pcc:unverified]
An optional [recursive Karatsuba product gadget](runs/ecc2k130-karatsuba-gadget-20261225/RESULT.md)
passed four exact GF(2^131) product and mutated-output controls. Its
one-product CNF count fell from 51,483 to 8,097 clauses, but XOR rows rose
from 131 to 8,554. The prospectively capped
[all-Karatsuba two-arm control](runs/ecc2k130-karatsuba-union-20261225/RESULT.md)
then exhausted a 4-GiB address-space cap during construction before any
circuit size, SAT verdict or group witness. No ordinary target was queried
with that backend. This is a bounded resource negative for the full
encoding, not a statement about hybrid multiplication or relation
coverage. [pcc:unverified]
The slide 13 torus construction supplies multiplicative smoothness relations;
its pointwise rational-kernel premise over the only proper subfield `F₂` is
not met by a degree-131 elliptic kernel. No elliptic point-sum relation
algorithm follows from that construction for this curve. [pcc:unverified]

## Evidence and accounting

The [fixed campaign contract](https://github.com/aburan28/crypto/blob/main/research/fixed_parameters_20260915/contract.json)
compares identical complete workloads in ephemeral, durable and resumed modes,
with independent holdout seeds and three repetitions. The new pair query is also
checked against exhaustive group-sum enumeration on small curves. Degree-131
validation covers the actual parameters, basis conversion, bounded table progress
and incomplete SAT work. It does not infer full-size completion from toy runs.

Per-invocation counters include actual artifact loading, validation and arithmetic.
They are nested logical calls, not a common operation unit. Reports preserve
cumulative measured time; their phase accounting excludes final report archival,
output and connection close. The comparison separately measures the entire API
invocation, including archival and close. Cold work remains charged. Common
operations, S and rho/floor ratios stay null; no timing speedup or exponent is
claimed by this extension.

## Learned query policies

An opt-in `--solver learned --selector-model MODEL.json` policy selector uses
cheap pre-query features, exact witness verification and bounded pair fallback.
See [Learned solver selection](https://github.com/aburan28/crypto/blob/main/docs/ic/SOLVER_SELECTION.md) in the upstream research repository for collecting matched labels,
training a model, domain guards, and the initial no-routing-gain result.
