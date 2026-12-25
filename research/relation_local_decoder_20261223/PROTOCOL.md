# Relation local decoder protocol RLD-20261223-v1

Status: frozen before implementation and outcomes, 2026-12-22. All experimental statements and results in this lane are `[pcc:unverified]`. Public synthetic prime-field curves only. This is a local-query relation-word mechanism, distinct from global elliptic AG-code list decoding.

## Question and definitions

For an odd prime `r`, a prime-field short-Weierstrass curve `E/F_p` with `p < r`, a public generator `G` of prime order `r`, and a coordinate-only target `Q = [d]G`, define the injective symbol map

`enc(O) = p`, and `enc((x,y)) = x` as an element of `F_r`.

The base word is `chi_G(s) = enc([s]G)`. The relation codeword is

`C_{G,Q}(a,b) = F(a,b) = x([a]G + [b]Q) = chi_G(a + b*d mod r)`,

with the point at infinity represented by `p`. Its alphabet is `F_r`; `p < r` makes the encoding injective. The recovery word is the pair `(chi_G, d)`, represented by the coefficients of a degree-at-most-`k` polynomial `H` and a scalar candidate `d`. The frozen degree bound is `k = 2`.

This is a nonlinear relation code indexed by `d`, not a claim that an ECDLP `x`-coordinate word is naturally Reed-Solomon or Reed-Muller. The degree hypothesis is tested, not assumed away.

## Query model

The solver receives only `(E, p, r, G, Q.x, Q.y)` and the frozen public parameters. It never receives `d` or a target-generation seed. An actual structured query evaluates `F(a,b)` from those coordinates and returns `enc`, charging:

- one query for each requested `(a,b)`;
- every scalar multiplication used to form `[a]G` and `[b]Q`, including verification;
- every group addition;
- all base-field/scalar-field additions, multiplications, inversions and exponentiations used by interpolation, root/list extraction and certificate checking.

The base-line reconstruction queries `F(s,0)` at `s = 0,1,2`, interpolates `H`, then queries the distinct held-out points `s = 3,4`. Any held-out mismatch returns `high_degree_or_non_polynomial`. There is no larger-degree retry, candidate-side full-domain evaluation, BSGS, rho, lookup-table join or enumeration fallback.

After a valid reconstruction, root extraction computes the roots of `H(D) - enc(Q)` algebraically over `F_r`. A second structured query `F(1,1)` gives the polynomial equation `H(1+D) = F(1,1)`; the two root lists are intersected. Only linear/quadratic formulas and Tonelli-Shanks square roots are allowed. Tonelli-Shanks nonresidue trials are capped at 32, root lists at 8, and root/list work is fully counted. Scanning `D = 0..r-1` is forbidden in the candidate.

## Exact certificate

A successful candidate emits:

1. the complete public curve/generator/target coordinate record;
2. all query pairs and returned symbols, including failed checks;
3. the interpolated coefficients `H`;
4. both root lists and their intersection;
5. the recovered scalar `d`;
6. the charged-cost ledger; and
7. a replay certificate.

Independent group replay uses affine double-and-add separately from the solver's scalar-multiplication route. It checks that `G` and `Q` are on the curve, `[r]G = O`, every query transcript entry against `[a]G + [b]Q`, `H(a+b*d) = F(a,b)` for every transcript entry, and exactly `[d]G = Q`. The certificate is exact only if every check passes. Synthetic planted controls use algebraic replay against their planted polynomial and planted `d`; they are labeled synthetic and are not ECDLP recoveries.

## Controls

- Planted positive: synthetic even quadratic words `chi(s) = c0 + c2*s^2` with `c2 != 0`, planted nonzero `d`, over `r in {17,31,61,127}`. These test line interpolation, root/list intersection and exact algebraic replay.
- Coordinate-only positive controls: every actual target is constructed as `[d]G` and then passed to the solver only as `(x,y)`. An actual curve that satisfies the frozen degree hypothesis is a valid positive; no actual word is altered to force one.
- Wrong-`d` null: base-line responses come from `G`, but target-dependent responses come from `[d_wrong]Q` rather than the target `Q`, with `d_wrong != 1`. Exact recovery against `Q` must fail.
- Random-permutation null: a seeded permutation of the `r` base-word symbols replaces `chi`, with target responses evaluated through the permuted word. Pre-outcome amendment A1 (2026-12-22): if the sampled permutation leaves the value word unchanged, swap the first two positions with different values so the null is genuinely different from the actual word. It must be rejected as high-degree/non-polynomial or fail exact replay; no output may be promoted from an unverified root.
- Direct-join reference: a separate baseline enumerates `[s]G` for every `s in F_r`, builds the `x -> {s,-s}` join, looks up `Q`, and independently replays the selected sign. This full-enumeration reference is never called by the candidate.

## Frozen public ladder and replicates

For each `p in {3,5,7,11,19,31}`, enumerate `a,b` lexicographically over short Weierstrass curves with nonzero discriminant. Select the first curve whose full group order `r` is prime and satisfies `r > p`; select the lexicographically first nonidentity affine point as `G`. If no such curve exists for a `p`, emit an explicit `instance_unavailable` row and continue. These six diagnostic sizes are always run, including failures.

Three target replicates per available instance use the frozen streams in `seeds.json`; `d = 1 + (stream mod (r-1))`. All targets and query responses are public synthetic fixtures. Evaluator-only construction holds `d`; the solver receives only coordinates. No target is used to tune parameters.

The larger panel `p in {47,71,107}` is escalation-only. It may run only if every available actual diagnostic instance with `r > 6` has exact replayed recovery and every such recovery passes the query/work gate below. Otherwise emit `escalation_not_admitted`. Synthetic positive controls do not admit escalation.

## Frozen accounting and gate

Accounting uses explicit operation units, not wall time:

- scalar multiplication or actual structured query: 64 units each, plus one unit per group addition not already represented by a scalar multiplication;
- scalar-field addition/subtraction: 1;
- scalar-field multiplication: 2;
- inversion: 16;
- field exponentiation: 8 plus 2 per multiplication and 1 per squaring performed by its implementation;
- interpolation, root extraction, list intersection and every verification are included in the arm that performs them.

Both arms report raw counts and derived units. Direct join charges one scalar multiplication per enumerated scalar plus its final replay multiplication. The candidate's coordinate read of `Q` costs zero queries; the second structured query and all candidate replay multiplications are charged.

A recovery is below the frozen gate only when all hold:

1. exact independent group replay succeeds;
2. candidate actual queries `< r` (the coordinate read is not a query);
3. candidate scalar multiplications `< r`;
4. candidate total units `< direct-join total units` on the same target;
5. no candidate full-enumeration or forbidden fallback occurred.

Escalation additionally requires the gate at every diagnostic size, not an average or selected best case. No sub-rho or asymptotic claim is permitted from these toys.

## Kill and decision rules

- `high_degree_or_non_polynomial` on any actual word kills that instance and forbids increasing `k` or enumerating the missing points.
- Any pseudorandom/permuted word that produces a replayed recovery is a control failure and invalidates the run.
- Any candidate full-field scan, uncharged root/list step, or enumeration fallback is a protocol violation and invalidates the run.
- Root-budget exhaustion, ambiguous replay failure, wrong-`d` acceptance and certificate mismatch are retained as failures.
- Only exact replayed recovery below every gate can escalate. Positive synthetic controls do not admit escalation or establish ECDLP recovery.
- The mechanism decision is `local_low_degree_witness_only` unless all actual diagnostic instances pass; a failure is reported with its exact scope. Toy outcomes support no sub-rho claim.

## Execution and replay

Implementation is Rust in `suite/src/cryptanalysis/relation_local_decoder.rs`, exposed through `ca-icx relation-local-decoder`. The run emits one JSON object per case with all successes and failures, source revision, protocol/seed hashes and exact command. A repeated frozen case must be semantically identical excluding wall timestamps. At least one positive, wrong-`d`, permutation and actual direct-join case is replayed from the emitted certificate.

Checks before results are cited:

```
cd suite
cargo fmt --all -- --check
cargo test --release --lib relation_local_decoder
cargo clippy --release --lib --bin ca-icx --test icx -- -D warnings
```

Raw outputs and a source-linked report, diagram and PDF are retained under this directory. This is an operation-count correctness/cost experiment, not an isolated wall-time benchmark.

## Sources checked before freezing

- `crypto-autoresearcher:knowledge/leads/ecdlp/ic-prime/LEAD-ICP-public-score-list-decoder.yaml`: adjacent global AG score/list-decoder lead; its direct-join accounting is relevant, its global mechanism is not reused.
- `crypto-autoresearcher:knowledge/leads/ecdlp/` search for local correction/list recovery and relation codewords; no matching local-line ECDLP entry found in the searched corpus. Atlas CLI summary/match was attempted and failed because the checkout lacks `orchestration/research-priority.yaml` and its Python import path is incomplete; this is a tooling limitation, not evidence of absence.
- Shared KB CLI `scripts/research-kb status|search` was attempted; no `research-kb` executable is installed. No KB `source_id` is available. Public literature fallback: Sudan/Gopalan-Klivans-Kopparty local/list decoding background and Yekhanin's survey, <https://www.microsoft.com/en-us/research/wp-content/uploads/2016/02/LDC_now.pdf>; Kopparty-Saraf survey, <https://sites.math.rutgers.edu/~ss1984/ltcldc-survey.pdf>.
- Newest repository session log read: `docs/session-logs/2026-12-19.md`.

## Active-file blocker

`docs/ACTIVE.md` is intentionally untouched under the task's explicit reservation exception. `conductor check --scope path:docs/ACTIVE.md` returned `block_conflict` for T-952 (the prompt anticipated T-948); checks for this research directory and the planned Rust module/CLI paths returned `Clear`. The draft PR and this protocol are the lane tracking record.
