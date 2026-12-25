# Local correction/list recovery of an ECDLP relation codeword

Study: RLD-20261223-v1, PR #3421. Decision: **negative-for-this-protocol / local_low_degree_witness_only**. All outcomes in this report are `[pcc:unverified]`.

## Question and mechanism

Can structured local queries `F(a,b)=x([a]G+[b]Q)` recover `d` from a relation codeword with fewer queries and charged work than a direct `x`-coordinate join? The implementation tests a precise algebraic route rather than assuming that an ECDLP word is a Reed–Solomon or Reed–Muller codeword.

For a prime-order generator `G` of order `r`, `p<r`, and coordinate-only `Q=[d]G`, define

- `chi(s)=enc([s]G)`, with `enc(O)=p` and affine `enc((x,y))=x` in `F_r`;
- `C_{G,Q}(a,b)=chi(a+bd)` as the relation codeword;
- `(H,d)` as the recovery word, where `H` is a quadratic candidate for `chi`.

The candidate queries `F(s,0)` at `s=0,1,2`, interpolates `H`, and checks `s=3,4`. A mismatch returns `high_degree_or_non_polynomial`. On success it computes algebraic roots of `H(D)-enc(Q)` and `H(1+D)-F(1,1)`, intersects the lists, and replays candidates. Root extraction uses linear/quadratic formulas and Tonelli–Shanks; it never scans the scalar field. There is no higher-degree retry, rho/BSGS, direct-join call, or full-enumeration fallback in the candidate.

The exact certificate carries the public curve/generator/target coordinates, polynomial, complete transcript, both root lists, recovered scalar and operation ledger. Independent affine replay checks curve membership, `[r]G=O`, every transcript query, every polynomial relation, and `[d]G=Q`. Solver queries use the suite's BigUint/Jacobian route; independent replay uses a separate `u64` affine implementation.

## Frozen protocol and accounting

The initial protocol was committed before implementation at `ec8137b5ee`. Pre-outcome amendment A1 required a value-changing permutation null, documented the small-instance guard and pinned the exact BLAKE3 stream layout. The executable refuses changed hashes:

- protocol: `37043f73d06ef0ed3c09b4ac95f191b80897b8eefd708acac3d7a8e5edce3460`;
- seeds: `117b6549bced15699556a5d637b0e2bf26dddfe62460525b9a219a13349d7096`.

Six diagnostic fields `p={3,5,7,11,19,31}` and three replicates were always run. The deterministic first-curve rule produced `(p,r)=(3,7),(5,7),(7,13),(11,13),(19,23),(31,43)`. Larger fields `{47,71,107}` required exact independent recovery below every query/scalar/work gate on every available actual diagnostic with `r>6`. Synthetic positives cannot admit escalation.

Every structured query, scalar multiplication, group addition, interpolation operation, exponentiation, inversion, root call, list operation and verification is charged. A query or scalar multiplication costs 64 units, with the remaining frozen weights in `PROTOCOL.md`. These are operation-accounting units, not timings. Direct join is a separate reference that enumerates `[s]G`, joins `x -> {s,-s}`, and independently replays the selected sign.

## Outcomes

The real `ca-icx relation-local-decoder` command emitted 85 rows, then a second invocation produced byte-identical output:

- **Actual candidates:** 0/18 exact; all 18 stopped at the first held-out point with `high_degree_or_non_polynomial`.
- **Direct join:** 18/18 exact with independent group replay.
- **Planted quadratic positives:** 12/12 exact with six queries, and all passed the synthetic query/work gate.
- **Wrong-`d` and random-permutation nulls:** all 36 frozen null rows rejected at the first held-out base-word degree screen; no wrong scalar was accepted. These rows contain no `F(1,1)` target-dependent query and provide no target-dependent null coverage.
- **Escalation:** `escalation_not_admitted`; the larger panel did not run.
- **Protocol checks:** no candidate enumeration, no query-cap violation, no direct-join failure and no planted-control failure.

Each actual rejection used four queries and cost 481 units. The 18 actual rows comprise six unique target-independent curve/base-word transcripts, each repeated across three targets; they are not 18 independent degree tests. The direct-join work grew with group order:

| `(p,r)` | actual outcome | candidate queries / units | direct units over replicates |
|---|---|---:|---:|
| `(3,7)` | 3/3 high-degree exits | 4 / 481 | 606–754 |
| `(5,7)` | 3/3 high-degree exits | 4 / 481 | 606–754 |
| `(7,13)` | 3/3 high-degree exits | 4 / 481 | 996–1144 |
| `(11,13)` | 3/3 high-degree exits | 4 / 481 | 996–1144 |
| `(19,23)` | 3/3 high-degree exits | 4 / 481 | 1646–1794 |
| `(31,43)` | 3/3 high-degree exits | 4 / 481 | 3094 |

The 481-unit rows measure a cheap rejection, not a recovery. No candidate cleared exact recovery, so no actual recovery/query/work ratio or sub-rho statement is available.

The 12 planted positives confirm that interpolation, algebraic roots, list intersection and replay work when their degree assumption holds:

| `r` | recovered | queries | candidate units | model direct units |
|---:|---:|---:|---:|---:|
| 17 | 3/3 | 6 | 864–868 | 1216 |
| 31 | 3/3 | 6 | 731 | 2112 |
| 61 | 3/3 | 6 | 867 | 4032 |
| 127 | 3/3 | 6 | 747 | 8256 |

These are synthetic algebraic controls, not ECDLP recoveries and not escalation evidence.

## Controls and replay

Release unit controls cover exhaustive quadratic-root comparisons against test-only ground truth, planted positives, wrong-`d` rejection, random permutations, tampered transcripts, high-degree early exit, deterministic panel replay, every diagnostic BigUint/affine scalar multiple, and every nonzero target scalar on the order-seven group. The supplementary wrong-`d` control on a planted quadratic reaches both root extractions, explicitly asserts the nonempty candidate intersection `{13}` (the `-d` root), and then rejects that candidate's transcript against the correct planted word.

The frozen raw files are each 64,644 bytes, below the repository's 64 KiB data threshold:

- `results.jsonl` and `replay.jsonl`, both SHA-256 `64854f2a265a204b260d816ac15c8b867552ceee7c4a3be24e1f3cebf753e8a7`;
- `summary.json`, with all six validation predicates true;
- `TABLES.md`, containing every actual and synthetic row.

The replay used the same public protocol and seeds but a fresh output path; `cmp` accepted exact equality. This is bitwise repeatability, not independent sampling or signed verification.

## Additive v2 provenance and certificate replay

V2 preserves the v1 JSONL and repeats the frozen panel with `rld.experiment-row/v2` provenance. Every row carries source revision `f757300f96cbbbcf2fd1b9cbd923073123e14c13`, protocol SHA-256 `b3b46a7af3581110e7590c3f3f4012079c82440f721a3ee3bc3074d6afa58601`, seed SHA-256 `73e204ffcddb024b4dff3ef339ff48dae342feec0f64b58081ed1ecd6d34a283`, and the exact CLI command. Every row also has an `rld.replay-certificate/v2` with the original charged ledger and explicit reason; negative certificates have no recovered scalar.

The Rust `relation-local-replay` command consumes the emitted JSONL and never invokes the fixture generator. It replays actual, wrong-`d`, permutation, direct, synthetic and escalation rows, binds row/certificate identity/cost/replicate fields, and emits certificate SHA-256 plus original and replay charged ledgers. The final run replayed **85/85** certificates. Generated rows have SHA-256 `89467104235254a596361481261aaca1785920a45d8c09f5dd0f3953f9a45a45`; certificate replay has SHA-256 `40da5a51af2722df43c93ae75ddcb5ee4f142636b60c7556c3c3af2be4250c63`. Deterministic gzip copies are `results-v2.jsonl.gz` and `certificate-replay-v2.jsonl.gz` [pcc:unverified].

The initial v2 generation/replay is separately preserved as `results-v2-initial.jsonl.gz` and `certificate-replay-v2-initial.jsonl.gz`, with raw hashes `aed0c367ab6ce912f2dd2ed623ca825e5d1e3007ef79383a13e541f87fe3a3a5` and `9f43832a50098baedb23197a890f81f4e5920563acac3256fab702883946a760`. V2 wrong-`d` responses consume the declared `wrong-d-delta` stream, rejecting any draw that yields the identity. The supplementary root-stage null asserts candidate intersection `{13}` before rejection. Frozen actual and permutation nulls remain first-held-out/base-word-degree-screen controls only [pcc:unverified].

## Interpretation and next step

The local algebra is real and succeeds on its planted low-degree class. The actual ECDLP words in the frozen panel do not belong to that class, so the decoder stops before target root extraction. The result does not prove that every curve lacks a low-degree word, and the constant-cost rejection must not be presented as a recovery improvement. `[pcc:unverified]`

The named obstruction and discriminating follow-up are in `problems/relation-codeword-low-degree-obstruction.md`: either construct a nontrivial certified quadratic scalar-to-`x` family that passes every actual gate, or prove a minimal-degree lower bound for a stated curve family. A different local code would require a new mechanism and frozen protocol. `[pcc:unverified]`

## Checks and limitations

- `cargo test --release --lib relation_local_decoder`: 9/9 controls passed on the final source, including the root-stage wrong-`d` unit control; 4593 unrelated tests were filtered out.
- `cargo test --release --test icx relation_local_decoder_runs_frozen_controls_through_the_cli`: passed.
- V2 `cargo test --release --lib relation_local_decoder`: 10/10 controls passed, including all-certificate replay and tamper rejection. V2 release build and CLI generation/replay integration passed. Raw outputs are retained under `logs/`.
- `cargo build --release --bin ca-icx`: passed in 11m16s; a fresh run from that binary reproduced all 85 rows and the frozen SHA-256.
- Changed-module `rustfmt --check`: passed. Repository-wide `cargo fmt --all -- --check` is red on pre-existing formatting in untouched files, beginning with `suite/examples/decomp_parallel_bench.rs`.
- Strict Clippy: no decoder diagnostics on `b82eab0424` or the final source. The v1 final gate had 40 pre-existing library errors; the final v2 gate had 42 pre-existing errors, beginning with `suite/src/cryptanalysis/sym_techniques/hash/characteristic_search.rs:611`. No lint was suppressed.
- CI `lab-parity` did not start because of the reported Actions budget restriction; this is documented on PR #3421. The same annotation was observed on review head `4934abbc4b` and on `d1f376305c`; the PR carries the current head/check state. Applicable checks remain a merge obligation.
- `docs/ACTIVE.md` was reserved by Conductor T-952 and left untouched. All lane paths passed Conductor checks.
- The shared KB executable was unavailable. Atlas CLI summary/match failed in the sibling checkout; the adjacent primary lead `LEAD-ICP-public-score-list-decoder` was read directly. No external atlas file was modified because this task is restricted to this worktree.
- No general mathematical theorem was minted and no Lean proof is claimed; the outcome is a finite empirical protocol result.

## Sources and visual record

- Adjacent global mechanism: `crypto-autoresearcher:knowledge/leads/ecdlp/ic-prime/LEAD-ICP-public-score-list-decoder.yaml`. Its public-score/global AG-list-decoder route is not this local-query mechanism.
- [Harvard CS225, Local List-Decoding](https://people.seas.harvard.edu/~salil/cs225/spring07/lecnotes/lec21.pdf): Reed–Muller line restrictions and RS list decoding.
- [Kopparty–Saraf, Local Testing and Decoding of High-Rate Error-Correcting Codes](https://sites.math.rutgers.edu/~ss1984/ltcldc-survey.pdf): low-degree line restriction and local correction background.
- [Yekhanin, Locally Decodable Codes](https://www.microsoft.com/en-us/research/wp-content/uploads/2016/02/LDC_now.pdf): local decoding/list-decoding survey background.
- Newest repository log read before the work: `docs/session-logs/2026-12-19.md`.

`diagram.svg` is the explanatory visual source and is included in `report.pdf` by `render.sh`. No canonical graph was changed: this is a new isolated diagnostic with no previously maintained local-decoder graph. Exact commands, environment and build history are in `RUN_MANIFEST.md`; decisions are in `DECISIONS.md`.
