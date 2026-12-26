# Mordell–Weil basis completion with known-log reductions

Status: exact rational-lift arithmetic and development controls are implemented. Amendments 06–09 preserve successive
quotient and receipt corrections. The initial and pre-review residual counts below are superseded-instrument
history. Independent review proved the remaining F7 residuals were tangent closure; the final review-07-v2 panel has
zero residual classes. Corrected replay results are stated separately.
Every empirical statement is `[pcc:unverified]`. No novelty, sub-rho performance or general-recovery claim is made.

## Construction and certificates

For each coordinate target `Q=(x,y)` on the public source curve, the solver constructs
`a_Q=(y^2-x^3-(y_G^2-x_G^3))/(x-x_G)` and `b_Q=y_G^2-x_G^3-a_Q*x_G`. Thus `G~` and `Q~` are exact points on
`E_Q/Q`, with the original curve and points recovered modulo `p`. Targets `Q=G` and `Q=-G` are forced known group
sums and excluded from honest positives.

The implementation enumerates a bounded set of additional rational points, computes a numerical canonical-height
pairing Gram matrix by eight exact `x(2P)` duplication steps, and greedily proposes a Mordell–Weil sublattice
completion. Continued-fraction proposals and relations from the existing modular-kernel/LLL path are accepted only
after exact rational group replay. Heights do not certify independence or a full MW basis.

Relations are reduced modulo an exact rational RREF basis of negations, signed lines and certified conics. Zero
quotients are classified as tautology closure; normalized nonzero quotients are used only for classification.
Every distinct certified modular representative is retained. Only residuals enter the modular system. Every
auxiliary point has a distinct unknown reduction logarithm. Exact RREF must determine the target and every auxiliary simultaneously; otherwise recovery is refused.
Every candidate is independently checked by the coordinate evaluator as `[d]G=Q`.

Implementation: `suite/src/cryptanalysis/mw_basis_completion.rs`, CLI `ca-icx mw-basis-completion`, and controls in
`suite/tests/icx.rs`. Protocol and ten amendments are in this directory. `[pcc:unverified]`

## Review-11 qualification binary provenance

`review-10-qualification.log` opened with pre-CLI hash `22e73ac3…`, measured before `cargo test --release --test icx
mw_basis_completion` linked the final CLI build. The affected panels then used SHA-256
`710a72f3d4cc37c3ae7f69cdfdc80380a5e4c79f178565fd815f8bb0019dd539` and receipt BLAKE3
`3dff6c4123d18e3cce67460c135045592ec4d160073e888393a0aa1c44d8efb9`. A probe independently confirmed that exact
binding, so the scientific outcomes do not require rerunning. `[pcc:unverified]`

The corrected `review-11-qualification.log` starts with `710a72f3…`, records 8/8 MW, 14/14 Xedni, 2/2 Hilbert and
1/1 CLI passing, and ends with the actual final retained executable SHA-256
`a9904f5b60c52eeb128bbea6946badb124827fee0efccd6d519d0168896a3675`. A fresh post-qualification probe on that
executable returns receipt BLAKE3 `8b0f7d7c1e13288c0b84847dda70674ac9e3f2d2f85a915812bd82c48575df5f`.
`BUILD-RECEIPT.md` preserves the complete command/build sequence and both final binaries.
`[pcc:unverified]`

## Review-10 zero-budget correction and qualification

The retained `review-09-tests.log` still records the original `7 passed; 1 failed` exact-RREF assertion. That file
and the separate reproduction failure receipt are preserved unchanged. Local reproduction confirmed that zero
budget with zero charged work incorrectly passed exact-RREF admission. `MwInvocation::check` now rejects
`max_operations=0` immediately, and the identical assertion passes without compensating fixture work.
`[pcc:unverified]`

The new `review-10-qualification.log` starts with execution source
`51d50de88c07be3c2dc263810fe253ca128f9e51` and ca-icx SHA-256
`22e73ac3a24d4bc1db5a970f8f4c110f2ec5f43f9f83faff51b96e6cc95ae2c5`, then records **8/8 MW**, 14/14 Xedni,
2/2 Hilbert and 1/1 CLI passing. This is the passing MW qualification receipt required by the final review.
`[pcc:unverified]`

The affected F7 result is unchanged: zero residuals and 10,565 operations, with byte-identical `.result` SHA-256
`6b9776169ca7e412f4771ba4202bcaa41e74a7e5a4f01e8b1315e962f048f427`. Full run hashes are
`d83db6a1df0f97bf37bb4b02baed9f7261ec7c4bdf328b87ed7e3710f945f8b3` and
`3f302208d3276d7d4b1baa1a1fd3407526a19f2925edc3105444fdb7593b222d`. `[pcc:unverified]`

Both affected F67 runs stopped inside `d=5` with zero residuals, one forced recovery and one aggregate error:

| Review-10 F67 receipt | Run 1 | Run 2 |
| --- | ---: | ---: |
| Targets evaluated | 5/52 | 5/52 |
| Elapsed milliseconds | 316,375 | 300,109 |
| Stop operations = aggregate work | 7,067 | 7,066 |
| Partial `d=5` row work | 205 | 204 |
| Residual relations | 0 | 0 |
| Full JSON SHA-256 | `0e79a43ce2d5114f30bafd401610c26d3e3d92d4b810b705b836b29d7c67269f` | `21344b8fcc199e06948f326b12a7569f0fcd670ca8e7b1191cb316bacc846d12` |
| Result SHA-256 | `847673ad353002296cc1fd6ec09ee73a9b89b506b9e8c1e1fbdfed93159d304f` | `c862eed7fd723d9855dfa9ccf7b5718a45363a9028dd02efc740ec56508779df` |

Both have one stop row with explicit resource/complete flags and 47 unevaluated targets. Result payloads differ in
partial work, so repeatability is unresolved. The new execution receipt uses binary BLAKE3
`3dff6c4123d18e3cce67460c135045592ec4d160073e888393a0aa1c44d8efb9`, with Git checkpoint snapshots
`20261223T045234Z-51d50de88c07` and `20261223T045950Z-51d50de88c07`. `[pcc:unverified]`

## Review-09 final resource enforcement and outcomes

The complete F7 panel again has zero residuals: 10 negation, 2 tangent/line, 2 conic and 5 known-sum closure, with
two forced recoveries and 10,565 diagnostic operations. Both `.result` payloads are byte-identical with SHA-256
`6b9776169ca7e412f4771ba4202bcaa41e74a7e5a4f01e8b1315e962f048f427`; full JSON SHA-256 is
`c5f18b47e23aadfba54699538811827e6f9d2c66eded193314f8104871cd0fab`. `[pcc:unverified]`

Both F67 invocations stopped inside `d=5`, with zero residuals and one forced replayed recovery. Each has exactly
one aggregate error and one row with `resource_limit_exceeded=true` and `complete=false`; every other row has both
flags in the expected false/true states. Stop operations now equal final aggregate work exactly, including current
target generation. `[pcc:unverified]`

| Review-09 F67 receipt | Run 1 | Run 2 |
| --- | ---: | ---: |
| Targets evaluated | 5/52 | 5/52 |
| Elapsed milliseconds | 301,969 | 300,277 |
| Stop operations = aggregate work | 7,047 | 7,059 |
| Aggregate errors | 1 | 1 |
| Partial `d=5` row work | 185 | 197 |
| Residual relations | 0 | 0 |
| Relation classes | 5 negation, 9 line, 6 conic, 34 closure | 5 negation, 9 line, 6 conic, 34 closure |
| Full JSON SHA-256 | `d6aff5acbd798ac88591234d1fb78e2315b4b4ab8e8f2fcf6d8ecb46f1e1934a` | `a72208cddc02e4e913a3201a407671854fd79d51912bac1cd95420d9922d4493` |
| Result SHA-256 | `4cc0bfc6b1496433ce1f815546b7a3689973a363e940eb6db5a1f6c2cacd9d78` | `a3ab8784cc1fa56bd7f647be85c34ac85e2015a0699d41cdd516b31f7a30a932` |

Both runs have `resource_limit_exceeded=true` and `complete=false` at aggregate level, with 47 unevaluated targets.
Their result payloads differ in the partial fifth target, so repeatability remains unresolved. Source
`faf6ba0590a6bc009b337dbfe7698c26a5859216` and binary BLAKE3
`d28641e6f8a6ac836d23a528b8d4f574015e0b69afb0650dd1533fc024c1aa36` are retained with exact invocations.
`[pcc:unverified]`

## Review-07-v2 final outcomes

The complete F7 development pair covered all 12 targets with zero errors. Canonical `.result` payloads are
byte-identical with SHA-256 `025e4bfb34f9f161f3d3f51791a9bc1980c47b05a2e665522add0696761659dc`; the full
reports have SHA-256 `bf3aebab0b6bfd4fbd4d527024201a6ee2d61901590fdc54044c851a9a640cf0`. Exact tangent and
repeated-support quotienting leaves **zero residual relations**: 10 negation, 2 tangent/line, 2 conic and 5
known-sum closure. Recoveries are exactly the forced `d=1,12` cases; non-forced positives are 0. Work is 10,565
diagnostic operations. The two former F7 residual classes are tangent closure, as independently proved by the
review. `[pcc:unverified]`

Both F67 invocations remained incomplete under setup-inclusive in-target resource checks. Their deterministic
result payloads differ because the resource stops occurred at different targets, so F67 repeatability is unresolved:

| F67 receipt | Run 1 | Run 2 |
| --- | ---: | ---: |
| Targets evaluated | 4/52 | 3/52 |
| Elapsed milliseconds | 304,274 | 305,359 |
| Total diagnostic work | 3,372 | 1,456 |
| Residual relations | 0 | 0 |
| Relation classes | 3 negation, 2 conic, 2 known-sum closure | 1 negation |
| Forced replayed recoveries / honest positives | 1 / 0 | 1 / 0 |
| Full JSON SHA-256 | `e7ec93fb7ca81e61fe85cfb2e78640fed2a6c343247f53d3afd3b9c7f9302407` | `f65c850b195d10970b22b42ec34c8581c3245bce283738a4e44932ece735428b` |
| Result SHA-256 | `22f19c5de67e671a5bbd640366c1e5c60a0b8d34d726c8398b671d0032d6b28b` | `bb93bc13d733f80a7e3b32bd70b53275d824d2f81d369f247bc46ceaea96da0c` |

Run 1 stopped inside `d=4`, retaining 251 partial-target operations; run 2 stopped inside `d=3`, retaining 247.
There are 48/49 unevaluated targets respectively. Both rows and aggregates have `resource_limit_exceeded=true` and
`complete=false`; this is not an absence result. `[pcc:unverified]`

The exact F67 reproduction command is:

```sh
suite/target/release/ca-icx mw-basis-completion \
  --input research/mw_basis_completion_20261222/mw_basis_p67.json --json
```

Receipts identify source `f3c9bf570614f43efd26b057bff9edbcb295f955`, binary BLAKE3
`ad9edcb1e500aa8fd73a1a6b967b7af22a85dcfa9be7a9470aa094cd269be634`, exact invocation and elapsed times. Git
checkpoint snapshot `20261223T031012Z-f3c9bf570614` admitted the panel, with pre-run-2 snapshot
`20261223T031747Z-f3c9bf570614`. `[pcc:unverified]`

## Initial development outcome (classification superseded)

Two invocations of the separate public development instance `E/F7:y^2=x^3+3`, order 13, `G=(1,2)`, completed all
12 coordinate targets with zero errors and byte-identical JSON. SHA-256 for both reports is
`9fb8befaa29beef60f3c44758291e58f2701c8e808cd620df3b6d93ce55aae0c`; both stderr files are empty. The
ca-icx SHA-256 is `8b55f01239ca1f2663840de5f10050619bec723885aa77a1522ed4fb5886894f`, bound to source commit
`77fed434ff`. `[pcc:unverified]`

| Honest development observable | Exact result |
| --- | ---: |
| Coordinate targets / forced `Q=G,Q=-G` | 12 / 2 |
| Certified relations, total | 19 |
| Negation / conic / residual classifications | 10 / 2 / 7 |
| Targets with residual relations | 3 (`d=3,8,10`) |
| Residual relations with nonzero target coefficient | 1 (`d=10`, coefficient `-1`, invertible mod 13) |
| Verified recoveries | 2, exactly the forced `d=1,12` cases |
| Non-forced honest positive targets | 0 |
| Errors / resource-limit hits | 0 / 0 |
| Total diagnostic work | 7,784 |

The initial instrument reported three residual relations each at `d=3,8` and a target-bearing residual relation at
`d=10`. Exact negation review later showed that the three representatives at each of `d=3,8` share one quotient
class, while the `d=10` relation is entirely negation closure. The target-bearing non-tautological interpretation is
therefore **withdrawn**. The original scalar refusal and replay results remain valid; corrected quotient counts are
reported below after replay. `[pcc:unverified]`

Work comprises 4 setup checks, 64 global-curve checks, 88 coordinate reductions, 96 rational-`x` evaluations, 96
square tests, 184 global group operations, 260 height duplications, 76 height pairings, 24 basis solves, 20 rational
reconstructions, 6,434 auxiliary-curve group operations, 10 LLL calls, 44 rational certificates, 19 classifications,
30 modular RREF operations, 329 source group operations and 6 replay group operations. The unweighted sum is 7,784;
no timing or Pollard-rho comparison is inferred. `[pcc:unverified]`

The planted `H=2G`, `T=3G` and `T-G-H` relations, 5077.a1 no-small-relation control, unknown-auxiliary rank
control and forced-target controls are implementation qualification only. They are never counted as honest search
results. `[pcc:unverified]`

## Pre-review corrected development outcome (superseded by tangent review)

The corrected F7 pair covered all 12 coordinate targets with zero errors and byte-identical JSON SHA-256
`998cd021d25c473dc32433ed4ff3c7fabeba98cf44cdf95929aeb90a499edf87`; both stderr files are empty. Corrected
ca-icx SHA-256 is `08ffad3abe09f67079688448005da30c7d03b6675c74061a111d6df9cde89cbe`, bound to source commit
`62787dd3e4`. `[pcc:unverified]`

| Corrected F7 observable | Exact result |
| --- | ---: |
| Coordinate targets / forced cases | 12 / 2 |
| Retained relations after historical quotient processing | 15 |
| Negation / conic / known-sum closure / residual | 10 / 2 / 1 / 2 |
| Residuals with nonzero target coefficient | 0 |
| Verified recoveries | 2, exactly forced `d=1,12` |
| Non-forced honest positives / errors / resource hits | 0 / 0 / 0 |
| Total diagnostic work | 8,640 |

The only residual classes occur at `d=3` and `d=8`. Each has original coefficient vector `[2,0,1,0]`, quotient
vector `[1,0,0,-1/2]`, target coefficient zero and modular rank one. Thus no residual relation determines the target,
and no non-forced recovery occurs. The earlier `d=10` candidate is correctly classified as known-sum closure.
`[pcc:unverified]`

Corrected work comprises 4 setup checks, 64 global-curve checks, 88 coordinate reductions, 96 rational-`x`
evaluations, 96 square tests, 976 global group operations, 260 height duplications, 76 height pairings, 24 basis
solves, 20 rational reconstructions, 6,434 auxiliary-curve group operations, 10 LLL calls, 132 rational
certificates, 19 classifications, 6 modular RREF operations, 329 source group operations and 6 replay group
operations. The unweighted total is 8,640. `[pcc:unverified]`

## Original frozen F67 execution (superseded classifier)

S3 checkpoint push and gate initially failed with HTTP 403, so the panel remained unexecuted during the F7-only
stage. Amendment 05 later authorized the documented Git fallback. Git push and gate succeeded at snapshot
`20261223T012136Z-6da3e4e4799a`, checkpoint commit `e062efe707fa5252a548cbc073305c2d10bad988`. Both original F67
invocations then ran and were byte-identical with SHA-256
`3d1f20400c26e2cfe685f181724613ceea54529c970705ae2d93608b03a180b4`. `[pcc:unverified]`

Each original run stopped after 3/52 targets at the 300-second cap with `resource_limit_exceeded=true`,
`complete=false`, one forced replayed recovery, zero honest positives and 2,513 diagnostic operations. The other 49
targets are unresolved. Their two residual-classified relations were subsequently identified as negation closure
and are withdrawn; corrected runs are reported separately. `[pcc:unverified]`

## Corrected F67 replay (resource-limited)

The corrected pair used Git checkpoint snapshot `20261223T020156Z-62787dd3e431`, with a second pre-run snapshot at
`20261223T020803Z-62787dd3e431`. Both invocations completed their resource-limited prefixes and were byte-identical
with SHA-256 `ba1eb5821c3d4dc7003b7b6a266236aed4df936d5ed4392c2c79c57d3c4f5f45`; both stderr files are empty.
`[pcc:unverified]`

Each run reached 5/52 targets before the 300-second cap with `resource_limit_exceeded=true`, `complete=false`, zero
residual relations, one forced replayed recovery and zero non-forced honest positives. It retained 55 relations:
6 negation, 6 line/known-sum, 6 conic and 37 known-sum closure. The remaining 47 targets are unresolved; this is a
bounded-prefix result and not an absence statement. `[pcc:unverified]`

Corrected F67 work was 6,756 operations: 4 setup checks, 26 global-curve checks, 40 coordinate reductions, 184
rational-`x` evaluations, 184 square tests, 1,609 global group operations, 296 height duplications, 43 pairings, 12
basis solves, 13 reconstructions, 3,853 auxiliary-curve group operations, 4 LLL calls, 221 rational certificates,
55 classifications, 0 modular RREF operations, 211 source group operations and 1 replay group operation.
`[pcc:unverified]`

## Qualification and evidence

- `cargo test --release --lib mw_basis_completion`: 8/8 passed after tangent, representative, CM and resource corrections.
- `cargo test --release --lib xedni_solver`: 14/14 passed, including HNF interruption.
- `cargo test --release --lib prime_relation_hilbert`: 2/2 passed.
- `cargo test --release --test icx mw_basis_completion`: 1/1 passed.
- `cargo clippy --release --lib --bin ca-icx --test icx -- -D warnings`: failed on 40 inherited findings in other
  modules; the first run's sole new-module finding was fixed and the final run has no new-module diagnostic.
- `cargo fmt --all -- --check`: failed on broad pre-existing formatting differences across the crate. The new
  module is rustfmt-clean; unrelated formatter churn was reverted.
- Prose lint and `git diff --check` pass on the final documents; `tools/prepush_research_gate.py --base origin/main`
  returns `STATUS: OK`. Full-crate formatting remains red on inherited differences, and PCC ledger verification is
  blocked by the inherited keyring parity difference unchanged from the assigned base.

`[pcc:unverified]` Original, corrected and review-07 reports are under `raw/development-p7*/`,
`raw/frozen-p67*/`, including `development-p7-review-07-v2` and `frozen-p67-review-07-v2`; qualification logs are
under `raw/qualification/`. All 89 artifact entries passed remote verification with zero problems. Reproduce the
development arm with:

```sh
suite/target/release/ca-icx mw-basis-completion \
  --input suite/tests/fixtures/mw_basis_control_p7.json --json
```

The frozen F67 command in `PROTOCOL.md` was executed in both the original and corrected panels described above.
`[pcc:unverified]`

## Precise missing capabilities

A certified MW basis requires more than this instrument provides:

1. rigorous canonical-height/local-height intervals with determinant and successive-minimum bounds, rather than
   floating duplication-limit approximations;
2. MW descent, saturation and torsion certification proving that the computed sublattice is the full relevant
   MW lattice;
3. a target-dependent lift family with a proved useful-relation construction or a charged completeness/yield bound.
   `[pcc:unverified]`

The bounded rational-`x` box and coefficient-bounded LLL search cannot prove relation absence. Zero non-forced
recovery is limited to the exact synthetic inputs and bounds. The 47 unevaluated F67 targets in the final runs remain resource-blocked,
and a complete certified MW basis remains unavailable. `[pcc:unverified]`

## Sources and graphs

Checked the accepted `LEAD-ICP-char0-lifting-xedni-smoothness` and
`LEAD-ICP-lift-fixed-rank-fresh-mask-over-q` rows, `KN-LIT-021`, the prior lifting E2E report and
`problems/lifts-only-decode-existing-short-relations.md`. The KB executable is unavailable and the atlas wrapper
fails on missing `orchestration`; these are access limitations, not novelty evidence. Existing lifting/lead-map
figures were checked; no new curve, isogeny or transport map was produced, so canonical graphs remain current.
This study's source-linked summary is [REPORT.svg](REPORT.svg), with [REPORT.pdf](REPORT.pdf).
