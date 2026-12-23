# Mordell–Weil basis completion with known-log reductions

Status: exact rational-lift arithmetic and development controls are implemented. Amendment 06 corrects the initial
relation quotient: the initial residual counts below are superseded-instrument evidence, and the claimed
target-bearing residual relation is withdrawn as negation closure. Corrected replay results are stated separately.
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
quotients are classified as tautology closure; nonzero residual classes are projectively canonicalized and
deduplicated. Only those residuals enter the modular system. Every auxiliary point has a distinct unknown reduction
logarithm. Exact RREF must determine the target and every auxiliary simultaneously; otherwise recovery is refused.
Every candidate is independently checked by the coordinate evaluator as `[d]G=Q`.

Implementation: `suite/src/cryptanalysis/mw_basis_completion.rs`, CLI `ca-icx mw-basis-completion`, and controls in
`suite/tests/icx.rs`. Protocol and six amendments are in this directory. `[pcc:unverified]`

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

## Corrected honest development outcome

The corrected F7 pair covered all 12 coordinate targets with zero errors and byte-identical JSON SHA-256
`998cd021d25c473dc32433ed4ff3c7fabeba98cf44cdf95929aeb90a499edf87`; both stderr files are empty. Corrected
ca-icx SHA-256 is `08ffad3abe09f67079688448005da30c7d03b6675c74061a111d6df9cde89cbe`, bound to source commit
`62787dd3e4`. `[pcc:unverified]`

| Corrected F7 observable | Exact result |
| --- | ---: |
| Coordinate targets / forced cases | 12 / 2 |
| Retained relations after exact quotient deduplication | 15 |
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

- `cargo test --release --lib mw_basis_completion`: 5/5 passed after the exact tautology-quotient correction.
- `cargo test --release --lib xedni_solver`: 13/13 passed.
- `cargo test --release --lib prime_relation_hilbert`: 2/2 passed.
- `cargo test --release --test icx mw_basis_completion`: 1/1 passed.
- `cargo clippy --release --lib --bin ca-icx --test icx -- -D warnings`: failed on 41 inherited findings in other
  modules; the first run's sole new-module finding was fixed and the final run has no new-module diagnostic.
- `cargo fmt --all -- --check`: failed on broad pre-existing formatting differences across the crate. The new
  module is rustfmt-clean; unrelated formatter churn was reverted.
- Prose lint and `git diff --check` are run on the final documents.

`[pcc:unverified]` Original and corrected development reports are under `raw/development-p7/`,
`raw/development-p7-corrected/`, `raw/frozen-p67/` and `raw/frozen-p67-corrected/`; qualification logs are under
`raw/qualification/`. All 26 artifact entries passed remote verification with zero problems. Reproduce the development
arm with:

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
recovery is limited to the exact synthetic inputs and bounds. The 47 unevaluated F67 targets remain resource-blocked,
and a complete certified MW basis remains unavailable. `[pcc:unverified]`

## Sources and graphs

Checked the accepted `LEAD-ICP-char0-lifting-xedni-smoothness` and
`LEAD-ICP-lift-fixed-rank-fresh-mask-over-q` rows, `KN-LIT-021`, the prior lifting E2E report and
`problems/lifts-only-decode-existing-short-relations.md`. The KB executable is unavailable and the atlas wrapper
fails on missing `orchestration`; these are access limitations, not novelty evidence. Existing lifting/lead-map
figures were checked; no new curve, isogeny or transport map was produced, so canonical graphs remain current.
This study's source-linked summary is [REPORT.svg](REPORT.svg), with [REPORT.pdf](REPORT.pdf).
