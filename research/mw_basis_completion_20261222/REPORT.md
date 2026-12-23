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

Relations are classified as negation, line/known group sum, effective conic, torsion or residual. Only residual
relations enter the modular system. Every auxiliary point has a distinct unknown reduction logarithm. Exact RREF
must determine the target and every auxiliary simultaneously; otherwise recovery is refused. Every candidate is
independently checked by the coordinate evaluator as `[d]G=Q`.

Implementation: `suite/src/cryptanalysis/mw_basis_completion.rs`, CLI `ca-icx mw-basis-completion`, and controls in
`suite/tests/icx.rs`. Protocol and four pre-frozen amendments are in this directory. `[pcc:unverified]`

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

## Qualification and evidence

- `cargo test --release --lib mw_basis_completion`: 4/4 passed.
- `cargo test --release --lib xedni_solver`: 13/13 passed.
- `cargo test --release --lib prime_relation_hilbert`: 2/2 passed.
- `cargo test --release --test icx mw_basis_completion`: 1/1 passed.
- `cargo clippy --release --lib --bin ca-icx --test icx -- -D warnings`: failed on 41 inherited findings in other
  modules; the first run's sole new-module finding was fixed and the final run has no new-module diagnostic.
- `cargo fmt --all -- --check`: failed on broad pre-existing formatting differences across the crate. The new
  module is rustfmt-clean; unrelated formatter churn was reverted.
- Prose lint and `git diff --check` are run on the final documents.

`[pcc:unverified]` Raw development reports and qualification logs are under `raw/development-p7/` and
`raw/qualification/` with artifact-store manifests. All 10 entries passed remote verification with zero problems. Reproduce the development arm with:

```sh
suite/target/release/ca-icx mw-basis-completion \
  --input suite/tests/fixtures/mw_basis_control_p7.json --json
```

The frozen F67 command is documented in `PROTOCOL.md` but was not executed. `[pcc:unverified]`

## Precise missing capabilities

A certified MW basis requires more than this instrument provides:

1. rigorous canonical-height/local-height intervals with determinant and successive-minimum bounds, rather than
   floating duplication-limit approximations;
2. MW descent, saturation and torsion certification proving that the computed sublattice is the full relevant
   MW lattice;
3. a target-dependent lift family with a proved useful-relation construction or a charged completeness/yield bound.
   `[pcc:unverified]`

The bounded rational-`x` box and coefficient-bounded LLL search cannot prove relation absence. Zero non-forced
recovery is limited to the exact synthetic development input and bounds. Restored S3 checkpoint access is separately required
before the frozen F67 runs may start. `[pcc:unverified]`

## Sources and graphs

Checked the accepted `LEAD-ICP-char0-lifting-xedni-smoothness` and
`LEAD-ICP-lift-fixed-rank-fresh-mask-over-q` rows, `KN-LIT-021`, the prior lifting E2E report and
`problems/lifts-only-decode-existing-short-relations.md`. The KB executable is unavailable and the atlas wrapper
fails on missing `orchestration`; these are access limitations, not novelty evidence. Existing lifting/lead-map
figures were checked; no new curve, isogeny or transport map was produced, so canonical graphs remain current.
This study's source-linked summary is [REPORT.svg](REPORT.svg), with [REPORT.pdf](REPORT.pdf).
