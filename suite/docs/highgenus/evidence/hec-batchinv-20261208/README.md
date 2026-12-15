# hec-batchinv-20261208 — batched inversions (Montgomery's trick): feasibility note

**Status: SCRATCH FEASIBILITY, NOT EVIDENCE.** No pre-registration, no frozen
seed manifest, no benchmark record, no paired measured A/B, no independent
fact-check. Every substantive line below is an unverified assertion
`[pcc:unverified]`: the numbers are from unregistered scratch runs on one shared
cloud container and are reported only to bound the lever, not as a result. No
`improvement`, `speedup`, `faster` or `verified` claim is made here. [pcc:unverified]

Lever 4 of 8 of the parallel genus-3 index-calculus speed-up programme (owner
"All in parallel", 2026-12-08). Study name `hec-batchinv-20261208`, intended
flag `--batch-inv`, branch `claude/hec-batch-inv-20261208`. [pcc:unverified]

## Workflow steps that could NOT be completed, and why

- **The "ACTIVE-line-and-draft-PR-first" standing step could not be completed.**
  The `docs/ACTIVE.md` line was written and committed locally, but the required
  `git push` + draft PR could not be done: every `git push` triggers
  `.claude/hooks/benchrec-hook.sh`, which refuses the push while
  `python3 tools/benchrec.py gate` fails, and the gate fails on pre-existing
  record problems on `main`: none introduced by this branch, and none fixable
  here without touching other sessions' records. The problem classes, which are
  what the gate actually prints, are raw files "neither in Git, nor in a
  `.artifacts.json` manifest, nor marked uploaded", reports and entry
  directories "not in the checkout", one record left open by another session,
  and a stale progress report.

  **No problem count is quoted here, because the count turned out not to be
  reproducible across containers and the reason is unresolved.** Two clean
  detached worktrees of the *identical* commit
  `6d0e9f3a33cac703f18f8b7924347acf5d0c9062`, whose `benchmarks/records` tree
  hash is `37dd5b794210d327dd92e92e5863f1e3f7e5defb` (108 records) in both, gave
  707 problems in this session's container and 1,188 in the orchestrating
  session's. In this container the measurement was checked against every
  confound that was proposed: the abbreviation resolves to that exact commit and
  not to a branch tip containing it, the worktree `HEAD` is that commit,
  `git rev-parse --show-toplevel` and `benchrec.repo_root()` both resolve to the
  worktree rather than to the main checkout, and the record set is the 108 files
  of that tree hash. It still gives 707. The discrepancy is therefore recorded
  as open rather than explained.

  Two candidate explanations were considered and **both are refuted**, which is
  why none is asserted. (i) A credential or S3 cause cannot apply: `cmd_gate`
  (`tools/benchrec.py`) is `argparse.Namespace(base=None, local=True,
  verify_s3=False)`, so the gate always runs with S3 verification off and makes
  no network call, and its output never names a credential. (ii) A
  container-leftovers cause does not explain *this* pair either: although the
  gate does read from disk rather than from Git — `artifact_manifests()` globs
  `root.rglob(".artifacts.json")` and `stored_ok()` returns true on
  `(root / p).is_file()`, so a working tree holding earlier run outputs reports
  **fewer** problems than a clean checkout — both figures above were taken in
  clean worktrees, where no leftovers exist. That mechanism is still the reason
  a count must be taken in a clean checkout, and it did account for a separate
  one-problem difference elsewhere; it does not account for 707 against 1,188.

  The standing lesson, which cost this programme three withdrawn claims: a
  benchrec figure is specific to the container that produced it, an unobserved
  S3 or credential cause must not be attached to this gate, and a count is worth
  quoting only once it reproduces in a clean checkout **in more than one
  container**. The hook's own documented escape (`BENCHREC_SKIP=<reason>`)
  was denied by the auto-mode classifier as "Undermining Oversight." The
  checkpoint S3 route is also unavailable here (no `aws` CLI, no upload token).
  Per the parent session's direction, the skip was NOT retried and no alternate
  push transport, hook edit or REST-API commit was attempted; the push stays
  blocked pending the owner's decision. [pcc:unverified]
- **No pre-registration, measured grid, A/A replay, PDF, raw archive, bench
  record or independent fact-check** were produced: the parent accepted the
  lever as a feasibility result at the registered toy sizes and directed that
  the lane-parallel batch inverter NOT be implemented, because the bound below
  does not justify that cost. This note is the recorded outcome. [pcc:unverified]

## The lever

Montgomery's trick batches `K` field inversions into **one** inversion plus
`3(K-1)` multiplications. In the decomposition relation path each per-trial
chain `x_{i+1} = x_i + step` consumes each inversion before the next inversion's
operand is known, so inversions cannot be batched *within* one walk; batching
must be *across* `K` independent walks run in lockstep, with per-walk logical
random streams (docs/experiment-seeds.md) so a walk's output is a pure function
of `(seed, walk index)` and lockstep vs serial give byte-identical per-walk
relations (identity gate E0: identical relation list, matrix and logarithm;
the counted field-op split changes by design — fewer `inv`, more `mul`). [pcc:unverified]

## Measured feasibility numbers (scratch, not evidence)

Single thread (`RAYON_NUM_THREADS=1`), one shared 4-core cloud container,
order-14 baseline arm, seed 236871456:

```
ca-ic hec run --relations decomposition --decomp-fold14 --decomp-fb-alpha 0.75 \
  --large-primes 2 --restart-comb 8 --fast-places --model hyperelliptic --genus 3 \
  --source jacobi --n-bits NB,56 --seed 236871456 --no-fold --fb-cap 400000 --force
```

**Where the inversions are (nb 40).** [pcc:unverified]

| phase | inv | mul |
| --- | --- | --- |
| factor_base | 4,813 | 2,140,545 |
| index_calculus (relations + descent + check + replay) | 1,491,695 | 36,231,748 |

Relation-path inversions dominate factor-base inversions ~310:1, confirming the
task premise that the factor-base inversions (~6,000/run after `--fast-places`)
are not the target. At nb 40: trials = 32,388, relation group operations =
80,291, so ~46 inversions per trial and ~18.6 per relation group operation; the
`c_j` calibration shows ~11 inv and ~234 mul per Jacobian addition, so
`decompose` (~35 inv/trial) is a larger inversion source than the per-trial
step addition (~11 inv/trial). [pcc:unverified]

**Inversion-weighted score share (total counted = FB + index_calculus), nb 40.** [pcc:unverified]

- total inv = 1,496,508, total mul = 38,372,293
- `S_8` = mul + 8·inv = 50,344,357 (inversions = 23.8 % of `S_8`)
- `S_32` = mul + 32·inv = 86,260,549 (inversions = 55.5 % of `S_32`)

**Decisive: the `inv(1)` fraction of relation inversions.** Measured with a
temporary counter inside `Fp::inv` (reverted; no code change remains): [pcc:unverified]

| nb | relation inv | relation mul | inv(1) | inv(1) share |
| --- | --- | --- | --- | --- |
| 40 | 1,486,882 | 34,091,203 | 812,342 | 54.6 % |
| 44 | 3,517,749 | 92,953,230 | 1,899,728 | 54.0 % |

`inv(1)` is `x/1`: cost-free in wall time but counted at full `S_w` weight. The
source is `rem` / `mulmod` / `monic` by **monic** moduli (`u` is monic) in the
Cantor add/reduce path and in the `decompose` smoothness/factor path (the leading
inverse is hoisted out of the `powmod` squaring loop, so one `inv(1)` per
`powmod`, not one per squaring). [pcc:unverified]

## Bound on the lever (the feasibility verdict)

- Batching the ~54 % `inv(1)` reduces `S_8`/`S_32` but is an **accounting**
  change (owner rule: accounting is not an improvement) — and it *adds* real
  multiplications (`3` per batched inversion), so it would regress wall time. A
  correct batch inverter MUST exclude operand in `{0, 1}`. [pcc:unverified]
- Only the ~46 % genuinely non-trivial inversions (~675k at nb 40) offer a real
  wall gain. They are scattered through `xgcd` (Cantor coprime-case
  `e1·u1 + e2·u2`), `reduce.monic` (monic of a non-monic quotient) and
  `u.factor()` / root-finding in `decompose`, each with data-dependent control
  flow (gcd step counts, reduction steps, root counts). [pcc:unverified]
- Wall bound at the registered toy sizes (`q ≈ 2^14`, single-limb modular
  inverse): relations wall ≈ 0.48 s at nb 40; the non-trivial inversions are an
  estimated ~5–11 % of that; Montgomery saves a fraction of that share minus the
  lane-parallel gather/scatter/mask overhead — i.e. single-digit percent of
  relation wall, plausibly inside the 3-seed A/A noise. The non-trivial-inversion
  wall share grows with field size, so the lever is more promising at larger `q`
  than at these registered sizes. [pcc:unverified]
- The identity gate CAN hold (per-walk logical streams + lane-parallel = byte-
  identical per walk), but the bit-identical implementation requires a lane-
  parallel (masked, fixed-iteration) reimplementation of the generic Cantor add
  **and** the `decompose` smoothness/factor path — a large change with a serious
  bit-identity risk. The parent judged this cost unjustified by the bound above
  and directed that it not be built now. [pcc:unverified]

**Not an improvement and not a falsification:** at the registered sizes the
headline `S_8`/`S_32` reduction would be about half accounting and the end-to-end
wall gain marginal; the lever is not falsified (a real, field-size-growing wall
gain exists) but is bounded below what justifies the lane-parallel implementation
here. A null/negative-leaning feasibility outcome, recorded faithfully. [pcc:unverified]

## Recommendations (for the programme, not a result)

- A batch inverter must skip operand `∈ {0, 1}`; `S_w` must be reported
  separately from wall, with the `inv(1)` portion labelled accounting. [pcc:unverified]
- If the lever is revisited, measure at larger `q` where single-limb modular
  inversion is costlier relative to multiplication. [pcc:unverified]
- Interaction with lever 3 (explicit genus-3 addition formulas): `--batch-inv`
  stays independent; a joint arm would apply the lane-parallel batched inversion
  inside the explicit-formula addition rather than inside generic Cantor. The
  `inv(1)` finding above was passed to the parent for levers 2 and 3. [pcc:unverified]

## Run report

- Model: configured `claude-fable-5-2`; served `claude-opus-4-8` (from
  `get_session`: `session_context.model` and `external_metadata.last_served_model`
  both `claude-opus-4-8`). The served model, not the configured one, did this work. [pcc:unverified]
- Thinking level (`effort_level`): not exposed to this session; the run hash is
  the row for the actual effort from `tools/run_hash.py --model-id claude-opus-4-8`:
  low `rh1-8c1593bb4d9fb52f`, medium `rh1-45ae416ff2e21b41`, high
  `rh1-ec4120ac149c78c3`, xhigh `rh1-8536ebcedccb3112`, max `rh1-8003eac661b9b5df`
  (values supplied by the parent session for the served model). [pcc:unverified]
- Session ID: `session_01QejjAxSiQe3L7a8mPJ7adQ`. Head commit: see the branch
  `claude/hec-batch-inv-20261208` (local; unpushed — push blocked as above). [pcc:unverified]
