# Run manifest: radon-xline-20261223-v1

All measured and observational statements in the final report are
`[pcc:unverified]`. No PCC claim is minted and no benchmark record is created.

## Frozen identity

- Protocol: `research/radon_tomography_20261223/PROTOCOL.md`, introduced in
  commit `825af807438744fe8ed3f45c6014e1c852168ae3`, SHA-256
  `7deaa82902faf34a4555cc79bb4bb094c9f7904a87df373aabae295151a017c2`.
- Seed manifest: `research/radon_tomography_20261223/seeds.json`, SHA-256
  `5952a166470b3e2bb77346771cb2bae4a498b12c21c626e6193625d6ec188895`.
- Pre-outcome, invalid-instrument and independent-review amendments:
  `research/radon_tomography_20261223/AMENDMENT-20261222.md`. These do not alter
  the frozen seeds, instances, sample sizes or decision thresholds. Items 10-12
  explicitly narrow spectral accounting to the retained counted subset and
  candidate evidence to the retained summaries; no complete candidate score
  vector is retained. They also scope the `Omega(r)` observation to this
  full-x-line materialization/all-candidate design. No new measurement is
  introduced, and the valid raw-output/replay hashes below are unchanged.
- Initial implementation: `a9ce7bd30c`; corrected measured implementation:
  `97d3ccc0eb`. Corrected `suite/src/cryptanalysis/radon_tomography.rs` SHA-256:
  `cbf67f2a12438bcc5cc9f93311167594aa7fe34a5c37db245036c68eaf02552d`.
- PR: <https://github.com/isogeny-labs/cryptanalysis/pull/3419>. Conductor:
  T-953. `docs/ACTIVE.md` stayed untouched because T-952 holds a blocking
  reservation; T-948 was already done.
- Toolchain: Rust 1.99.1 (`58cf8f9c3`, 2026-10-13), Cargo 1.99.1
  (`5f94df478`, 2026-08-27), release/optimized. Hardware and placement:
  `execution-manifest.json`, SHA-256
  `45444f3f44308736c5bcad3a458bc065a1a15cb9ba8c530f3fe7ee14465bab46`.
  The shared host is not a timing-isolation tier; the study uses counted work.

## Controls before the valid panel

Exact command, from `suite/`:

```sh
cargo test --release --lib radon_tomography
```

Initial corrected-instrument controls: **9 passed, 0 failed, 4593 filtered
out**, in 0.02 seconds after compilation. This covers sparse DFT/Parseval,
finite Radon/Fourier slices, 2D planted tone, planted cosine/permutation,
actual-vs-public 36-point sampling, curve/random-null direction recovery,
negation-matched multiset/symmetry, stable child seeds, and direct BSGS/rho
replay at growing smoke orders. Raw log: `control-offset-fix-final.log`,
SHA-256 is reported with the final file hashes.

Earlier failures are retained, not discarded:

- `control-release-initial.log`: 5 passed, 2 failed (Radon modular offset and
  non-bin-aligned cosine). Both defects were corrected before natural spectral
  outcomes; see amendment items 1-8.
- `control-debug-cancelled.log`, `control-release-cancelled.log`, and
  `control-release-null-build-cancelled.log`: builds cancelled before test
  execution because source corrections made them stale.
- The first full panel built and executed but was invalid because synthetic and
  actual indexing differed by `d*v`. It produced no valid conclusion. Raw
  `results-invalid-offset.json` is 93,768 bytes, SHA-256
  `a5feaf705cc57cf94077fe5b198a11ba696775487f42cd053ef3f8d48e51f0aa`;
  `results-invalid-offset.stdout` is 93,769 bytes, SHA-256
  `ac71e1b2434a280825f0b67ec6ab319696993feac745b9692dc558d9c7c70c58`.
  `main-invalid-offset.log` is SHA-256
  `b9d44fd1195f80d1f7f2b796b15837741ec2afb0d5a8a6e412db80e911aa9b6b`.

## Valid panel and replay commands

From `suite/`:

```sh
cargo run --release --bin ca-icx -- radon-tomography \
  --output ../research/radon_tomography_20261223/results.json \
  > ../research/radon_tomography_20261223/results.stdout

./target/release/ca-icx radon-tomography \
  --output ../research/radon_tomography_20261223/replay.json \
  > ../research/radon_tomography_20261223/replay.stdout

cmp ../research/radon_tomography_20261223/results.json \
    ../research/radon_tomography_20261223/replay.json
cmp ../research/radon_tomography_20261223/results.stdout \
    ../research/radon_tomography_20261223/replay.stdout
```

The replay is a full-panel repeated execution, which includes the frozen
`hold12` replay and additionally repeats every other case. The deterministic
JSON contains no timing fields. Both executions exited 0 and both `cmp`
commands succeeded. `[pcc:unverified]`

- `results.json` and `replay.json`: each 93,517 bytes, SHA-256
  `3604e55c57447cc24f9c290124a26a7b76c6cb807cb7df07822a558e6301cad2`.
- `results.stdout` and `replay.stdout`: each 93,518 bytes, SHA-256
  `3ce1b500e539c3768d40d0c5f04caf98322f299087f0f8f643f3dbd464fc56f6`.
- `target/release/ca-icx`: SHA-256
  `c0c4249af1d5791efc89b6092139e3e4cc5aa472e701d9f652c24ef1a9e7fc21`.
- Main panel log: task `bash-0pa6n58z`, release compilation finished in 11m52s;
  the corrected experiment body then exited 0. `[pcc:unverified]`

## Local gates and infrastructure evidence

- `python3 tools/prepush_research_gate.py --base origin/main`: OK, zero claims.
- `python3 tools/check_skills_parity.py`: OK (zero skills on both surfaces).
- `python3 tools/check_lab_parity.py --repo cryptanalysis`: OK (21 files).
- `python3 tools/pcc/pcc.py ledger verify --base origin/main`: 3882 entries,
  chain OK. Sparse checkout initially omitted the keyring/hooks; materializing
  those paths resolved the tooling-only failures without content changes.
- GitHub `lab-parity` jobs for both the protocol and initial implementation
  failed in runner startup with `steps: []` (jobs 158340011938 and 158378696063).
  This is distinct from the passing local parity commands.
- `cargo fmt --check`: fails on pre-existing suite-wide formatting. Raw
  `fmt-check.log` is 444,792 bytes, 9994 lines, SHA-256
  `bb4ad8dc220a5814483c0b9b9d52fc72fd99c7feff1714fa9d608b0079138965`.
  The new module passes direct `rustfmt --edition 2021 --check`.
- Strict `cargo clippy --release --lib --bin ca-icx --test icx -- -D warnings`
  failed with 40 pre-existing library errors; none names the new Radon module.
  The complete 25,174-byte `clippy-strict.log` is retained in Git.
- `python3 tools/benchrec.py gate`: pre-existing failure on
  `benchmarks/records/20261104T0352Z-descent-walks-k0n53.json` (integrity
  exclusion needs an exact measured-record digest and reason). This is a
  counted diagnostic, not a benchmark; the documented `BENCHREC_SKIP` was used
  for pushes with that exact reason.
- S3 checkpoint upload returned HTTP 403. Artifact pushes configured with
  `ARTIFACTS_REMOTE=s3://setec-astronomy-artifacts/store` failed with AWS
  `NoCredentials`. Oversized raw logs/results are therefore gitignored, hashed
  here, and preserved in append-only Git checkpoints under
  `refs/heads/checkpoints/cryptanalysis/research__radon-tomography-20261223`.
  The pre-main corrected checkpoint is
  `snapshots/20261224T202538Z-97d3ccc0eb39/`; the final checkpoint is named
  after the final report commit.
- KB fallback was unavailable (no executable or catalog database), and atlas
  summary/match lacked sibling orchestration files. The primary atlas leads,
  newest log and EXP7 primary result listed in `PROTOCOL.md` were read directly.

## Visual evidence

`pipeline.dot` is the editable graph source; `pipeline.svg` is the editable
vector rendering; `pipeline.png` (62,645 bytes) and `pipeline.pdf` (21,693
bytes) were rendered and visually inspected. PNG SHA-256:
`56c8f36db9dcc37baee4a3dee2d194b0ae76c80a92185f9bf7fec99a8c6d6438`.
Pipeline PDF SHA-256:
`67a9d7cf0bc2c67ca329e9de1394cef626be279bb648b9f4cfc74206972fe962`.
The final report PDF embeds the same pipeline and is checked by rendering its
pages back to images. `REPORT.md` SHA-256:
`ece3eb7d097acc30a067f42f39a6ade1daffb843ead7ef353c1e57a1baabb769`.
`REPORT.pdf` is three readable letter pages and 61,826 bytes, SHA-256
`5fd58b1dee74fe7a1bbbe1fd4219b8f8565a62bbf641f9ddcb2611c29cd0dab4`.

Additional compact evidence hashes:
`control-offset-fix-final.log` =
`90bf9c28dee7c586e15efe1bf3095c75e27828bfc0d0c303ac414ebd6d659860`;
`main-valid.log` =
`5fbbd428054817e8ceb7a52f407ef1cd27c627ac5ca4dc65b83faa0d6c9db070`;
`clippy-strict.log` =
`d4354ed271fe07d785d3f8c8255f1020ddfea032c73e79ed0c0312daa0f94d60`;
`final-checks.log` (release build plus 9/9 tests, followed by the pre-existing
nested rustfmt difference) =
`b7e077ced129383d073e97a46330f9918bff01d84bbba4c707b9c6558c5095db`.
`replay.log` records the successful byte comparisons and executable hash.
