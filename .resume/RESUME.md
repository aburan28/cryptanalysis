# Resume: cryptanalysis @ research/prime-lifting-e2e-20261220

## Goal

Build exact end-to-end prime-field lifting and hashed-tensor machinery and evaluate non-generic prime-field
ECDLP algorithms through coordinate-only controls. Tracking draft PR
https://github.com/isogeny-labs/cryptanalysis/pull/3108. ACTIVE.md is deferred to T-764.
Worktree: `/home/adamburan/work/wt-prime-lifting-e2e-20261220`.

## Lead / hypothesis

The active non-generic lead is the hashed-factor-base Boolean tensor network algorithm in ePrint
2026/3187, *A Subexponential Time Algorithm for Elliptic Curve Discrete Logarithm*. Its native implementation
already exists under `bindings/rust/hashed-ecdl-tensor`, including compact encodings, original tensor
relation search, algebraic certificates and replay. The current task adds exhaustive coordinate-only target
custody and separate report replay. The source's subexponential bound and practical performance remain
separate obligations; the finite control tests correctness only.

## Spec

- E2E: `E2E-PROTOCOL.md`, `e2e_p67.json`, `SEEDS.json`, `INSTRUMENT.json`; source
  `ecf2228b0ecc96b0f669e31c88638fb9f4642c07`; ca-icx
  `98fe75c9de2dd1013a7e9f6d5754134b876f30b7f784257fa5de61c39f985702`.
- N=8 screen: `NON-GENERIC-PROTOCOL.md`, SHA-256
  `d871f419f9bb8359bf4134b9c4a6b0de9eb3302c31105c83ff3ee1b26563d12a`; `hilbert.json`, SHA-256
  `e85b4c90c27f06c62f1941102469eaf4f68242ce578f5d2df0b64af7592b6b3e`; `HILBERT-INSTRUMENT.json`.
- N=12 scaling: `SCALING-PROTOCOL.md`, SHA-256
  `96bd6a961db57dc686482c44b62f5987aba8ff790b4828b7bff38460160e2269`; `hilbert-n12.json`, SHA-256
  `71bcd4cbffc8d98b14a2332cd62027c14c42ea23f3cf38849a64eac307512d02`; `SCALING-INSTRUMENT.json`.
- Tensor E2E: `TENSOR-E2E-PROTOCOL.md` and `tensor_e2e_p5.json`, frozen before outcomes. Public curve
  (p,a,b)=(5,2,1), order7, cofactor1, generator(0,1), all six nonzero scalars, original tensor solver,
  two slots,16 trials, seed1 and target limit6. Two byte-identical reports and separate verify-coordinate
  replay are required. Primary source ePrint2026/3187; no performance claim at this finite size.

N=8 uses public curves (67,3,5),(127,3,2),(251,3,12), seed20261220, nine cells, 240 rows per cell.
N=12 uses fresh public curves (509,3,2),(1021,3,64),(4093,3,2), seed20261221, nine cells, 552 rows
per cell. Both use interval/quadratic/random bases, four signs per ordered pair, matched random curve
controls, exact ranks and two byte-identical reports.

## State

- E2E evaluator recovered and replayed 52/52 coordinate-only targets with zero errors, complete work and
  byte-identical repeats. Aggregate 94 lifts, 55 certified relations, 52 non-collinear; work/rho
  795.4537786774625. This is machinery validation only. `[pcc:unverified]`
- Both N=8 and N=12 reports passed all nine degree-N membership positive controls and had
  signal_count=0. N=8 raw SHA-256 `c6694c40e6fa4c690e3cbaa73540cb18d2862f97172c876bbb0ccfdc8eaf9cfe`;
  N=12 raw SHA-256 `2b92124eac00d4e9c7f3d71ae9c2b7c3929c4912febff2843aed74dad5768d1f`.
  Raw objects are verified in `/mnt/nas-data/artifacts/store` with committed/staged manifests.
  `[pcc:unverified]`
- Cayley--Bacharach is a previously explored route (merged cryptanalysis#1846), with 960/960 forced
  hyperplane relations and no scaling benefit; do not repeat it. `[pcc:unverified]`
- The registered XEDNI-FF-DEG2 proposal was not run: its admission rule asks for a derived exponent
  below1/2 before measurement, while its registered prediction is at least1. No such derivation is
  available. This is an unmet premise, not an empirical null.
- Final source cleanup rebuilt ca-icx as
  `34dfbf021d49655414b82ae1063eed59f07e07923065a0646179f080c64eb680`; focused tests pass13/13 Xedni
  library,2/2 rank library,9/9 Xedni CLI and1/1 rank CLI. Full Clippy retains41 unrelated pre-existing
  diagnostics, with none in the new rank module. Build/test and Clippy logs are NAS-backed under
  `raw/qualification/`. `[pcc:unverified]`
- Combined `REPORT.md`, inspected SVG/PDF/PNG and `render_report.py` are complete. Prose lint has0
  findings; all8 raw report/log objects and the rendered PDF/PNG verify on NAS. `[pcc:unverified]`
- Hashed-tensor coordinate machinery is implemented in `coordinate.rs` with `coordinate-control` and
  `verify-coordinate`. Complete tensor package tests pass194/194, strict Clippy and format pass, and the
  declared Rust1.85 all-target build passes. Strict Rustdoc retains four pre-existing broken links in
  binary.rs/reduction.rs/structured.rs. Qualification logs are NAS-backed. `[pcc:unverified]`
- Tensor release binary SHA-256 `cfab2b173a2f338ce3cdae26f70ea6b1012b4e2db78c38959c2369e62c985de2`.
  Frozen protocol SHA-256 `5501bb5138a4cfc04b2bdd94b0f34e692c5ff246bb651426640ec1f100e613ed`;
  input SHA-256 `0ed4d83a4d8c4e9ea5cae4f42311d7d67c8e88af14f7f06e8a8256a490317f57`.
- Frozen F5 tensor control completed6/6 with zero solver/replay errors, byte-identical reports and separate
  replay of both. Raw SHA-256 `fcae09192ddccdb71851f1d109ebd72532c6d2384ff044f110eeae1fa5f14270`.
  Aggregate solver/replay work872816/6437;78 relations; all rows used Functional backend with zero public
  contractions and zero recursive calls. This is finite machinery evidence only. `[pcc:unverified]`
- F67 scaling protocol/input are frozen for52 targets, seed20261222 and the unchanged binary. No F67 report
  has run. `TENSOR-SCALING-INSTRUMENT.json` binds protocol SHA-256
  `6bdfeecc83dd5cbb712f6ed5b6fcc11560b236de5ba5349360adfb73087d1f00` and input SHA-256
  `ded7cf1fff8dfa9dc65085f0507ebe1c5ca125c245f1b05d597669d05611a438`.
- `tools/benchrec.py gate` is blocked by the pre-existing integrity exclusion on
  `benchmarks/records/20261104T0352Z-descent-walks-k0n53.json`; HEAD and origin/main have the same blob
  and this branch changes no benchmark files. Do not repair that unrelated record in this branch.
- Use `CHECKPOINT_TRANSPORT=git` and `ARTIFACTS_REMOTE=file:///mnt/nas-data/artifacts/store`. Cargo
  targets stay local; obsolete prime-field Cargo caches were removed to recover root disk space.

## Next steps

1. Commit/push the F5 raw manifests, F67 frozen protocol/input/instrument and session log; run Git
   checkpoint push/gate before F67 outcomes.
2. Run two F67 reports into `raw/tensor-e2e-p67/run1.json` and `run2.json` and replay both:

```sh
bindings/rust/target/release/hashed-ecdl coordinate-control \
  research/prime_lifting_e2e_20261220/tensor_e2e_p67.json RAW_PATH
bindings/rust/target/release/hashed-ecdl verify-coordinate RAW_PATH
```

Require52 distinct targets,52/52 verified recoveries, zero errors and byte-identical F67 reports. Store raw
outputs on NAS, update the combined visual report and PR#3108. The F5 panel is complete6/6; both tensor
panels remain finite machinery controls, not evidence for the paper's asymptotic runtime.

## Runs in flight

None. Both frozen N=12 runs and the disk-maintenance task completed. No paid job or external pod is active.

## Stop and success conditions

The E2E52/52 result stays at machinery scope. Both Hilbert nulls close only their frozen curve, size and
construction scopes. A mechanism signal needs an explicit control-separating polynomial or independent
global relation, followed by a coordinate-only target experiment with all costs and matched rho. Rank
alone never establishes an algorithm or speedup. Do not claim the requested novel algorithm from these
controls. If stopping, leave the draft PR and explicit mathematical obstruction; the algorithm goal is open.

The tensor control is complete only with6/6 independently replayed recoveries, zero solver/replay errors,
all six coordinate targets retained and byte-identical reports. Partial output stays partial. Actual backend
and recursive-call counts must be reported; finite functional fallback is not evidence for the source's
recursive asymptotic bound. Performance requires fresh growing inputs, charged setup/query intervals and
matched same-target rho under a separate protocol.

## Open questions

Does the exhaustive tensor evaluator expose any missing certificate/replay link? Can a larger admitted
control exercise the actual Recursive backend within honest resource bounds? Independent general correctness
and complexity validation of ePrint2026/3187 remain open even if the tiny E2E panel passes.
