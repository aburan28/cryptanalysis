# Resume: cryptanalysis @ research/prime-lifting-e2e-20261220

## Goal

Build exact end-to-end prime-field lifting and hashed-tensor machinery and evaluate non-generic prime-field
ECDLP algorithms through coordinate-only controls. Tracking draft PR
https://github.com/isogeny-labs/cryptanalysis/pull/3108. ACTIVE.md is deferred to T-764.
Worktree: `/home/adamburan/work/wt-prime-lifting-e2e-20261220`.

## Lead / hypothesis

The active hybrid lead is a Coleman--Lie elliptic-net gauge test. It combines formal Lie-group saturation,
single and iterated Coleman integrals, and the elliptic-net zero-lattice slope. The key identifiability issue
is the free formal lift discrepancy: for every candidate scalar e, a correction T_e may satisfy
`log([N]Q~)=e log([N]G~)+N log(T_e)`. A sub-rho algorithm requires an explicit gauge-breaking global or
torsion relation with charged construction cost. Local iterated functionals alone are functions of the same
one-dimensional coordinate and do not remove this freedom.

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
- Lie/Coleman hybrid: `LIE-COLEMAN-PROTOCOL.md` and `lie_coleman_p67.json`, frozen before outcomes. All52
  coordinate targets on E/F67 order53, precision6 and8 series terms, formal d=5 positive controls, independent
  linear/quadratic replay and exhaustive wrong-candidate gauge checks. Two byte-identical reports required.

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
- Frozen F67 tensor control completed52/52 with zero solver/replay errors, byte-identical reports and
  separate replay of both. Raw SHA-256 `276f6ceaddc4158b87674e3bc1bc1f55dfbcb7f542e212f74ee9e3bc4713f634`.
  Aggregate solver/replay work212169737/184214;2136 relations; all52 rows used Functional backend with zero
  recursive calls. `[pcc:unverified]`
- F67 protocol/input/instrument are complete and raw files are NAS-backed. Both tensor panels are finite
  correctness controls; neither exercises the Recursive backend or validates a speedup.
- Static two-chord native replay is implemented and qualified:14 Rust crate tests and4 existing Python
  emitter tests pass; full planted circuit witness replay passes and a corrupted auxiliary assignment is
  rejected. Rust1.78 all-target check passes. Strict Clippy retains five pre-existing library findings and
  none in the new replay binary. Qualification preceded any SAT solver run. `[pcc:unverified]`
- First static invocation baseline planted returned SAT with selector0x2eddf, native4101-clause/group replay
  passed, and the blocked-selector continuation was UNSAT with independent DRAT verification. Baseline
  counters decisions403, conflicts1070, propagations781. Compact planted hit the300-second limit with
  decisions8215419, conflicts2526635 and propagations1254444688, returning UNKNOWN; invocation1 is unresolved.
  `[pcc:unverified]`
- Run2 also returned UNKNOWN with8160310 decisions,2474377 conflicts and1227726963 propagations. Independent
  Kissat4.0.3-2 returned UNKNOWN at300 seconds with5475994 decisions,1762310 conflicts and622144702
  propagations. All37 solver-run evidence objects are NAS-verified, including compressed incomplete DRAT
  artifacts. The compact solver-admission lead is unresolved; no null cases were reached. `[pcc:unverified]`
- Baseline binary SHA-256 `fc852a5e663e2aa897bd961d74b9c4e7f86cb9ddc10d8555570eb1cf8cdd5f08`;
  replay binary `a80878067c8416fb8613195a1fbb339c6ac479562a6d5ea65644b25c1d773eeb`; CaDiCaL2.1.3
  binary `4acf586001aa286dff6e1a390a273023c3160f0175aba2693e3e6a0065089e70`; drat-trim binary
  `e0be57a73addb80cd2e9321c7c42c17e2d52065fad7ca4c0799e63584101a1a6`.
- Functional modular-reduction emitter is implemented and qualified. All17 native crate tests and4 existing
  emitter tests pass, including all25 F5 pairs per operation, production auxiliary definedness and complete
  planted clause replay. Final CNF has101381 variables,358310 clauses and SHA-256
  `20ba269b5dd0febc8a80ff00b00b61f2a3ce437867cebfb0eabaa22d85aafcf1`; full native group replay passes and
  corrupted auxiliary input is rejected. `[pcc:unverified]`
- Functional emitter binary SHA-256 `fc92d0d99a57f1d26567969e30db2066979b14a4e575d81f2fc6a4f681ce210a`;
  replay binary `ab0a1754d97b300c53d3cd6aee34c4060fe661ad76566e409cdf2dbf9e5de10e`. Rust1.78 all-target
  check passes; strict Clippy retains five pre-existing library findings and none in the new emitter. No
  functional solver run has occurred. `[pcc:unverified]`
- `tools/benchrec.py gate` is blocked by the pre-existing integrity exclusion on
  `benchmarks/records/20261104T0352Z-descent-walks-k0n53.json`; HEAD and origin/main have the same blob
  and this branch changes no benchmark files. Do not repair that unrelated record in this branch.
- Use `CHECKPOINT_TRANSPORT=git` and `ARTIFACTS_REMOTE=file:///mnt/nas-data/artifacts/store`. Cargo
  targets stay local; obsolete prime-field Cargo caches were removed to recover root disk space.

## Next steps

1. Commit/push the qualified Lie/Coleman evaluator, CLI fixture and four NAS qualification logs. Create
   `LIE-COLEMAN-INSTRUMENT.json/.sha256` binding source, binary
   `dab8b967af53b7dccf3ba47461a895dd03b492786e4d950b003363a0ca991c0a`, protocol and input.
2. Run Git checkpoint push/gate, then two frozen F67 reports into `raw/lie-coleman-p67/run1.json` and
   `run2.json`; require byte-identical bytes.
3. Inspect formal d=5 controls, all52 target rows/errors, linear/quadratic independent replay and every wrong
   scalar's gauge fit. Archive raw reports on NAS and update the combined report and PR#3108. Any sub-rho
   continuation needs an explicit gauge-breaking construction and full-cost derivation.

Completed F67 replay commands:

```sh
bindings/rust/target/release/hashed-ecdl coordinate-control \
  research/prime_lifting_e2e_20261220/tensor_e2e_p67.json RAW_PATH
bindings/rust/target/release/hashed-ecdl verify-coordinate RAW_PATH
```

Require52 distinct targets,52/52 verified recoveries, zero errors and byte-identical F67 reports. Store raw
outputs on NAS, update the combined visual report and PR#3108. The F5 panel is complete6/6; both tensor
panels remain finite machinery controls, not evidence for the paper's asymptotic runtime.

## Runs in flight

Lie/Coleman final build and focused library/CLI controls pass; Clippy retains41 unrelated findings and none
in the new module. Development F7 controls exercise12 targets, formal ratios and132 wrong-candidate gauge
fits. Frozen F67 has not run. Binary SHA-256
`dab8b967af53b7dccf3ba47461a895dd03b492786e4d950b003363a0ca991c0a`. `[pcc:unverified]`
No paid job or external pod is active.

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

Does removing free quotient/remainder/carry witnesses make the two-chord circuit practically solvable while
preserving exact signed model semantics? The current existential encoding timed out under CaDiCaL and Kissat.
The functional-reduction ablation is the next test; no asymptotic-only substitute is admitted.
