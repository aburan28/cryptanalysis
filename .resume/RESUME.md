# Resume: cryptanalysis @ research/prime-lifting-e2e-20261220

## Goal

Build exact end-to-end prime-field lifting machinery and search for a non-generic prime-field ECDLP
algorithm using coordinate-level structure. Tracking draft PR
https://github.com/isogeny-labs/cryptanalysis/pull/3108. ACTIVE.md is deferred to T-764.
Worktree: `/home/adamburan/work/wt-prime-lifting-e2e-20261220`.

## Lead / hypothesis

The lifting E2E baseline is complete at its finite control. The tested non-generic hypothesis was that a
constructed factor base might induce unexpected polynomial dependencies in its signed relation set.
Both N=8 and held-out N=12 screens are null within scope. A future candidate needs independent global
relations or a usable global lift with a derived cost advantage, not another finite-field point-addition
reformulation. The broader non-generic algorithm objective remains open.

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
- Both screens use source `75447c288cbe343c1fee14b1242b0d1edd0f9240` and ca-icx SHA-256
  `958012a6c85bf9ce752cfe7e2167097d380e56454a6019e00b289670056e59e6`.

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
- `tools/benchrec.py gate` is blocked by the pre-existing integrity exclusion on
  `benchmarks/records/20261104T0352Z-descent-walks-k0n53.json`; HEAD and origin/main have the same blob
  and this branch changes no benchmark files. Do not repair that unrelated record in this branch.
- Use `CHECKPOINT_TRANSPORT=git` and `ARTIFACTS_REMOTE=file:///mnt/nas-data/artifacts/store`. Cargo
  targets stay local; obsolete prime-field Cargo caches were removed to recover root disk space.

## Next steps

1. Commit/push the restored session log, final report/renderer, NAS manifests, source cleanup and updated
   obstruction record. Run `python3 tools/benchrec.py gate`, prose/artifact checks and Git checkpoint.
2. Update draft PR #3108 with the52/52 finite E2E control, N=8/N=12 bounded nulls,25 passing focused
   tests,41 unrelated Clippy findings and the unresolved algorithm objective.
3. Future work: derive an independent, non-tautological target-bearing relation with amortized per-query
   cost o(B) or cold target cost o(sqrt(r)), including setup, then freeze a coordinate-only full-cost
   experiment. For prescribed-fibre function-field lifts, derive exponent alpha<1/2 before running the
   registered screen.

## Runs in flight

None. Both frozen N=12 runs and the disk-maintenance task completed. No paid job or external pod is active.

## Stop and success conditions

The E2E52/52 result stays at machinery scope. Both Hilbert nulls close only their frozen curve, size and
construction scopes. A mechanism signal needs an explicit control-separating polynomial or independent
global relation, followed by a coordinate-only target experiment with all costs and matched rho. Rank
alone never establishes an algorithm or speedup. Do not claim the requested novel algorithm from these
controls. If stopping, leave the draft PR and explicit mathematical obstruction; the algorithm goal is open.

## Open questions

Find a non-tautological source relation or global section family with independently selected target
information, small enough construction cost, and a falsifiable sub-rho growth law. No candidate reviewed
in this session currently satisfies that acceptance criterion.
