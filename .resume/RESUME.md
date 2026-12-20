# Resume: cryptanalysis @ research/prime-lifting-e2e-20261220

## Goal

Build exact end-to-end prime-field lifting machinery and search for a non-generic prime-field ECDLP
algorithm using coordinate-level structure. Tracking draft PR
https://github.com/isogeny-labs/cryptanalysis/pull/3108. ACTIVE.md is deferred to T-764.
Worktree: `/home/adamburan/work/wt-prime-lifting-e2e-20261220`.

## Lead / hypothesis

The lifting E2E baseline is complete at its finite control. The active non-generic hypothesis is that a
constructed factor base might induce unexpected polynomial dependencies in its signed relation set,
which could support a cheaper algebraic decomposition oracle. Rank signals require an explicit
control-separating polynomial and a separate full-cost target experiment before any algorithm claim.

## Spec

- E2E: `E2E-PROTOCOL.md`, `e2e_p67.json`, `SEEDS.json`, `INSTRUMENT.json`; source
  `ecf2228b0ecc96b0f669e31c88638fb9f4642c07`; ca-icx
  `98fe75c9de2dd1013a7e9f6d5754134b876f30b7f784257fa5de61c39f985702`.
- Non-generic screen: `NON-GENERIC-PROTOCOL.md`, SHA-256
  `d871f419f9bb8359bf4134b9c4a6b0de9eb3302c31105c83ff3ee1b26563d12a`; `hilbert.json`, SHA-256
  `e85b4c90c27f06c62f1941102469eaf4f68242ce578f5d2df0b64af7592b6b3e`.
- Hilbert instrument: `HILBERT-INSTRUMENT.json`; source
  `75447c288cbe343c1fee14b1242b0d1edd0f9240`; ca-icx
  `958012a6c85bf9ce752cfe7e2167097d380e56454a6019e00b289670056e59e6`.

Hilbert inputs: public curves (67,3,5),(127,3,2),(251,3,12), N=8, interval/quadratic/random bases,
four signs per ordered pair, matched random curve controls, exact ranks for degrees1..8, two repeats.

## State

- E2E evaluator recovered and replayed 52/52 coordinate-only targets with zero errors, complete work and
  byte-identical repeats. Aggregate 94 lifts, 55 certified relations, 52 non-collinear; work/rho
  795.4537786774625. This is machinery validation only. `[pcc:unverified]`
- E2E raw JSON objects are NAS-backed with committed manifests. Library Xedni tests13/13 and CLI tests
  9/9 pass. `[pcc:unverified]`
- Hilbert evaluator has two passing library tests and a passing CLI membership-positive-control test;
  small N=4 output repeats byte-identically. No frozen N=8 report has run. `[pcc:unverified]`
- Existing CM/Heegner/Hecke and elliptic-unit tracks retain their published square-root/setup/descent
  barriers. The current screen seeks a different coordinate-level signal and makes no novelty claim yet.
- Use `CHECKPOINT_TRANSPORT=git` and `ARTIFACTS_REMOTE=file:///mnt/nas-data/artifacts/store`. Cargo
  targets stay local; sparse checkout retains native build inputs and compile-time fixtures.

## Next steps

1. Commit/push `HILBERT-INSTRUMENT*` and this resume; run Git checkpoint push/gate.
2. From repository root execute:

```sh
mkdir -p research/prime_lifting_e2e_20261220/raw/hilbert
suite/target/release/ca-icx prime-relation-hilbert \
  --input research/prime_lifting_e2e_20261220/hilbert.json --json \
  > research/prime_lifting_e2e_20261220/raw/hilbert/run1.json
suite/target/release/ca-icx prime-relation-hilbert \
  --input research/prime_lifting_e2e_20261220/hilbert.json --json \
  > research/prime_lifting_e2e_20261220/raw/hilbert/run2.json
cmp research/prime_lifting_e2e_20261220/raw/hilbert/run1.json \
    research/prime_lifting_e2e_20261220/raw/hilbert/run2.json
```

3. Require all nine degree-N positive controls. Inspect every below-N signal. If positive, add native
   left-nullspace extraction, certify nonvanishing on a control row and freeze a coordinate-only
   decomposition-cost test. If null, retain the bounded null and select the next non-generic candidate.
4. Produce the combined visual report, NAS manifests, tests and PR update. Preserve the user's broader
   algorithm objective even if this screen is negative.

## Runs in flight

None. All tests/builds are complete. No frozen Hilbert run, paid job or external pod is active.

## Stop and success conditions

The Hilbert cell is valid only with its membership positive control and repeatability. A mechanism
signal needs below-N rank differences in both comparisons plus an explicit polynomial that separates a
control row. Rank alone never establishes an algorithm or speedup. A bounded null closes only these
curves/N/constructions and requires an informed successor. The E2E52/52 result stays at machinery scope.
