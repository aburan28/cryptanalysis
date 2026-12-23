# Charged Semaev CP/Waring same-target relation evaluator (`SEMAEV-CP-EVALUATOR-20261222`)

## Decision: kill the CP relation-engine route under the frozen gates

The exact fixed-target S5 CP/Waring split is a correct evaluator, but it does not avoid the original enumeration and does not clear the complete-work gate. On all 21 frozen public synthetic cells, direct grid, CP split, Secant keyed join, and expanded F4 returned identical canonical relation-key/signed-witness maps and independent group replay reported no errors. CP/direct charged-work ratios ranged from 0.995887 to 1.433252, so every cell was above the required `< 0.90` threshold. CP and direct visited identical grid counts on every cell. The resulting decision is `kill=true`. [pcc:unverified]

The small arithmetic wins on some B=8 cells are only contraction-constant changes over the same full grid. They do not establish an algorithmic or general speedup. [pcc:unverified]

## Frozen protocol and custody

- Protocol, predictions, and seeds were committed before outcomes in `4d58ad96f5`; amendment A1 bounds each F4 left-pair solve to five seconds, and amendment A2 defines original-equation filtering of F4 candidates. Seed manifest SHA-256 is `4f270dc8c2b0b25630930ea6211dceff8d7b1cce9144c0046ed7a0a5c8fa2fa4`.
- The frozen panel has 9 development cells and 12 held-out cells, for 21 total. Development uses F103 curves `(a,b)=(0,5),(-3 mod 103,45),(2,11)` at B=3,5,8. Held-out cells use independent SplitMix64 selections at F101/F107 with B=3,5,8: r1 `(39,53)` and `(106,58)`, r2 `(69,93)` and `(14,2)`. All are public synthetic toy curves.
- Every arm receives only field/curve coefficients, base abscissae, and target coordinates. No target scalar or generating endomorphism is an arm input. Planted sign material remains in fixture custody.
- `charged_work = field_adds + field_muls + field_inversions + key_inserts + key_lookups + candidate_pair_visits`, with cold preprocessing, roots, signs, point lifts, canonicalization, and verification included. F4 candidate generation and original-equation filtering are charged. Group operations, square roots, GCDs, F4 calls, sign trials, and verifications remain separate diagnostics whose arithmetic is not double counted.
- Logical retained bytes use the frozen payload model and are not RSS. The full per-cell work, ratio, exactness, and logical-memory tables are in [TABLES.md](TABLES.md). [pcc:unverified]

## Exact panel totals

| Panel | Direct grid | CP split | Secant join | Expanded F4 |
|---|---:|---:|---:|---:|
| Development | 1,855,631 | 1,862,416 | 63,381 | 19,242,097 |
| Held-out r1 | 1,270,579 | 1,274,913 | 42,082 | 13,033,112 |
| Held-out r2 | 986,444 | 991,752 | 36,766 | 12,809,907 |
| All 21 cells | 4,112,654 | 4,129,081 | 142,229 | 45,085,116 |

The Secant keyed join is much cheaper than either polynomial-grid route on these cells. Expanded F4 is the costliest arm on every cell. These are relation-output diagnostics only, with no linear algebra, DLP recovery, matched Pollard-rho run, general speedup, or sub-rho claim. [pcc:unverified]

## Correctness and controls

- All 21/21 cells have `fast_exact=true`, `f4_complete=true`, and `f4_exact=true`; all four canonical maps agree. Raw `exact_outputs_and_replay=true`. [pcc:unverified]
- Positive planted relations and coefficient, witness-ordinate, off-curve-target, and wrong-field mutations are decided. Every polynomial-zero cell must produce a signed group witness or an explicit error.
- Independent replay uses the existing `ecc::point::Point::add_vartime` implementation rather than the evaluator's point addition, checks all 16 signs per key, and requires the lexicographically minimal witness. This is an independent arithmetic code path, not an external signed review; standing remains `[pcc:unverified]`.
- Six focused release tests pass, including published resultant vectors, direct/CP/Secant key-witness parity, expanded-polynomial parity, F4 parity, and planted/mutated controls. Both examples compile. [pcc:unverified]

## Expanded-F4 history and retained outcomes

1. The first combined B=3 development attempt exceeded five minutes and was stopped without a result. Amendment A1 added explicit five-second per-left-pair censoring.
2. Frozen r1 failed before any cell with example compile error E0277. It remains open because closing is blocked by the sparse historical benchrec issue below.
3. Frozen r2 completed all 21 cells. Its F4 candidates were treated as errors, leaving all F4 cells incomplete while direct/CP/Secant results were preserved. Raw SHA-256: `1656cbb8907339d598d579b742c8672525aa1cb26d5567f7d6c8458247c5be86`.
4. Amendment A2 clarified that `f4_fp::solve` may return a superset from its truncated basis. R3 filters every candidate against the original expanded S5 and both original membership polynomials, counts candidates/rejections, and independently checks direct values. R3 has 21/21 complete and exact F4 cells and no F4 timeout. Raw SHA-256: `bdfd6114e7c7dc2281c778798f0b38cbb8c107fa5b0b91cfbfb2163a7a6a1190`.

R2 and r3 are distinct records; no earlier output or failure was rewritten. [pcc:unverified]

## Validation commands

```sh
rustfmt --edition 2021 --check \
  suite/src/cryptanalysis/semaev_cp_evaluator.rs \
  suite/examples/semaev_cp_evaluator.rs \
  suite/examples/semaev_cp_evaluator_analysis.rs

cd suite
cargo test --release --lib semaev_cp_evaluator
cargo check --release --example semaev_cp_evaluator \
  --example semaev_cp_evaluator_analysis
CARGO_PROFILE_RELEASE_LTO=false cargo clippy --release \
  --lib --bin ca-icx --test icx -- -D warnings
```

The release tests pass 6/6 and both examples compile. Scoped rustfmt passes. Strict Clippy fails on 41 pre-existing errors in unrelated files; no `semaev_cp_evaluator` findings remain. [pcc:unverified]

The counted run used `RAYON_NUM_THREADS=1` and Git checkpoint `refs/heads/checkpoints/cryptanalysis/research__semaev-cp-evaluator-20261222`, r3 snapshot `20261223T014832Z-b441a5590ce5`. Hardware and execution scope are in [HARDWARE.json](HARDWARE.json). Wall-time and peak-RSS comparisons were not run on this contended, unisolated host; operation counts are primary and no timing tier is claimed.

## Sources checked

- Accepted lead `crypto-autoresearcher:knowledge/leads/ecdlp/ic-engine/LEAD-ICE-semaev-tensor-rank-waring.yaml`.
- Completed tensor work `cryptanalysis:research/prime_field_semaev_cp_tensor_20261221/{PROTOCOL.md,REPORT.md,native/src/}`. The completed rank census was not rerun.
- Exact S5 split and earlier controls `crypto-autoresearcher:research/g33_tranche3_20261122/s5_evaluator_circuit_20261123/native_relation_cpp/{README.md,main.cpp}`, `verify.py`, `decision_gap.md`, and `g33_009_direct_point_join_cost_certificate.md`.
- Prior frozen design `crypto-autoresearcher:research/prime_field_lead_experiments_20261214/protocols/EXP-PFLE-CPRANK.md`.
- KB fallback: `scripts/research-kb status` exited 127 because no executable/backend is available. Lead-atlas query failed because the sparse sibling checkout lacks the `orchestration` Python module; the accepted lead and authenticated primary sources were read directly.

## Remaining obligations and limits

- `docs/ACTIVE.md` is reserved by T-948 and was not edited. Its task-line and PR-number annotation remain unresolved, as directed by the resumed-lane instruction.
- R1/r2/r3 records cannot currently be closed: the sparse checkout omits the historical `20261104T0352Z-descent-walks-k0n53.json` record and other benchmark artifacts. The benchrec gate and PR therefore remain explicitly blocked/draft until storage and record gates can run.
- Raw result JSON is retained locally and in Git checkpoints. `ARTIFACTS_REMOTE=s3://setec-astronomy-artifacts ... artifacts.py push results-all-r3.json` failed with `NoCredentials`, so no raw file is marked uploaded. R3 closure with report PDF/SVG failed on the sparse historical record above; r1/r2/r3 remain open, and ready-for-review remains blocked.
- No external signed verifier, wall/RSS run, or performance isolation receipt exists. All results are toy-scale `[pcc:unverified]`, with no general speedup or sub-rho claim.
- The next useful implementation direction is engineering the keyed Secant relation join's arithmetic and memory. Further CP/Waring rank work does not address the observed full-grid obstruction.
