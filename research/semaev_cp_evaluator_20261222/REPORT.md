# Charged Semaev CP/Waring same-target relation evaluator (`SEMAEV-CP-EVALUATOR-20261222`)

## Decision: the corrected r5 accounting preserves the CP kill

The exact fixed-target S5 CP/Waring split is a correct evaluator, but it does not avoid the original enumeration and does not clear the complete-work gate. On all 21 frozen public synthetic cells, direct grid, CP split, Secant keyed join, and expanded F4 returned identical canonical relation-key/signed-witness maps and independent group replay reported no errors. Corrected r5 CP/direct charged-work ratios ranged from 0.995919 to 1.420000, so every cell was above the required `< 0.90` threshold. CP and direct visited identical grid counts on every cell. The resulting decision remains `kill=true`. [pcc:unverified]

The small arithmetic wins on some B=8 cells are contraction-constant changes over the same full grid. They do not establish an algorithmic or general speedup. R1/r2/r3/r4 and their raw outputs are preserved; r5 completes solver-internal key accounting and F4 live-state memory, not a rewrite of earlier evidence. [pcc:unverified]

**Enumeration disclosure:** r3 and r4 F4 each generated all **19,131** direct-grid candidates and formed **zero F4 matrices**. R3 rejected **16,378** candidates against the original equations. Four-arm equality is not evidence of four independent sub-enumeration solvers. CP/direct deliberately share one grid pipeline, F4 exhaustively generated the same `(z,w)` candidates, and Secant is the genuinely different enumerator. [pcc:unverified]

## Frozen protocol, amendments, and custody

- Protocol, predictions, and seeds were committed before outcomes in `4d58ad96f5`; seed manifest SHA-256 is `4f270dc8c2b0b25630930ea6211dceff8d7b1cce9144c0046ed7a0a5c8fa2fa4`.
- A1 bounds each F4 left-pair solve to five seconds. A2 defines original-equation filtering of F4 candidates. A3 completes BTreeMap work and F4 payload accounting, requires all-arm exactness for escalation, and adds the supersingular-order guard. A4 charges every solver-internal `normalise` entry, takes per-cell memory maxima, includes simultaneous construction polynomials, and sums parent+child recursion bases. [ERRATUM-A2-20261223.md](ERRATUM-A2-20261223.md) corrects A2's “27 cells” typo to 21 without rewriting A2.
- The frozen panel has 9 development cells and 12 held-out cells, for 21 total. Development uses F103 curves `(a,b)=(0,5),(-3 mod 103,45),(2,11)` at B=3,5,8. Held-out cells use independent SplitMix64 selections at F101/F107 with B=3,5,8: r1 `(39,53)` and `(106,58)`, r2 `(69,93)` and `(14,2)`. The actual curves are ordinary and unchanged by the new order guard.
- Every arm receives only field/curve coefficients, base abscissae, and target coordinates. No target scalar or generating endomorphism is an arm input. Planted sign material remains in fixture custody.
- `charged_work = field_adds + field_muls + field_inversions + key_inserts + key_lookups + candidate_pair_visits`. It includes cold preprocessing, roots, signs, point lifts, coefficient/monomial/relation maps, per-grid indexing, canonicalization, verification, and F4 candidate generation/filtering. Group operations, square roots, GCDs, F4 calls, sign trials, and verifications are diagnostics whose arithmetic is not double counted.
- **Ratio orientation:** candidate/baseline. CP/direct means CP split charged work divided by direct-grid charged work; CP/Secant and CP/F4 use the analogous baselines. [TABLES.md](TABLES.md) contains all per-cell work, ratios, exactness, and logical-memory values. [pcc:unverified]

## Corrected r5 panel totals

| Panel | Direct grid | CP split | Secant join | Expanded F4 |
|---|---:|---:|---:|---:|
| Development | 1,869,626 | 1,876,411 | 63,429 | 22,030,070 |
| Held-out r1 | 1,279,845 | 1,284,179 | 42,114 | 14,902,942 |
| Held-out r2 | 994,922 | 1,000,230 | 36,798 | 14,646,841 |
| All 21 cells | 4,144,393 | 4,160,820 | 142,341 | 51,579,853 |

The Secant keyed join is much cheaper than either polynomial-grid route on these cells. Expanded F4 is the costliest arm on every cell. These are relation-output diagnostics only, with no linear algebra, DLP recovery, matched Pollard-rho run, general speedup, or sub-rho claim. [pcc:unverified]

## Corrected F4 logical memory

R5 F4 logical memory ranges from **13,200 to 26,552 bytes per cell**. Each cell takes the maximum payload over all left pairs, never the final pair. The inclusive upper bound covers retained expanded S4, expanded-S5 construction coefficients/products, simultaneously live `out` and `scaled` polynomials, each specialized expanded S5 and cloned input, normalized inputs and recursion-path parent+child bases, returned candidates, matrices, membership polynomials, left features, lifts, and final relations. These values are not process RSS and make no allocator claim. Actual RSS remains unmeasured because no properly isolated measurement was run. [pcc:unverified]

## Correctness and controls

- All 21/21 cells have `fast_exact=true`, `all_arm_exact=true`, `f4_complete=true`, and `f4_exact=true`; all four canonical maps agree. Analyzer escalation now requires F4 completeness and exactness as well as direct/CP/Secant exactness. [pcc:unverified]
- Every evaluator-owned BTreeMap insert/probe/index is charged: lift tables, left/right coefficient tables, per-grid lookups, relation keys, Secant buckets, and F4 monomial collection. Every solver-internal `f4_fp::normalise` entry, including recursive specialization, is also charged in `FieldOpCounts.key_inserts` and included in `f4_solver_key_inserts` plus the charged total.
- Positive planted relations and coefficient, witness-ordinate, off-curve-target, and wrong-field mutations are decided. Supersingular order `p+1` is rejected with a dedicated test; every polynomial-zero cell must produce a signed group witness or an explicit error.
- Independent replay uses `ecc::point::Point::add_vartime` rather than the evaluator's point addition, checks all 16 signs per key, and requires the lexicographically minimal witness. This is an independent arithmetic code path, not an external signed review; standing remains `[pcc:unverified]`.
- Nine focused release tests plus two F4-internal regressions pass, including exact `normalise` entry counting, parent+child basis memory, per-cell maximum, construction `out`/`scaled`, charged-total reconciliation, and supersingular rejection. Both examples compile. [pcc:unverified]

## Preserved run history and record dispositions

1. The first combined B=3 development attempt exceeded five minutes and was stopped without a result; A1 added explicit per-left-pair censoring.
2. **R1 — `invalid`:** example compile error E0277 before any cell. Its compiler stderr is `r1-compiler-stderr.log`, archived by SHA-256, with dirty-source checkpoint `snapshots/20261223T013048Z-e46668713c7b/`.
3. **R2 — `measured` diagnostic:** all 21 fast-arm maps match, but F4 is incomplete at 0/21 four-arm exact cells. This is a valid diagnostic, not a complete four-arm comparison. Raw SHA-256: `1656cbb8907339d598d579b742c8672525aa1cb26d5567f7d6c8458247c5be86`.
4. **R3 — `measured`:** 21/21 complete and exact F4 cells and no F4 timeout. Raw SHA-256: `bdfd6114e7c7dc2281c778798f0b38cbb8c107fa5b0b91cfbfb2163a7a6a1190`.
5. **R4 — `measured` corrected accounting:** 21/21 exact four-arm cells, CP/direct ratio 0.995919..1.420000, zero enumeration reduction, and kill. Raw SHA-256: `87aae3f65ad66e8da1fba1932da26398af9d0b0c789e5322e67dda50cb8d4218`.
6. **R5 — `measured` complete F4 accounting:** all solver-internal `normalise` entries included, per-cell memory maximum, simultaneous construction polynomials, and parent+child recursion bases. Raw SHA-256: `16681b98dd096cddf008277a4124936cc4967d5511ed93d3735dac1779f761dd`.

All five records are closed with their required summaries. PDF/SVG attachments are present on measured records. `python3 tools/benchrec.py gate` passes with 177 records and current progress after restoring the full sparse record set and regenerating progress. Raw objects and the study manifest are preserved in merged isogeny-labs/artifacts PR #17 and PR #18; Git checkpoints alone were not used to satisfy benchrec custody.

## Validation commands

```sh
rustfmt --edition 2021 --check \
  suite/src/cryptanalysis/semaev_cp_evaluator.rs \
  suite/src/cryptanalysis/f4_fp.rs \
  suite/examples/semaev_cp_evaluator.rs \
  suite/examples/semaev_cp_evaluator_analysis.rs

cd suite
cargo test --release --lib semaev_cp_evaluator
cargo check --release --example semaev_cp_evaluator \
  --example semaev_cp_evaluator_analysis
CARGO_PROFILE_RELEASE_LTO=false cargo clippy --release \
  --lib --bin ca-icx --test icx -- -D warnings

cd ..
python3 tools/pcc/pcc.py lint-prose \
  research/semaev_cp_evaluator_20261222/REPORT.md \
  research/semaev_cp_evaluator_20261222/TABLES.md \
  docs/session-logs/2026-12-22.md
python3 tools/prepush_research_gate.py --base origin/main
python3 tools/benchrec.py gate
```

The release tests pass 9/9 plus both F4-internal regressions, and both examples compile. Scoped rustfmt and prose lint pass. Strict Clippy fails on 41 pre-existing errors in unrelated files; no `semaev_cp_evaluator` findings remain. The research gate reports `STATUS: OK`. The benchrec gate passes. [pcc:unverified]

The counted runs used `RAYON_NUM_THREADS=1` and supported Git checkpoints. R5's launch checkpoint is `20261223T034958Z-3203bb11be02`. Hardware and execution scope are in [HARDWARE.json](HARDWARE.json). Wall-time and peak-RSS comparisons were not run on this contended, unisolated host; operation counts are primary and no timing tier is claimed.

## Sources checked

- Accepted lead `crypto-autoresearcher:knowledge/leads/ecdlp/ic-engine/LEAD-ICE-semaev-tensor-rank-waring.yaml`.
- Completed tensor work `cryptanalysis:research/prime_field_semaev_cp_tensor_20261221/{PROTOCOL.md,REPORT.md,native/src/}`. The completed rank census was not rerun.
- Exact S5 split and earlier controls `crypto-autoresearcher:research/g33_tranche3_20261122/s5_evaluator_circuit_20261123/native_relation_cpp/{README.md,main.cpp}`, `verify.py`, `decision_gap.md`, and `g33_009_direct_point_join_cost_certificate.md`.
- Prior frozen design `crypto-autoresearcher:research/prime_field_lead_experiments_20261214/protocols/EXP-PFLE-CPRANK.md`.
- Independent review at `agents/main/tasks/agent-yjm66jem/output.log`: CP kill and canonical outputs independently confirmed.
- KB fallback: `scripts/research-kb status` exited 127 because no executable/backend is available. Lead-atlas query failed because the sparse sibling checkout lacks the `orchestration` Python module; the accepted lead and authenticated primary sources were read directly.

## Remaining obligations and limits

- `docs/ACTIVE.md` is reserved by T-948 and was not edited. Its task-line and PR-number annotation remain unresolved.
- The artifacts repository supplies the accepted content-addressed durable route and manifest. The earlier AWS `NoCredentials` route was not used. CI's separate S3 verification may still require owner synchronization or credentials.
- Completed `parity` and `source-receipts` checks failed because Actions budget prevented the jobs from starting, according to their check-run annotations; these are infrastructure blocks, not diagnosed source failures. Other checks remain queued and the cryptanalysis PR stays draft for CI.
- No external signed verifier, wall/RSS run, or performance isolation receipt exists. All results are toy-scale `[pcc:unverified]`, with no general speedup or sub-rho claim.
- The next useful implementation direction is engineering the keyed Secant relation join's arithmetic and memory. Further CP/Waring rank work does not address the observed full-grid obstruction.
