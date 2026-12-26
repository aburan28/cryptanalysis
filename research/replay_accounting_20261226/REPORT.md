# Exact independent-replay accounting for primed multi-base walks

Status: corrected analysis, independent full-panel audit, and remote readback complete. All
empirical results are `[pcc:unverified]`. Public synthetic prime-field curves only.
Run source: `6bbec077d9`; analysis: `ae27f530a5`. Draft PR #3590, stacked on #3580.

## Defect and correction

The previous build replayed documents through a separate `residual_walk::Curve` and recorded its
group-operation count only diagnostically. `complete_work` instead contained the producer's counted
curve work. Producer-side partial and closed-relation checks were charged, but the separate
independent replay was omitted from the reported total.

The correction uses a fresh `PublicInstance` counted curve for every replay, including factor-base
and pool reconstruction, every relation, every partial and extra coefficient, and target recovery.
It records `producer_work` and `independent_replay_work` separately and combines them with
componentwise checked addition. `Report.complete` and analysis both require total work <=100,000,000.
An overflow regression and nonzero replay-work controls pass.

## Panel integrity

All **72 cells and 144 invocations** are present. All producer counters reproduce the previous
primed panel exactly: old `work` equals new `producer_work` on every cell, and the original 12 pinned
D0 cells also match. No producer mismatch occurred. Mathematical stdout and replay documents are
byte-identical across repeats.

Admission accepts **67 cells**: D0 **24**, P4 **22**, P8 **21**. Five 26-bit cells exceed the total
cap and remain in the data with zero statistical credit:

| Bits | Seed | Arm | Total work |
|---:|---:|---|---:|
| 26 | 11 | P4 | 122,105,375 |
| 26 | 11 | P8 | 109,391,713 |
| 26 | 23 | P4 | 105,282,738 |
| 26 | 23 | P8 | 139,803,414 |
| 26 | 37 | P8 | 114,491,940 |

The first ladder task preserved 69 cells/138 invocations before the harness's five-minute timeout;
its unfinished manifest is retained. A fresh extension supplied the remaining three cells/six
invocations. The analysis union contains exactly 72 unique cells. No row was overwritten.

## Corrected accounting by arm

Historical and producer totals below are identical by construction. Corrected-to-historical changes
are accounting corrections, not algorithmic changes. Each arm's accounting totals use its admitted
cells, so direct P4/P8 comparisons use the separately matched subsets below.

| Arm | Admitted | Producer work | Independent replay work | Corrected total | Corrected / historical | Replay share |
|---|---:|---:|---:|---:|---:|---:|
| D0 | 24 | 298,853,522 | 181,656,666 | 480,510,188 | 1.607845157 | 0.378049562 |
| P4 | 22 | 219,899,305 | 150,818,231 | 370,717,536 | 1.685851331 | 0.406827885 |
| P8 | 21 | 139,046,278 | 93,197,620 | 232,243,898 | 1.670263321 | 0.401292007 |

## Corrected comparisons

| Comparison | Pairs | Lower / higher / ties | Median ratio | Matched aggregate ratio | Exact sign-test p |
|---|---:|---:|---:|---:|---:|
| P4 / D0 | 22 | 7 / 15 / 0 | 1.199862286 | 1.226452497 | 0.133800507 |
| P8 / D0 | 21 | 7 / 14 / 0 | 1.192638629 | 1.041404796 | 0.189247131 |

Matched aggregate inputs are P4 370,717,536 versus D0 302,268,157 and P8 232,243,898 versus D0
223,010,206. Both primed arms still regress by paired median and matched aggregate complete work.
Neither is promoted over D0.

Finite, cap-censored OLS exponents are D0 **1.915767266** (24 samples), P4 **1.877653345** (22),
and P8 **1.791117472** (21). These toy fits do not establish asymptotic scaling or a sub-rho result.
Independent replay represents 37.8–40.7% of corrected work by arm, so the next engineering question
is whether redundant replay can be removed while every rank-admitted relation and the target still
receives independent verification.

## Controls and review

Focused release controls pass **10/10 library tests**, **7/7 example tests**, and **3/3 analysis
tests**. Independent pre-ladder review initially rejected saturating addition and the missing total
cap, then cleared the checked-addition/cap fixes and smoke evidence with no remaining blocker.
Full-panel independent audit confirmed the five cap-censored cells and found no other discrepancies.
It checked all 144 invocations, all 72 fresh primary CLI replays (36,192 relations, 50,931 partials,
196,106 extra terms, and 72 targets), all 360 work/null/sensitivity/component checks, producer parity,
and every reported statistic. All outcomes retain `[pcc:unverified]` standing.

The focused Clippy invocation stops on 42 pre-existing library warnings; its log names no changed
file. This does not replace the passing focused release controls.

## Evidence

Protocol SHA-256: `9352a0d99e87310380c0a6f0e9f0c6db8e1f38479aa8138c58c88e34ab5272f7`.
Seeds SHA-256: `09f009282cd56ca050744a2f1c47facabd67417ee4c1354d9950e0d1c443feb5`.
Final analysis SHA-256: `54d0dcd76c7ad2763875872f63abb69c0ceb41245c4135a3ec2a9fc95a8c8f31`.
Combined raw rows SHA-256: `ec64e606a2c08b72111e16d09d08d43fb772da8a05b2ae44dab1cf8554edc2cb`.

Raw smoke, timed-out base, extension, combined rows, replay documents, logs, manifests, and analysis
are archived under `gs://clyde-frog/artifacts/replay-accounting-20261226/v2/`. The earlier `v1`
prefix contains the preliminary analysis before paired aggregate/censor fields were added; `v2` is
the final analysis package. `ARTIFACTS-V2.json` lists 342 files totalling 147,831,243 bytes, with
manifest SHA-256 `8a5c513e7e3ddde84bb575af6a9a80a73ca99b997f8a006939878f3b9afc2ad7`.
Full download and hash/size readback passed for **343 objects**, including the manifest, with zero
failures. The readback receipt is archived as `GCS-READBACK-V2.json` and has SHA-256
`c72f53abd16d12de40b6d8591b89d7fdb812c14d67043a8bd5478382037be559`.
Exact per-cell producer/replay/total values are in `RESULTS.md` and the archived analysis. Bulk data
remains outside Git.

The old primed artifacts package remains immutable historical evidence with producer-only totals.
Artifacts PR #38 marks that accounting boundary and will carry the corrected package and portfolio
disposition after independent review. No near-linear, asymptotic-subquadratic, wall-time, or sub-rho
claim is supported.
