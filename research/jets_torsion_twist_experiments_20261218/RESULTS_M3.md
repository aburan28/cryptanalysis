# Frozen m=3 results

**Status:** partial protocol run; implemented stages only. All measurements are producer-local `[pcc:unverified]` pending independent Mythos outcome review. No end-to-end ECDLP, asymptotic, or first-order usefulness claim is made.

## Reproduction

- Commit: `1c94a361c8d820ca4637840b0cd1491200d6c2d7`.
- Command: `cargo run --release --example jets_torsion_twist_experiment -- --m 3 --out ../research/jets_torsion_twist_experiments_20261218/run-m3`.
- Protocol: `PROTOCOL.md`, SHA-256 `413c3afc5151ab2fa83884d2622a801ac950b815e6118c225831e09de5e7f484`.
- Frozen seeds: `SEEDS.json`, status `frozen_v1.1`.
- Replay BLAKE3: `ea48d79a93896c3c74ec17313edcc63fb148aeeda1b18a5ff2c28cb787666433`.
- Overall status: `BLOCKED`, because A1, A2.0, B2–B5, C0, and C2–C4 are unimplemented. The optimized m=4 pipeline was not run.

The first attempt halted on an oracle implementation bug at `[0,8,31,114]`. The target was omitted from the sum and only `-R` was searched. The corrected oracle includes the target and both signs, has an exact regression, and passes 10/10 driver tests. The results below come only from the fresh corrected run.

## A3 shared-x accounting

**H_A3 (homogeneous form) meets its preregistered 4/4 set-equality gate.** I2m contributes ∅=∅ and I1m a singleton; substantively there are ten pure-E relations in I1s/I2s. The pure-E tuple set of shared-V is identical to the V_E tuple set by construction, so equality is implied by the enumerator design and is consistent with the quadratic-twist Frobenius constraint. No target-inclusive shared-x enumeration was run. Tuple-level identity, rather than counts alone, remains a replay obligation.

| Instance | Shared rows | Separate rows | Shared M+S | Summed separate M+S | M+S ratio |
|---|---:|---:|---:|---:|---:|
| I1s | 14 | 14 | 73,294 | 25,609 | 2.8620× |
| I2s | 21 | 21 | 75,874 | 30,994 | 2.4480× |
| I1m | 2 | 2 | 504,360 | 138,456 | 3.6427× |
| I2m | 0 | 0 | 503,360 | 131,648 | 3.8235× |

M/S already include inversion exponentiation work, so the earlier `M+S+20I` presentation double-counted inversions and is withdrawn. **H_A3′ meets its homogeneous gate:** joint non-degenerate homogeneous yield equals summed separate yield and shared cost is greater on 4/4 instances. Cost per relation is defined on 3/4; I2m yields 0/0. The excess is exactly `11·[C(n_E+n_t−2,3)−C(n_E,3)−C(n_t,3)]` = 47,685 / 44,880 / 365,904 / 371,712, because mixed tuples yield no non-degenerate relation and zero-handling work is identical in the arms. This is a deterministic enumeration-accounting identity, not a theorem about every algebraic solver.

## B1 controls

All **256/256 planted targets** had their planted decomposition recovered. Medium-instance decomposable target counts were:

| Instance | Planted | Random matched | Random | Arbitrary-x |
|---|---:|---:|---:|---:|
| I1m | 59/64 | 27/64 | 325/1024 | 324/1024 |
| I2m | 62/64 | 27/64 | 481/1024 | 495/1024 |

Here `decomposable` means at least one **non-degenerate semantic zero**. Planted recovery instead checks for the exact planted witness row, including degenerate rows; thus 256/256 recovery coexists with 59/64 and 62/64 non-degenerate planted targets. The small-instance classes were all decomposable (64/64 each). The identical 27/64 random-matched counts on I1m/I2m are recorded as observed coincidences, not pooled estimates.

Planted recovery is a correctness control, not natural-yield evidence. Degenerate/mixed zero counts are identical for planted and random-matched targets on all instances and much higher per target than for random/arbitrary-x. These targets share degeneracy strata by construction, but the enumeration domains and per-target zero lists must be verified `[pcc:unverified]` before any cross-class rate comparison. B4's preregistered TOST and arbitrary-target rate conclusion were not run.

## C1 singularity classification

| Instance | Zeros checked | Singular | Agreement after exact derivative recheck |
|---|---:|---:|---|
| I1s | 5,780 | 1,248 | 100% |
| I2s | 3,520 | 1,362 | 100% |
| I1m | 1,844 | 832 | 100% |
| I2m | 2,088 | 512 | 100% |
| **Total** | **13,232** | **3,954** | **13,232/13,232** |

C1.0 also passed on every instance. There were zero initial jet/criterion disagreements; exact interpolated derivatives were used to recheck any mismatch, and none persisted. Here `r` is the number of K-points over the coordinate tuple modulo global negation and `J` is the set of coordinates that are 2-torsion points, not the set of vanishing partials. No singular case occurs in the non-degenerate pure-E target stratum (0/7,503), so classifier sensitivity on that ECDLP-relevant stratum is untested. This supports only the implemented C-2′ classifier's self-consistency on the frozen zero tables. It does not show a faster classifier `[pcc:unverified]`, new membership information, or an ECDLP advantage. C0 and C2–C4 are blocked, so H_C is unresolved.

## Evidence boundary

A0, the main A2 enumeration (distinct from the unimplemented A2.0 exhaustive two-curve sweep), B1, C1.0, C1, and A3 passed on all four instances. Missing implementations, censored work, and zero-row cells are not promoted to general impossibility claims. B5 and matched same-target generic baselines were not run, so no end-to-end cost comparison exists.
