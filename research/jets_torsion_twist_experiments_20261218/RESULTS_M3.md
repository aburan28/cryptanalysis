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

`target_pure_e_set_equal=true` on every instance. Thus **H_A3 is KILLED for this frozen panel**: shared-x enumeration supplied no additional E-only relation.

| Instance | Shared rows | Separate rows | Shared combined cost | Summed separate cost | Cost ratio |
|---|---:|---:|---:|---:|---:|
| I1s | 14 | 14 | 78,454 | 30,769 | 2.5498× |
| I2s | 21 | 21 | 82,874 | 37,994 | 2.1812× |
| I1m | 2 | 2 | 504,920 | 139,016 | 3.6321× |
| I2m | 0 | 0 | 503,360 | 131,648 | 3.8235× |

Combined cost is `M+S+20I`; M/S already include inversion exponentiation work. Since joint non-degenerate homogeneous yield equals summed separate yield and the shared cost is greater on at least three of four instances, **H_A3′ is KILLED for this panel**. This is a bounded enumeration-accounting result, not a theorem about every algebraic solver.

## B1 controls

All **256/256 planted targets** had their planted decomposition recovered. Medium-instance decomposable target counts were:

| Instance | Planted | Random matched | Random | Arbitrary-x |
|---|---:|---:|---:|---:|
| I1m | 59/64 | 27/64 | 325/1024 | 324/1024 |
| I2m | 62/64 | 27/64 | 481/1024 | 495/1024 |

The small-instance classes were all decomposable (64/64 each). Planted recovery is a correctness control, not natural-yield evidence. B4's preregistered TOST and arbitrary-target rate conclusion were not run.

## C1 singularity classification

| Instance | Zeros checked | Singular | Agreement after exact derivative recheck |
|---|---:|---:|---|
| I1s | 5,780 | 1,248 | 100% |
| I2s | 3,520 | 1,362 | 100% |
| I1m | 1,844 | 832 | 100% |
| I2m | 2,088 | 512 | 100% |
| **Total** | **13,232** | **3,954** | **13,232/13,232** |

C1.0 also passed on every instance. This supports the implemented C-2′ classifier on the frozen zero tables. It does not show a faster classifier `[pcc:unverified]`, new membership information, or an ECDLP advantage. C0 and C2–C4 are blocked, so H_C is unresolved.

## Evidence boundary

A0, A2, B1, C1.0, C1, and A3 passed on all four instances. Missing implementations, censored work, and zero-row cells are not promoted to general impossibility claims. B5 and matched same-target generic baselines were not run, so no end-to-end cost comparison exists.
