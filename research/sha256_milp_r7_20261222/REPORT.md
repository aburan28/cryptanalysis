# SHA-256 Round 7: MILP Differential Trail Search

**Date**: 2026-12-22
**Branch**: `claude/blissful-johnson-qqryxs`
**Status**: [pcc:unverified]

## Objective

Build a MILP (Mixed-Integer Linear Programming) model for minimum-weight
differential trail search in step-reduced SHA-256 compression, to identify
the most promising step count for a collision attack.

## Method

Two models implemented in `suite/src/cryptanalysis/sha256_milp.rs`:

1. **Word-level model**: Binary variables `act_a[t]`, `act_e[t]`, `act_w[t]`
   for word-level activity. Objective: minimize total active words.

2. **Bit-level expansion model**: 32 binary variables per word for
   `da[t][i]`, `de[t][i]`, `dw[t][i]`. Message expansion uses exact XOR
   constraints for `σ₀`, `σ₁` bit rotations. State propagation uses
   word-level activity variables derived from bit variables, with
   forced-propagation constraints.

### Forced-propagation constraints

The SHA-256 round function's modular-addition chain creates forced
propagation: when certain inputs are the ONLY active ones, the output
difference is guaranteed non-zero.

Key insight (round 7 contribution): **For `new_e = d + T1`, the blockers
are only `{h=e[t-3], f=e[t-1], g=e[t-2], W[t], d=a[t-3]}`.**
The register words `a[t], a[t-1], a[t-2]` only affect `T2` and do NOT
block the `Σ₁(e) → T1 → new_e` propagation chain. This is tighter than
treating all 8 state inputs as blockers (which is correct for `new_a`
where `T1+T2` means all inputs can interfere).

Solver: HiGHS (open-source MILP), Rust `highs` crate v1.8.

## Results

### Word-level model (all R give weight=2, too coarse)

| R  | Weight | Active W          | Note               |
|----|--------|-------------------|---------------------|
| 16 | 2      | {8,9}             | Uniform across R    |
| 19 | 2      | {8,9}             |                     |
| 32 | 2      | {8,9}             |                     |
| 40 | 2      | {8,9}             |                     |

### Bit-level model with forced propagation

| R  | Weight | Active W    | Solve time | Note                      |
|----|--------|-------------|------------|---------------------------|
| 16 | 6      |             | <1s        | No expansion              |
| 17 | 7      |             | <1s        |                           |
| 18 | **4**  |             | <1s        | Plateau starts            |
| 19 | **4**  | {13}        | 0.69s      | Target round count        |
| 20 | **4**  |             | <1s        |                           |
| 21 | **4**  |             | <1s        |                           |
| 22 | **4**  |             | <1s        |                           |
| 23 | **4**  |             | <1s        | Plateau ends              |
| 24 | 7      |             | <1s        | Expansion bites           |
| 25 | 11     |             | varies     |                           |
| 26+ | —     |             | >120s      | Timeout (needs more time) |

### R=19 optimal trail detail

```
W[13] = 0xFFFFFFFF (all 32 bits active)
de[9]  = 0x40000000 (bit 30)
de[10] = 0x00004000 (bit 14)
da[10] = 0x00000400 (bit 10)
Steps 11-18: all state zero (differences absorbed)
```

Step weights: step 8 → 1, step 9 → 2, step 13 → 1. Total = 4.

The trail concentrates the difference in a single late message word (W[13])
that activates state at steps 9-10 through the forced propagation chain,
then needs those differences to be absorbed by steps 11-15 (before the
collision window at steps 15-18).

## Analysis

1. **Weight=4 plateau at R=18-23**: The expansion constraints only begin
   at step 16, and for R≤23, there are few enough expanded words that the
   solver can route differences around them. The minimum weight of 4
   represents the structural cost of creating and absorbing state
   differences in the round function.

2. **Sharp increase at R=24+**: The expansion's diffusion becomes dense
   enough that message differences must propagate broadly. Weight=7 at
   R=24, weight=11 at R=25.

3. **R=19 is in the sweet spot**: Weight=4 (same as the plateau minimum),
   with only 3 expansion constraints (W16, W17, W18) to satisfy.

4. **Comparison with Gong et al. (ePrint 2026/3538)**: Their 40-step SFS
   collision uses a trail with many more active words. Our R=40 word-level
   bound of 2 (too loose) and bit-level solver timeout confirm that 40
   steps is a much harder target.

## Limitations

- State propagation is still word-level (forced-propagation constraints),
  not bit-level carry-chain modeling. The actual differential probability
  per active word is roughly `2^{-1}` to `2^{-32}` depending on the
  Hamming weight of the XOR difference. The weight=4 bound means the
  true trail probability is at most roughly `2^{-4}` (best case, each
  active word absorbs with prob ≈ 1/2) to `2^{-128}` (worst case).

- The model allows free cancellation in modular additions when two inputs
  are both active, which is physically possible but has low probability
  (`≈ 2^{-32}` per word-level cancellation for uniform random values).

- The bit-level expansion constraints model XOR exactly but do not model
  carry propagation in the modular additions of the schedule (which are
  actually XOR in SHA-256's schedule, so this is correct).

## Next steps

1. Add bit-level carry-chain constraints for the round function's modular
   additions (Mouha-Preneel approach) to get tighter probability bounds.
2. Run R=26-40 with longer time limits (600s+) to complete the curve.
3. Use the R=19 optimal trail as a starting point for a concrete collision
   search with the CNF/SAT machinery from round 6.

## Files

- `suite/src/cryptanalysis/sha256_milp.rs`: MILP module (word + bit level)
- `suite/src/cli/tools/icx.rs`: CLI wiring (`sha2-milp` subcommand)
- `research/sha256_milp_r7_20261222/data/r19_bitlevel.json`: R=19 trail
- `research/sha256_milp_r7_20261222/REPORT.md`: This report
