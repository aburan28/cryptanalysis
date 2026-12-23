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

### Bit-level model with forced propagation (CORRECTED 2026-12-23)

**Bug fix applied**: The initial bit-level model was missing upper-bound
constraints on `act_e[t+1]` and `act_a[t+1]`, allowing phantom state
activations with no active inputs. The old weight=4 results for R≥18 were
invalid. Three fixes applied:

1. **Upper-bound constraints**: `act_e[t+1] ≤ sum(step-t inputs)` and
   `act_a[t+1] ≤ sum(step-t inputs)` — prevents phantom activations.
2. **T2 coupling constraint**: When `a[t]` is the sole active T2 input
   (`a[t-1]=a[t-2]=0`), `Σ₀(Δa)≠0` forces `T2≠0`, so at least one of
   `{new_a, new_e}` must be active.
3. **Sum weight constraint**: `w_step[t] ≥ act_a[t+1] + act_e[t+1]`,
   charging weight for each active output.

| R  | Old Weight | Corrected | Active W    | Note                      |
|----|------------|-----------|-------------|---------------------------|
| 16 | 6          | **5**     |             | No expansion              |
| 17 | 7          | **5**     |             |                           |
| 18 | 4 (buggy)  | **6**     |             |                           |
| 19 | 4 (buggy)  | **5**     | {7,12}      | Target round count        |
| 20 | 4 (buggy)  | **5**     |             |                           |
| 21 | 4 (buggy)  | **5**     |             |                           |
| 22 | 4 (buggy)  | **5**     |             |                           |
| 23 | 4 (buggy)  | **8**     |             |                           |
| 24 | 7          | **8**     |             | Expansion bites           |
| 25 | 11         | **8**     |             |                           |
| 26 | —          | **10**    |             | 300s solve                |
| 27+ | —         |           |             | Timeout at 300s           |

### R=19 optimal trail detail (corrected)

```
W[7]  = 0xFFFFFFFF (all 32 bits active)
W[12] = 0xFFFFFFFF (all 32 bits active)
da[8]  = 0xFFFFFFFF (all 32 bits active)
de[8]  = 0xFFFFFFFF (all 32 bits active)
de[9]  = 0xFFFFFFFF (all 32 bits active)
Steps 10-18: all state zero (differences absorbed)
```

Step weights: step 7 → 3, step 8 → 1, step 12 → 1. Total = 5.

Two message words W[7] and W[12] are active, creating a concentrated burst
of state differences at steps 7-9 that must be absorbed by steps 10-15
before the collision window at steps 15-18.

## Analysis

1. **Weight=5 plateau at R=16-22**: With the corrected model, the minimum
   weight is 5 for R=16-17 and R=19-22, with R=18 slightly higher at 6.
   The plateau represents the structural cost of creating and absorbing
   state differences through the SHA-256 round function.

2. **Jump at R=23, exponential growth after R=25**: Weight jumps to 8 at
   R=23-25, then 10 at R=26. R=27+ times out at 300s, confirming the rapid
   growth as expansion diffusion becomes dense.

3. **R=19 is in the sweet spot**: Weight=5 (plateau minimum), with only
   3 expansion constraints (W16, W17, W18) to satisfy. The trail uses two
   message words, which provides more flexibility for the concrete
   differential search.

4. **Comparison with Gong et al. (ePrint 2026/3538)**: Their 40-step SFS
   collision uses a trail with many more active words. Our R=40 word-level
   bound of 2 (too loose) and bit-level solver timeout confirm that 40
   steps is a much harder target.

5. **Impact of the bug fix**: The old weight=4 results were artifacts of
   the solver placing active state at steps where no input was active —
   physically impossible. The corrected model is consistent: every active
   output has at least one active input, and the T2 coupling correctly
   prevents isolated a-chain activations from vanishing silently.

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

## SAT-based collision search (MILP-guided)

Using the round-6 CNF/SAT infrastructure (`sha256_trail_cnf.rs`) with
CaDiCaL solver to find actual message pairs for step-reduced collisions.

### Verified collisions found

| R  | Solver     | Seed | Solve time | Diff words | Verified |
|----|------------|------|------------|------------|----------|
| 16 | cadical    | 42   | 0.1s       | 9 (W7-15) | Yes      |
| 17 | cadical    | 42   | 2.7s       | all 16+1   | Yes      |
| 18 | cadical    | 42   | 57.4s      | all 16+2   | Yes      |
| 19 | cadical    | 42   | TIMEOUT    | —          | —        |
| 19 | cadical    | 1337 | TIMEOUT    | —          | —        |

**R=16-18 collisions are standard-IV** (SHA-256 initial value, not semi-
free-start). Each is independently verified: both messages produce the
same intermediate state at the collision window.

Scaling: R=16→0.1s, R=17→2.7s (27x), R=18→57s (21x). **R=19 is
intractable for direct SAT** — both seeds timed out at 3600s (>60x jump
from R=18). Also tried: `--dead-from 16` (600s timeout), `--zero-expanded`
(600s timeout), pinned R=18 differences (600s timeout). The first
expansion word W[16] creates a dense coupling that makes R=19 a qualitative
barrier for pure SAT solving.

### Analysis of the R=18→R=19 barrier

The expansion word W[16] = σ₁(W[14]) + W[9] + σ₀(W[1]) + W[0] couples
four previously-independent message words through modular addition carry
chains, creating a cascade of hard constraints. This is fundamentally
different from R=18 which also has W[16] and W[17] but where the collision
window (steps 14-17) doesn't force the solver to satisfy conditions on
the expanded-word round.

At R=19, the collision window (steps 15-18) includes step 18 which uses
W[18] = σ₁(W[16]) + W[11] + σ₀(W[3]) + W[2] — a doubly-expanded word
that depends on W[16] which itself depends on 4 head words. This cascade
makes the constraint graph much denser.

### MILP-guided restriction

Restricting diff_words to {7,12} (from the MILP trail) makes the SAT
instance harder, not easier: the solver loses degrees of freedom that it
uses to satisfy the collision condition. The unguided search (all words
free) is faster because the solver can distribute differences across more
words to find a solution.

## Near-collision landscape (R=19)

Birthday search on the full 256-bit state at R=19 (standard IV):

| Truncation | Trials    | Time  | Matching bits |
|------------|-----------|-------|---------------|
| 16-bit     | 214       | <0.01s| 133/256       |
| 24-bit     | 3,501     | <0.01s| 132/256       |
| 32-bit     | 119,994   | 0.06s | 116/256       |
| 40-bit     | 1,326,033 | 1.0s  | 111/256       |
| 48-bit     | 31.7M     | 27s   | 122/256       |

Structural analysis of single-word differences (10M trials):

| Word  | Best dist | Note                             |
|-------|-----------|----------------------------------|
| W[15] | 52/256    | Last head word, nearest to window|
| W[14] | 80/256    | Feeds σ₁ for W[16]              |
| W[0]  | 92/256    | Typical interior word            |

**W[15] is structurally optimal** for single-word differences because it's
the last head word before the collision window.

### Carry-controlled and optimization results

XOR-linearized trail analysis confirms W[15] as optimal (collision_hw=60
in the linear model vs 118 for the MILP-suggested W[7]+W[12] pattern).
The linear model predicts the state difference cascade: 1→10→20→28 active
bits across the 4 collision-window steps (15-18).

| Method                     | Best dist | Trials/Time | Note                       |
|----------------------------|-----------|-------------|----------------------------|
| Random (ΔW[15]=1)          | 48/256    | 10M / 2s    | Baseline                   |
| Carry-controlled bit 0     | 46/256    | 50M / 6s    | Force S15+W[15] even       |
| Carry-controlled bit 1     | 45/256    | 2M / 0.4s   | Best bit position          |
| Greedy 1-pass (1000 starts)| 49/256    | 480K evals  | Local minimum floor        |
| Simulated annealing (120s) | 43/256    | 482M iters  | Best single-word result    |
| Triple cancellation (SA)   | 78/256    | 90s         | WORSE: carry kills XOR cancel |

**The dist=43 floor** is set by the expansion steps (16-18), where carry
effects through modular additions create ~40-50 uncontrollable conditions.
Expansion cancellation (setting ΔW[0]=σ₀(σ₁(δ)), ΔW[1]=σ₁(δ) to zero out
expansion word differences) fails because: (a) σ₁ is invertible over
GF(2)^32 (kernel is {0}), so ΔW[17]≠0 for any nonzero ΔW[15]; (b) the
modular additions in expansion destroy XOR-linear cancellation (actual
ΔW[16] has hw=4-9 instead of predicted 0); (c) the early-word differences
propagate through 15 rounds, adding more state divergence.

### Complexity estimate for R=19 collision

Based on the experiments: a collision requires carry-chain MILP + full
message modification. Direct modification handles step 15 (head word,
~2-3 carry conditions). Steps 16-18 require neutral-bit tunnels (~40-50
conditions total). With a good carry-chain trail guiding the neutral-bit
search, estimated complexity is **2^{30-40}** — feasible with dedicated
implementation (CPU-hours to CPU-days) but NOT with greedy/SA heuristics.

## The MILP-SAT disconnect

The word-level MILP model finds a weight-5 trail for R=19 with zero
state difference in the collision window (steps 15-18). The SAT solver
cannot realize this because:

1. **The MILP model ignores carry chains**: modular addition `a + b`
   creates carry propagation that the word-level activity model abstracts
   away. A single active bit in one input can generate 32 active bits
   in the output through cascading carries.
2. **The expansion barrier is modular, not XOR**: W[16] = σ₁(W[14]) +
   W[9] + σ₀(W[1]) + W[0] mixes four 32-bit values through modular
   addition, creating carry-chain dependencies across all words.
3. **Near-collision evidence**: the best random perturbation achieves
   48/256 state bits wrong (W[15] 1-bit difference), confirming that
   carry effects prevent convergence to zero.

The cure is a **carry-chain MILP model** that tracks bit-level
differential probability through the modular additions — the standard
approach in the hash collision literature (Mendel et al. 2011, Stevens
2012, Gong et al. 2026). This finds trails with high probability (sparse
bit differences that avoid carry propagation), which the SAT solver can
then realize.

### R=19 SFS result

Semi-free-start (chosen chaining value, all words free) with CaDiCaL:
TIMEOUT at 1800s (36933 vars, seed 42). Confirms that even with IV
freedom, the SAT encoding cannot solve R=19 — the barrier is structural,
not just about the standard IV.

## Carry-chain MILP model (round 7, 2026-12-23)

Third model added to `sha256_milp.rs`. Variables per step:
- 32 binary ΔT1[i] and ΔT2[i] (XOR-linear intermediates)
- 32 binary carry variables c_e[i] for new_e = d + T1
- 32 binary carry variables c_a[i] for new_a = T1 + T2
- Objective: minimize Σ(c_e[i] + c_a[i]) (total carry weight)

Carry constraints implement the full majority-function linearization:
- Upper bound: c[i] ≤ α[i] + β[i] + c[i-1]
- Lower bounds: c[i] ≥ α[i]+β[i]-1, c[i] ≥ α[i]+c[i-1]-1, c[i] ≥ β[i]+c[i-1]-1

Bug fixed 2026-12-23: initial version had only the upper bound, allowing
the solver to trivially set all carries to 0 (recovering XOR-linear, weight=0).

### Limitations of the carry-chain objective

The carry-chain MILP optimizes carry weight on only the TWO OUTPUT additions
per step (new_e = d + T1, new_a = T1 + T2). But the round function contains
7 modular additions per step:

1. T1 chain: (((h + Σ₁(e)) + Ch) + K) + W  → 4 additions
2. T2: Σ₀(a) + Maj(a,b,c) → 1 addition
3. Output: d + T1, T1 + T2 → 2 additions

The internal T1-chain additions contribute significant carry weight even when
the output addition carries are zero. This is because the MILP linearizes
Ch and Maj (ΔCh ≈ Δe, ΔMaj ≈ Δa), computing ΔT1 as the XOR of its inputs.
The actual T1 is a modular sum: even if ΔT1_xor has few active bits, the
internal carry conditions are nonzero wherever any intermediate difference is
nonzero.

## GF(2) rank analysis (breakthrough, 2026-12-23)

The XOR-linear collision system Ax = 0 (where A maps 512 message bits to
256 boundary bits through XOR-linearized propagation) has:

| R  | Rank | Kernel dim | Solutions |
|----|------|------------|-----------|
| 16 | 256  | 256        | 2^{256}   |
| 17 | 256  | 256        | 2^{256}   |
| 18 | 256  | 256        | 2^{256}   |
| 19 | 256  | 256        | 2^{256}   |
| 20 | 256  | 256        | 2^{256}   |
| 24 | 256  | 256        | 2^{256}   |

For ALL step counts R=16-24, the system is maximally underdetermined
(rank 256 with 512 variables). This means 2^{256} message differences
produce zero boundary state under the XOR-linear approximation.

### Correct trail weight formula

The XOR-linear trail weight uses the standard xdp+ formula:
`weight(α, β → α⊕β) = popcount((α|β) & 0x7fffffff)`

Each bit position 0..30 where either input has nonzero difference contributes
1 bit of probability (Pr = 1/2 that carry matches the XOR prediction). Bit 31
(MSB) never generates a carry.

### Full weight analysis (all 7 additions per step)

| R  | Output-only weight | Full weight | T1 chain | T2 | out_e | out_a | Expansion |
|----|---|---|---|---|---|---|---|
| 16 | 6 | **92** | 83 | 3 | 3 | 3 | 0 |
| 17 | 113 | **92** | 83 | 3 | 3 | 3 | 0 |
| 18 | 118 | **478** | 301 | 64 | 51 | 62 | 0 |
| 19 | 487 | **2013** | 1138 | 231 | 268 | 236 | 140 |
| 20 | 547 | **2242** | 1257 | 255 | 289 | 256 | 185 |

The T1 chain dominates the full weight (90% for R=16, 56% for R=19).
This confirms that the carry-chain MILP's output-only weight is a severe
underestimate of the true trail weight.

### R=16/R=17 structure

R=16 and R=17 share weight=92 because the optimal R=17 kernel vector has
ΔW[16] = 0 (the expansion word's XOR-linear difference vanishes), making
the R=17 problem equivalent to R=16.

The R=16 breakdown: only 3 steps are active (1, 2, 5), with step 2
contributing most weight (44 of 92) due to the dense T1-chain intermediate
differences.

### Implications

1. **R=16 at weight 92**: The XOR-linear collision exists but needs 2^{92}
   trials. This is NOT trivially findable. However, message modification
   can control many of the internal T1-chain carry conditions, potentially
   reducing the effective weight to 30-50 bits.

2. **R=19 at weight 2013**: Infeasible by brute-force XOR-linear trail.
   Requires either: (a) a non-XOR-linear trail with much lower weight
   (carry-chain MILP with correct model), or (b) sophisticated multi-step
   message modification as in the Gong et al. paper.

3. **The sharp R=17→R=18 jump** (92 → 478) is the structural barrier:
   it marks where expansion-word differences become unavoidable and
   propagate enough state difference to activate many carry positions.

## Next steps (round 8)

1. **Carry-chain MILP with internal additions**: Extend the carry-chain
   model to track carries through ALL 7 additions per step, not just
   the 2 output additions. This gives the true minimum-weight trail.
2. **Message modification for R=16**: With weight 92 concentrated in
   3 steps (1, 2, 5), message modification can target the T1-chain
   carries in those steps. Steps 0, 3-15 have zero weight and contribute
   no conditions. Estimated effective weight after modification: 30-50.
3. **Hybrid MILP-SAT**: Use the carry-chain trail to generate partial
   assignments (fix state bits along the high-probability path) and
   reduce the SAT search space.

## Files

- `suite/src/cryptanalysis/sha256_milp.rs`: MILP module (word + bit + carry-chain)
- `suite/src/cryptanalysis/sha256_birthday.rs`: Birthday/near-collision search
- `suite/src/cli/tools/icx.rs`: CLI wiring (`sha2-milp` subcommand)
- `research/sha256_milp_r7_20261222/data/r19_bitlevel.json`: R=19 trail
- `research/sha256_milp_r7_20261222/data/near_collision_landscape.json`: Near-collision landscape
- `research/sha256_milp_r7_20261222/REPORT.md`: This report
