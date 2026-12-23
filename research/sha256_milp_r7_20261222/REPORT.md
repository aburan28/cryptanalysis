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
- 31 binary weight variables w_e[i], w_a[i] (OR-based xdp+ weight)
- Objective: minimize Σ w_e[i] + Σ w_a[i]

Carry constraints (upper bound only — carry differences are nondeterministic):
- Upper bound: cd[i+1] ≤ Δα[i] + Δβ[i] + cd[i]
- Carry objective coefficient: 0.0 (carries constrain but don't cost)

Weight variables implement the xdp+ formula:
- w[i] = OR(Δα[i], Δβ[i], cd_in[i])
- Linearized: w ≥ each input, w ≤ sum of inputs
- cd_in[i] = cd[i-1] for i>0, absent for i=0

### Bugs fixed (2026-12-23)

1. **Carry objective was wrong (commit ba1b786)**: Initial version minimized
   carries directly (coeff 1.0). Then added majority-function lower bounds,
   which were mathematically wrong (carry DIFFERENCES don't follow majority).
   Correct fix: removed lower bounds, added OR-based weight variables with
   coeff 1.0, set carry coeff to 0.0.

2. **Expansion aux bound overflow (commit 5a95ca1)**: Expansion 4-way XOR
   `W[t] = σ₁(W[t-2]) ⊕ W[t-7] ⊕ σ₀(W[t-15]) ⊕ W[t-16]` has 6-8 input
   terms per bit position (depending on SHR truncation of σ₀, σ₁). The aux
   variable was hardcoded at 0..=2 but needs up to 0..=4. With dense kernel
   messages (many active words), 6+ inputs at a bit position exceeded the
   bound, causing false INFEASIBLE. Fixed to `0..=(n_inputs/2)` dynamically.

3. **Weight carry indexing (commit 5a95ca1)**: Weight variables used `ce[i]`
   (carry OUT of position i) but should use `ce[i-1]` (carry INTO position i).
   The xdp+ weight counts positions where carry_in is nonzero. Position 0 has
   no carry-in. Fixed to `ce[i-1]` for i>0, omitted for i=0.

### Carry-chain MILP results (output-only xdp+ weight)

| R  | Carry-chain weight | Analytical output | Solver time | Kernel hw |
|----|--------------------|--------------------|-------------|-----------|
| 16 | **6**              | 6                  | 0.03s       | 27        |
| 17 | **6**              | 6                  | 0.03s       | 27        |
| 18 | **113**            | 113                | 60s         | 50        |
| 19 | TIMEOUT (600s)     | 476                | —           | 139       |

The carry-chain MILP exactly matches the analytical XOR-linear output-only
weight for every tractable R. The XOR-linear trail is optimal for the output
additions — carry exploitation cannot improve it.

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

### Bit-level MILP trail invalidity (2026-12-23)

The bit-level model's R=19 "OPTIMAL weight=5" trail (W[7]=W[12]=0xffffffff)
was verified to NOT satisfy the boundary conditions under actual XOR-linear
propagation (boundary hw=64, not 0). The model's word-level activity
constraints are too weak: they require only "an active output has at least
one active input" but don't enforce the actual round function logic. The
bit-level model gives only a very loose lower bound.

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

### Systematic kernel search and weight analysis (2026-12-23)

For each R, searched all 256 single kernel vectors and all pairs (32640
combinations) for the minimum-weight kernel. Triples searched for R≥18.

#### Minimum output-only xdp+ weight (best kernel per R)

| R  | Output-only | Full XOR-linear | Msg hw | Active words |
|----|-------------|-----------------|--------|--------------|
| 16 | **6**       | 92              | 27     | 6            |
| 17 | **6**       | 92              | 27     | 6            |
| 18 | **113**     | 478             | 50     | 6            |
| 19 | **476**     | 1776            | 139    | 11           |

R=17 achieves the same weight as R=16 because the optimal kernel has ΔW[16]=0
(expansion difference vanishes).

#### Full weight breakdown for best-output kernel (R=16)

| Step | T1 chain | T2 | out_e | out_a | Total | Note |
|------|----------|----|-------|-------|-------|------|
| 1    | 29       | 0  | 0     | 0     | 29    |      |
| 2    | 25       | 3  | 3     | 3     | 34    |      |
| 5    | 29       | 0  | 0     | 0     | 29    |      |
| Other| 0        | 0  | 0     | 0     | 0     |      |
| **Total** | **83** | **3** | **3** | **3** | **92** | |

T1 chain dominates (90% of total). Output-only weight is 6 (3+3 from step 2).

The carry-chain MILP confirms: output-only weight = 6 = analytical formula.
No carry exploitation can improve the output additions.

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

### Critical finding: SAT collisions bypass XOR-linear weight

The CaDiCaL SAT solver finds R=16 collisions in 0.1s with the free
(unpinned) search. Analysis of the solution:

| Property | XOR-linear kernel | SAT-found collision |
|----------|-------------------|---------------------|
| Active msg words | 6 | 8 |
| Message diff hw | 27 | 48 |
| Output-only xdp+ | 6 | 324 |
| Full xdp+ weight | 92 | 1046 |
| Boundary hw | 0 | **124** |
| Expansion kernel? | Yes | **No** (ΔW[16]≠0) |
| Time to solve | N/A (brute force 2^92) | 0.1s |

The SAT-found collision has XOR-linear boundary hw=124 — the XOR-linear
prediction is completely wrong for this differential. The SAT solver
exploits **carry cancellations**: nonlinear effects in the actual carry
chains that make the collision hold despite the high XOR-linear weight.

Implications:
- XOR-linear kernel weight is a loose lower bound, not the true collision cost
- The SAT solver finds paths where carry differences in opposite directions
  cancel each other, which the xdp+ weight model cannot capture
- For R=19+, the approach should combine MILP-guided trails with SAT-based
  instantiation, not minimize XOR-linear weight alone
- Added `--pin-xor-diff` to the SAT builder for kernel-constrained search

### Comprehensive SAT collision search results

Exhaustive SAT search across configurations (CaDiCaL 1.9.5):

| R | Config | Timeout | Seeds | Result |
|---|--------|---------|-------|--------|
| 16 | free | 60s | 0 | **SAT 0.1s** (verified) |
| 17 | free | 60s | 0 | **SAT 2.7s** (verified) |
| 18 | free | 120s | 42 | **SAT 108s** (verified) |
| 16 | XOR-pinned kernel | 300s | 0 | TIMEOUT |
| 19 | free | 600s | 0,1,2,3,7,42 | TIMEOUT (all 6 seeds) |
| 19 | zero-expanded | 600s | 7,42 | TIMEOUT (both) |
| 19 | SFS | 300s | 42 | TIMEOUT |
| 19 | dead_from=16 | 300s | 42 | TIMEOUT |
| 19 | live_from=4 | 300s | 42 | TIMEOUT |
| 20 | SFS | 300s | 42 | TIMEOUT |
| 24 | SFS | 300s | 42 | TIMEOUT |

**R=18 is the SAT ceiling.** R=19 is intractable across ALL configurations:
free search, SFS, zero-expanded, narrow window, and 6 different seeds. Even
semi-free-start (SFS) with 256 extra bits of freedom fails at R=19,
confirming the difficulty is in state propagation, not IV constraints.

Growth: R=16→17 is 27x, R=17→18 is 40x. Extrapolating to R=19 gives
~4000s, suggesting the 1-hour long search may succeed.

The R=18 SAT collision uses ALL 16 message words (total XOR hw=293,
16 active words). It is NOT in the GF(2) expansion kernel.

### R=19 XOR-linear condition analysis

For the best GF(2) kernel, the R=19 XOR-linear weight breaks down as:

| Step | h+Σ₁ | +Ch | +K | +W | Σ₀+Maj | d+T1 | T1+T2 | Total | Range |
|------|-------|-----|----|----|--------|------|-------|-------|-------|
| 1 | 3 | 3 | 3 | 6 | 3 | 3 | 3 | 24 | free msg |
| 2 | 10 | 12 | 11 | 11 | 0 | 0 | 0 | 44 | free msg |
| 5 | 6 | 6 | 6 | 6 | 0 | 0 | 0 | 24 | free msg |
| 16 | 0 | 0 | 0 | 11 | 0 | 11 | 11 | 33 | EXPANSION |
| 17 | 17 | 21 | 14 | 21 | 20 | 13 | 21 | 127 | EXPANSION |
| 18 | 12 | 18 | 11 | 20 | 24 | 12 | 21 | 118 | EXPANSION |

- Free-message weight: 92 (reducible by message modification)
- Expansion weight: 278 (determined by expansion schedule)
- Total: 370

Even with perfect message modification, complexity is 2^278 — infeasible
via the XOR-linear approach.

### Structural barrier at R=19: message expansion is the bottleneck

Diagnostic tests isolating the difficulty source:

| R | Config | Conditions | Result |
|---|--------|------------|--------|
| 19 | free_schedule | state only (no expansion) | **SAT 0.1s** |
| 19 | standard | state + expansion | TIMEOUT 600s |
| 19 | SFS + dead_from=18 | 64-bit partial match, free CV | TIMEOUT 300s |
| 19 | SFS | full collision, free CV | TIMEOUT 300s |
| 19 | dead_from=18 | 64-bit partial match | TIMEOUT 300s |

The R=19 state propagation with **free messages** is trivial (0.1s). The
bottleneck is entirely the **message expansion schedule**, which couples
W[0..15] through the σ₀, σ₁ functions to determine W[16..18]. This creates
a highly constrained multi-objective problem that CDCL cannot decompose.

SAT encoding statistics:

| R | Vars | Clauses | Ratio | Solve time |
|---|------|---------|-------|------------|
| 16 | 28,961 | 128,706 | 4.444 | 0.1s |
| 17 | 31,533 | 140,362 | 4.451 | 2.7s |
| 18 | 34,105 | 152,018 | 4.457 | 108s |
| 19 | 36,677 | 163,674 | 4.463 | >3600s |

The clause-to-variable ratio increases linearly (~0.006 per step), ruling
out a ratio-driven phase transition. The hardness jump is structural: the
message expansion at steps 16-18 creates nonlinear dependencies that the
solver cannot decompose by learned-clause propagation alone.

### R=18 collision extension analysis

The R=18 collision (seed=42, 108s) uses ALL 16 message words with heavy
additive differences (hw 14-20 per word). The state differences converge:
Δa → 0 from step 11 onward, Δe → 0 from step 15 onward, giving the
R=18 collision at steps 15-18.

Extending to R=19 requires W[18] = σ₁(W[16]) + W[11] + σ₀(W[3]) + W[2]
to have zero (or small) XOR difference. The actual expansion difference
is 0xbf61269c (hw=17) — far too heavy for a single-step differential.

This means R=19 collisions require different message pairs than R=18
collisions. The expansion schedule at step 18 couples W[16], W[11],
W[3], W[2] nonlinearly, and the R=18 collision's heavy differences in
all 16 words leave no room for adjustment.

### Random expansion gap distribution

For random 16-word message pairs, the XOR difference of expanded words
W[16..18] follows a binomial distribution: mean hw = 48/96, minimum
found in 50M trials = 23. Finding hw=0 requires ~2^96 trials. The
expansion schedule acts as an essentially random function of the message
difference.

### Zero-expanded R=19 SAT

Even constraining messages to the GF(2) expansion kernel (ΔW[16..18]=0),
the R=19 state-side SAT problem times out at 600s. This confirms that
the difficulty is not just the expansion coupling but also satisfying
the state conditions: the kernel messages that zero out expansion have
very specific structure, leaving fewer degrees of freedom for the state
collision.

## Next steps (round 8)

1. **R=19 SAT: confirmed beyond monolithic SAT reach.** The 1-hour
   CaDiCaL search (seed=0, 3600s) timed out. CryptoMiniSat with native
   XOR reasoning (4 threads) was killed after 15+ minutes. The R=18
   collision seed sweep shows 60% timeout rate even at R=18 (3/5 seeds
   failed at 150s). R=19 requires a decomposed approach.

2. **Differential trail + message modification pipeline**: The
   established approach for >20-step SHA-256 collisions (Gong et al.
   2026/3538, Mendel-Nad-Schläffer, Stevens-Karpman-Peyrin). Combines
   MILP differential characteristics, sufficient conditions, neutral bits
   and step-by-step message modification. This decouples the problem into
   tractable subproblems that the monolithic SAT approach cannot.

3. **Signed (additive) differential trails**: Model additive differences
   Δ = M' - M (not XOR). The carry-chain analysis shows XOR weight is a
   poor proxy for actual collision difficulty. The SAT solver finds R=18
   collisions with XOR-linear weight 1000+ by exploiting carry
   cancellations. A signed MILP model would directly optimize for trails
   where carry cancellations help.

4. **Decomposed SAT encoding**: Instead of a monolithic two-copy
   encoding, separate the state propagation (easy, 0.1s) from the
   expansion schedule constraints. Incremental SAT with assumptions
   could solve the state side first and then check expansion compatibility.

## Files

- `suite/src/cryptanalysis/sha256_milp.rs`: MILP module (word + bit + carry-chain)
- `suite/src/cryptanalysis/sha256_birthday.rs`: Birthday/near-collision search
- `suite/src/cli/tools/icx.rs`: CLI wiring (`sha2-milp` subcommand)
- `research/sha256_milp_r7_20261222/data/r19_bitlevel.json`: R=19 trail
- `research/sha256_milp_r7_20261222/data/near_collision_landscape.json`: Near-collision landscape
- `research/sha256_milp_r7_20261222/REPORT.md`: This report
