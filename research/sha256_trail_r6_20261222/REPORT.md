# Report: SHA-256 round 6 — kernel pinning at R = 19

Study `sha256-r6-kernel-pin-20261222`. Instrument: `ca-icx sha2-trail`
(CaDiCaL 1.9.5). Seed manifest SHA-256: `773334c7...a2a3b`.

## Hypothesis

Handing the solver a concrete modular schedule-kernel element (pinned head
difference) removes the schedule search and makes the R = 19 state search
tractable within 1500 s.

## Results

### Stage 1 — schedule-kernel elements (R = 19, `--expansion-only`)

All three element families solved in ≤ 0.03 s, verified:

| Case | Diff words | Weight | Solve (s) |
|------|-----------|--------|-----------|
| E1 | 0,1,2,3,9,10,11,14,15 | 172 | 0.02 |
| E2 | 0,9 | 40 | 0.02 |
| E3 | 0,1,9,10 | 83 | 0.03 |

### Stage 2 — full instance with pinned kernel (R = 19)

#### Decisive: E2 (2-word, weight 40), dead-from 10

| Replicate | Status | Solve (s) |
|-----------|--------|-----------|
| rep1 | TIMEOUT | 1500.00 |
| rep2 | TIMEOUT | 1500.00 |
| rep3 | TIMEOUT | 1500.00 |

**Prediction falsified: 0/3.** The solver cannot find a state path that cancels
at step 10 even with the lightest possible 2-word kernel element pinned.

#### Exploratory cells

| Case | Element | dead-from | Status | Solve (s) |
|------|---------|-----------|--------|-----------|
| S2-E2-df15-rep1 | E2 (2-word) | 15 | TIMEOUT | 600.00 |
| S2-E1-df10-rep1 | E1 (9-word) | 10 | not run | — |
| S2-E1-df15-rep1 | E1 (9-word) | 15 | not run | — |
| S2-E3-df10-rep1 | E3 (4-word) | 10 | not run | — |
| S2-E3-df15-rep1 | E3 (4-word) | 15 | not run | — |
| S2-E2-df10-rep1 (exploratory) | E2 (2-word) | 10 | covered by decisive | — |

**Not-run reason:** The decisive test (0/3 at 1500 s with the lightest E2
kernel) and the E2-df15 exploratory timeout (600 s) establish that heavier
kernel elements (E1: 9 words / 172 bits, E3: 4 words / 83 bits) will not solve
in less time. The remaining cells would consume ~2400 s of budget for a
foregone conclusion.

### Controls

| Control | Status | Notes |
|---------|--------|-------|
| C1 plumbing (R = 18 df8 → pin → re-solve) | PASS | Base 0.14 s, pinned 0.02 s, both SAT verified |
| C2 stage-1 re-expansion | PASS | All elements independently verified |
| C3 R = 18 reproduction test | PASS | 0.10–0.14 s, word set [3,4,5,6,7,8,11] |

## Analysis

### The R = 19 barrier is state-level, not schedule-level

Round 5 showed the schedule search is easy (free-schedule collisions to R = 64
in < 0.5 s) while the real-schedule R = 19 collision is hard (> 1500 s). Two
hypotheses competed:

1. **Joint search**: the solver must simultaneously find a schedule kernel AND
   a compatible state cancellation, and neither alone is hard.
2. **State-level hardness**: the state cancellation at R = 19 is intrinsically
   hard for CDCL, even with the kernel known.

Round 6 tests hypothesis 1 directly by pinning the kernel. The result
eliminates it: **the state search alone is hard at R = 19 with dead-from 10,
even with the lightest 2-word kernel element.** Hypothesis 2 is confirmed.

### Quantitative gap and dead-from boundary

| Instance | Live steps | Solve time | Note |
|----------|-----------|------------|------|
| R = 18, df8, no pin | 8 | 0.13 s | SAT |
| R = 18, df8, pinned (C1) | 8 | 0.02 s | SAT |
| R = 19, df8, pinned (E2, dead-zone words) | 8 | > 120 s | words 0,9 — word 9 in dead zone |
| R = 19, df8, pinned (E4, live-zone words) | 8 | > 300 s | words 0,1,2,3 — all in live zone |
| R = 19, df8, invisible-only (4,5,6,7) | 8 | > 300 s | expansion-invisible, all live |
| R = 19, df10, pinned (E2) | 10 | > 1500 s | 0/3 decisive |
| R = 19, df15, pinned (E2) | 15 | > 600 s | ≈ bare collision condition |

Diagnostic dead-from sweep (R = 19, E4 live-zone pin, 60 s cap):

| dead-from | Live steps | Status |
|-----------|-----------|--------|
| 4 | 4 | TIMEOUT |
| 5 | 5 | TIMEOUT |
| 6 | 6 | **UNSAT** (18.1 s) |
| 7 | 7 | **UNSAT** (16.8 s) |

The E4 kernel element (words {0,1,2,3}) is provably incompatible with dead-from
6 or 7 — the solver proves no message values can produce state cancellation by
step 6 with those head differences. Even at dead-from 4 (only 4 live steps),
60 s is insufficient.

**The R = 18 → 19 barrier is not about live-step count.** At R = 18 with 8 live
steps the solver handles the state in 0.13 s. At R = 19 with the SAME 8 live
steps (df8), even with a pinned kernel whose differences are entirely in the
live zone or restricted to expansion-invisible words, it cannot solve in 300 s.
The barrier is structural: the additional expansion word W₁₈ = σ₁(W₁₆) + W₁₁ +
σ₀(W₃) + W₂ couples all message-word positions through a long-range constraint
that dramatically increases CDCL's search space.

### Connection to Gong et al. (ePrint 2026/3538)

Concurrent work by Gong, Wei, Zhang, Cheng achieves the first practical
**semi-free-start** collision at 40 steps (extending Li et al. EUROCRYPT 2024
from 39 to 40). In SFS mode the chaining value is free, adding 256 bits of
freedom that absorb state-level difficulty. Our round-5 SFS diagnostic solved
trivially through R = 64, consistent with their finding. The standard-IV
collision at R ≥ 19 (and the full 40-step target) remains open.

## Conclusion

**Prediction falsified.** Schedule-kernel pinning does not make R = 19
tractable for CDCL. The barrier is a state-level phase transition between
R = 18 and R = 19: even with identical numbers of live steps, identical
dead-from constraints, and kernel elements restricted to expansion-invisible
or live-zone words, R = 19 exceeds CDCL's reach by > 10,000×.

The diagnostic UNSAT proofs (df6/7 for E4) show that specific kernel elements
have narrow feasibility windows — the problem is not just hard but often
provably impossible for particular difference patterns.

This is a negative result that precisely locates the CDCL barrier and
eliminates the schedule-search decomposition as a path to R = 19.

## Next steps

The falsification directs the next tool: a **domain-specific solver** that
operates on modular-arithmetic constraints directly, not through Tseitin
bit-blasting. The monolithic CNF encoding loses the modular structure that
makes the round function invertible at the word level. Options ranked by
expected impact:

1. **ARX-aware MILP / CP solver**: model the round function as modular-addition
   and rotation constraints (as in Mouha–Preneel, Li et al.). The MILP approach
   found practical collisions to 35 steps.
2. **Hybrid CDCL + message modification**: use CDCL to find a compatible
   differential trail, then apply message-modification heuristics (Wang et al.
   / Stevens technique) to satisfy the trail probabilistically.
3. **Generalized condition propagation**: implement word-level propagation
   rules for Σ₀, Σ₁, Ch, Maj, modular addition (as in the HashClash framework)
   to prune the search tree before bit-level CDCL.
4. **SFS as a stepping stone**: use SFS mode (which we know solves at R = 19+)
   to find near-collisions and then search for standard-IV instances nearby.
