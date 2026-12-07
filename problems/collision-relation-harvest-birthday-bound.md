# Rho walks that harvest factor-base relations pay the birthday bound per relation

- **Status:** `open` (measured; the generic bound is standard)
- **Kind:** empirical bottleneck matching a known generic bound
  (collision counting / Shoup); no non-generic lever identified
- **Affected work:** lead L3 of `research/relation_leads_20261202/`
  (isogeny-labs/cryptanalysis#2227); crypto
  `research/notes/index-calculus/RESEARCH_RESIDUAL_WALKS.md` and the fp31
  large-prime graphs reach the same bound by other routes
- **Next action owner:** unassigned
- **Last updated:** 2026-12-03

## Problem

A parallel collision search whose steps include r factor-base points of
unknown log does produce relations among those logs. But it produces them at
the birthday rate. The cost to solve one logarithm grows like √(r+1) times
plain rho, so harvesting relations this way never pays for itself.

**Instances:** E/F_p of prime order q, q from 2^20 to 2^26.3; 16 walkers;
32 r-adding steps; 24 shared targets.

## Evidence and uncertainty

- **Observed** (`research/relation_leads_20261202/l3_fb_walk/`,
  `results.json` sha256 b182f7fb…, `summary.json`):
  - 576 solves, every log verified by scalar multiplication.
  - **Walks and walk starts only** (34 scalar multiplications charged,
    not 16 as first stated):
    - paired cost over r = 0 is 0.78–0.94·√(r+1), with 95% bootstrap
      intervals;
    - the slope of the log cost ratio against log(r+1) is 0.455, 0.518,
      0.510 and 0.556.
  - **With each arm charged for building its own 32 − r known steps**
    (`l3_fb_walk/charge_known_steps.py`, added 2026-12-03). The docstring
    says this cost is charged, but the code left it out.
    - The ratios are 1.08–4.47 = 0.47–0.85·√(r+1).
    - The slopes are 0.29, 0.39, 0.43 and 0.51, rising toward 0.5 as the
      fixed O(log q)-per-step cost is amortised.
    - The "±30% of √(r+1)" prediction is missed at q ≤ 2^24 under this
      count.
  - No r ≥ 1 arm is cheaper than rho at any q, under either count. At
    r = 1, three of four intervals include 1.
  - Replay of one target per arm: identical. The validator reproduced
    `results.json` byte for byte. It stores `k_ok` and not the recovered
    k.
- **Derived or proved:** c relations by collision need about √(2cq) walk
  points (expected collisions among n points ≈ n²/2q), and r + 1 relations
  are needed. Generic-group lower bound (Shoup, cited): Ω(√q) per logarithm.
- **Suspected explanation:** none needed. The walk-only measurement sits
  on the bound. The charged one approaches it as q grows.
- **Missing capability:** a cheap homomorphism from G_q onto a smaller
  quotient, which would enable generalised-birthday (k-tree) relation
  search. E(F_p) of prime order has no nontrivial quotient.
- **What this evidence does not establish:** nothing about non-generic steps
  (decomposition-assisted walks are covered by the residual-walk and
  per-step m = 2 studies).

## What would unblock it

- [ ] A relation-producing walk whose relations cost less than √(2q/c) each,
  measured against plain rho in the same code on q ≥ 2^24. Acceptance: paired
  95% interval of the cost ratio below 1 for some r ≥ 1 at every q.

This requires non-generic information. A collision count alone cannot meet
it, so any candidate must name which representation-dependent property it
uses.

## Next discriminating step

- **Action:** none queued under this record. The non-generic candidates
  (algebraic decomposition oracles) are tracked by the PKM presentation
  work: lead L1, `--tower-presentation rr|rrsub`.
- **Recheck trigger:** a proposed walk that uses a non-generic membership
  or decomposition test.

## Resolution and history

- **2026-12-02:** opened with the L3 measurement. Unresolved (the generic
  case is closed by the bound; this record exists so the lead is not
  re-run).
- **2026-12-03:** corrected after an independent validation
  (`research/relation_leads_20261202/README.md` §7):
  - 34 scalar multiplications are charged, not 16;
  - the known-step construction cost is disclosed and charged, with the
    prediction missed at small q;
  - the relations-used wording is fixed.

  The gate verdict is unchanged.
