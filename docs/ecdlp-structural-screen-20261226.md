# ECDLP structural screening: `crax ecc-safety` validated on the labeled corpus + ECCp-131

**Date:** 2026-12-26 · **Tier:** toy / reference · `[pcc:unverified]`
**Driver:** `research/ecdlp-structural-screen-20261226/` (`screen.py`, `reconcile.py`)
**Tool under test:** `crax ecc-safety` (`suite/src/ecc_safety.rs`, merged #3099)
**Evidence:** `screen_results.json`, `evidence.json`, `eccp131_screen.json`

## Purpose

Two questions, one screen:

1. **Does the merged `crax ecc-safety` screen actually classify curves
   correctly?** We answer it against ground truth, not by assertion: run it on
   the repository's own *labeled* elliptic-curve corpus
   (`challenges/elliptic/corpus.json`, 66 prime-field instances across
   anomalous / supersingular / MOV-smooth / j0 / j1728 / generic /
   isogeny-volcano families) and reconcile every verdict with independently
   recomputed textbook criteria.
2. **What is ECCp-131's structural profile**, and what — if anything — does it
   leave on the table for an attacker?

This is a *screening* report. It makes **no** claim about breaking any curve.

## What `ecc-safety` checks, and the one subtlety that matters

The screen runs nine structural checks plus an automorphism analysis. One
naming subtlety governs how the results must be read: the `non_supersingular`
check is implemented (`ecc_safety.rs::check_non_supersingular`) as the
**embedding-degree / MOV–Frey–Rück test** — it computes the smallest `k` with
`p^k ≡ 1 (mod n)` and fails when `k ≤ 6`. True supersingular curves (`k ≤ 2`)
are a *subset* of what it flags; an ordinary curve with small `k` is MOV-weak
too and is correctly caught by the same check. So the honest reference
criterion for that check is `k ≤ 6`, not "trace ≡ 0".

## Reference criteria (recomputed independently in `reconcile.py`)

Over `F_p`, `p > 3` (Silverman III; Waterhouse 1969; Menezes–Okamoto–Vanstone
1993):

| property | textbook criterion | recomputed as |
|:--|:--|:--|
| supersingular | `t ≡ 0 (mod p)` | `trace % p == 0` |
| anomalous (`#E = p`) | `t = 1` (since `#E = p + 1 − t`) | `trace == 1` |
| MOV / embedding exposure | `k = min k: p^k ≡ 1 (mod n)`, `k ≤ 6` | repeated squaring |

`reconcile.py` computes these from the corpus's stored `(p, trace, subgroup_order)`
and scores the tool's output against them.

## Result 1 — the tool classifies the labeled corpus correctly

63 of 66 prime-field instances screened; **3 are infra timeouts** (>25 s on the
767-/520-/383-bit curves — the embedding-degree search cost grows with curve
size; a timeout is not a result and is recorded as such, per AGENTS.md §5).

| check | agreement with independent ground truth |
|:--|:--|
| **anomalous** (`non_anomalous` vs `trace == 1`) | **63 / 63** |
| **MOV / embedding** (`non_supersingular` vs `k ≤ 6`) | **63 / 63** |

Per-family automorphism fold matches the j-invariant class exactly:

| family | n | fold reported | expected (Aut order) |
|:--|--:|:--|:--|
| generic, mov-smooth, supersingular, anomalous, ternary, twist-insecure | 33 | √2 | `j∉{0,1728}` → ±1 |
| j1728-ordinary | 7 | √4 (=2×) | `j=1728` → order 4 |
| j0-ordinary(+twist) | 13 | √6 (=2.45×) | `j=0` → order 6 |
| isogeny-volcano | 10 | √2/√4/√6 | j varies along the volcano |

**No false positives.** Eight *ordinary* curves (trace ≢ 0) are also flagged by
the embedding-degree check; each was confirmed to have `k ≤ 6` independently
(e.g. `pf-generic-b7`: `p=191, t=−25, k=3`; the `p∈{61,73}` volcano craters:
`k∈{1,4,6}`). These are genuine MOV weaknesses, not errors — the check is doing
exactly what it should, catching small-`k` curves the trace≡0 test alone would
miss. Full table in `evidence.json`.

Reproduce:

```bash
python3 research/ecdlp-structural-screen-20261226/screen.py      # runs crax per instance
python3 research/ecdlp-structural-screen-20261226/reconcile.py   # independent scoring
```

## Result 2 — ECCp-131 is structurally clean; the only lever is the √2 fold

Authoritative parameters from `ecc::certicom::prime_challenge("ECCp-131")`
(`suite/src/ecc/certicom.rs`). Full screen in `eccp131_screen.json`:

| structural check | verdict |
|:--|:--|
| `non_anomalous` (`#E ≠ p`) | **pass** |
| `non_supersingular` (embedding degree `k`) | **pass** — `k` far exceeds 6 |
| `non_singular` | **pass** |
| `generator_on_curve` | **pass** |
| `no_weil_descent` (prime field) | **pass** |
| automorphism | `j = 424712279079156405453899315082070930793`, generic → **fold √2** (1.414× rho) |

The only check that reports `fail` is `order_smoothness`, and it is **not a
structural finding**: with the tool's default 160-bit policy floor it states
only that the largest prime factor of the order is 131 bits (`< 160`) — i.e.
ECCp-131 is a 131-bit challenge. `effective_security` and `order_size` pass;
there is no Pohlig–Hellman handle beyond the curve's nominal size.

**Conclusion.** ECCp-131 has no anomalous, supersingular, MOV, Weil-descent or
smooth-order structure. The sole structural lever available to an attacker is
the order-2 negation automorphism `±P`, which yields the standard **√2 ≈ 1.414×**
Pollard-rho speedup and nothing more. After that, the only remaining avenue is
generic parallel collision search (distinguished-point rho) and the economics
of precomputation — which is the subject of the companion measurement in this
PR (`benchmarks/…-precompute-tmd-…`). There is no shortcut here; there is only
the √n floor and the cost of reaching it.

## Scope and limits

- **Toy / reference tier.** This validates the *screening tool* and documents a
  *known* curve's structure. It establishes no attack and no new fact about
  breaking ECCp-131.
- The 9-curve Certicom ECCp prime-field set (ECCp-79…ECCp-359) is **not**
  screened here: this repository carries only ECCp-131 in `ecc::certicom`; the
  remaining parameters live in the sibling split-primes dataset, out of this
  repository's authorized scope. The labeled `challenges/elliptic` corpus is a
  stronger validation target precisely because every instance carries a
  machine-checkable ground-truth label.
- Agreement is measured against *recomputed textbook criteria*, not against an
  independent point-counting oracle; the corpus's stored traces are taken as
  given and only reduced/combined, never re-derived by Schoof.
- 3 large curves timed out (infra, not results).
