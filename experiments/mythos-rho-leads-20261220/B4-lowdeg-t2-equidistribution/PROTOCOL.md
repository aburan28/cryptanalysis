# B4 — low-degree query bound: extend H1' to t >= 2 joint equidistribution

**Lead**: B4 / `LEAD-EXO-low-degree-query-lower-bound` (`LEADS.md` §B4; heatmap record `open`)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `open_next_step` (desk attempt complete 2026-12-13, negative resolution, gap named)

## Claim

A lower bound for algorithms restricted to low-degree algebraic queries would convert the
program's empirical negatives into a theorem. Desk result: the DL-charged bound is false at
c = 1 (test `x_1...x_s`: up to 2s zeros vs charge s+1) and trivial at c ~ N; only local-work
charging captures the full-rank attack, and that is blocked on t >= 2 joint equidistribution
(Kohel-Shparlinski covers t = 1 only).

## Cheapest discriminating test

Extend H1' to t >= 2 joint equidistribution. Optional exact-rank test (full rank at
t ~ N^{1/D}, D >= 3) needs the LOWDEG-RANK instrument recovered from the vault (KEY, G4.2)
or restated as a fresh protocol.

## Pre-registered falsifier

If H1' does not extend to t >= 2, the in-scope coordinate-statistic census stays empirical
and the lead closes negative as a theorem-shaped lead; record the obstruction.

## Cost and hardware

Desk work; the optional instrument test needs the vault KEY (see G4.2 experiment).

## Launch

1. Desk: attempt the t >= 2 extension; cite Kohel-Shparlinski coverage precisely.
2. If the instrument is needed: coordinate with the G4.2 atlas-sweep experiment for KEY access.

## Artifacts and evidence

- `crypto:research/b4_low_degree_query_bound_20261213/README.md` (PR crypto#8098, conductor
  T-677); vault-encrypted atlas record recovered via KB.
