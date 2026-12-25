# A4 — ENC-0.1 fall-degree slope at t ~ 45 (G1.2 + G1.3)

**Lead**: A4 / G1 / `ENC-0.1` (`LEADS.md` §A4; `goals.json` G1; heatmap record `open`)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `blocked` (decisive cell 130-380 GB; box 91 GB, 44 GB cap)

## Claim

The solving-degree slope stays at ~0.125/bit, above the 0.017-0.066 band, so the
Kummer-coset family cannot reach rho parity. Recorded staircase (m = 2, t = 1..11):
D = 3,4,4,4,4,5,5,5,5,6,6 -> 0.2636 deg/level (SE 0.030); band needs the same three
increments over ~45 levels (0.066) or ~176 (0.017); observed max run without increment = 4.

## Cheapest discriminating test

G1.2: obtain the decisive t~45 cell on isolab/EKS (130-380 GB).
G1.3: alternatively, a memory-lean elimination computing D at t~45 under 44 GB.
Falsifier for G1.3 as stated: no such reduction exists in the reviewed literature.

## Pre-registered falsifier

A measured D table out to t~45 whose run lengths reach ~15, giving slope <= 0.066.

## Cost and hardware

130-380 GB per cell. Blocked on this box.

## Launch

1. Re-run the statistical bound first (free): `python3 a4_slope.py` (copied here).
2. G1.2: EKS admission with a bench.record; G1.3: literature review + prototype under 44 GB.

## Artifacts and evidence

- `a4_slope.py` (copied from `mythos-run-rho/`).
- Evidence: TRANCHE-A §A4 [derived]; `goals.json` G1.1 `done` (artifact `a4_slope.py`).
