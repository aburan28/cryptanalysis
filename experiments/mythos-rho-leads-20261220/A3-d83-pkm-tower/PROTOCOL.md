# A3 — D(8,3) at the PKM tower (CH-L1)

**Lead**: A3 / `CH-L1` / `LEAD-ICP-pkm-tower-algebraic-oracle`
(`LEADS.md` §A3; heatmap record verdict `blocked`)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `open`, decisive cells blocked on memory

## Claim

The solving degree D(8,3) of the PKM Kummer tower at m >= 8 decides whether the exponent
E ~ 0.43 (beats rho's 0.5) or E >= 0.65 (does not). The D table is 6,6,7,7 (m = 3, N = 9..18);
slope undecided.

## Cheapest discriminating test

The decisive cells (N = 21 and beyond) need 130-380 GB. **Coordination required**: another
session is already running PKM/N21 in `wt-cuberoot-goal3` — do not duplicate the N = 21 cell.
Cheapest first step on this box: finish the N = 18 cell under the 44 GB cap and confirm the
slope direction before committing EKS memory.

## Pre-registered falsifier

From `CH-L1`'s recorded disposition: "m <= 7 not viable; m = 8 inconclusive, leaning closure";
the cell either lands E < 0.5 with setup charged or confirms the closure lean.

## Cost and hardware

Decisive cells 130-380 GB (box: 91 GB, 44 GB cap). Blocked; needs isolab/EKS admission.

## Launch

1. Check `wt-cuberoot-goal3` state first (avoid N = 21 duplication).
2. N = 18 cell on this box under 44 GB; N >= 21 on EKS with a bench.record + admission.

## Artifacts and evidence

- Heatmap record `LEAD-ICP-pkm-tower-algebraic-oracle` (imported copy in `../imported/`).
- `mythos-run-rho/LEADS.md` §A3; `goals.json` G1.2 context.
