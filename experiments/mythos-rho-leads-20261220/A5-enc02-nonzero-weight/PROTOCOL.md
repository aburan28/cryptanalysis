# A5 — ENC-0.2 non-degenerate tower pushed to w > 0

**Lead**: A5 / `ENC-0.2` (`LEADS.md` §A5; heatmap record `open`)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `open`

## Claim

V = x(R' + <Q>) via a Vélu 2-isogeny chain is the only tower non-degenerate at infinity and
defined for every prime (P-192 shape). Measured: 29-94x rho at w = 0 for priced 20-24-bit arms.

## Cheapest discriminating test

Push **one** cell to w > 0 (non-zero DP weight) and see whether the ratio moves under 1.0.

## Pre-registered falsifier

The gap is invariant: the ratio stays > 1.0 at w > 0, falsifying the hope that weights close
the 29-94x gap.

## Cost and hardware

One cell at the existing priced sizes (20-24-bit arms); cheap relative to A3/A4.

## Launch

Reuse the ENC-0.2 tower machinery from the crypto crate (`p192_isogeny_tower` artifact
format, `two_sylow_search::{build_tower, tower_eval}`); run one cell with weights on.

## Artifacts and evidence

- `mythos-run-rho/LEADS.md` §A5; heatmap record `ENC-0.2` (imported copy in `../imported/`).
- B5 result file documents the ENC-0.2 membership construction needed for matched arms.
