# A1 — radix-vs-levels discriminator at |V| = 2^18 (reopen cell)

**Lead**: A1 / G3.3 (barrier map §6.1; `LEADS.md` §Tier A; `goals.json` G3.3 `blocked`)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `blocked` (hardware scale) — reopen path kept live by `CLOSURE.md` reopen item 4

## Claim (pre-registered upstream)

D is governed by bits (k-SUM), not tower levels: `D_radix3 >= D_radix2 + 1` at equal `|V|`.
The first matched cell held at |V| = 64/81 (D 6 vs 5, muladds 63.8M vs 65.1M, p = 1,073,089,
m = 2), so the prediction was confirmed, not falsified.

## Cheapest discriminating test

A radix-3 cell at **|V| = 2^18** with a memory-lean reducer: the point where the prediction
could actually falsify the k-SUM model. Falsifier: `D_radix3 = D_radix2` with multiply-adds
>= 2x lower at |V| = 2^18.

## Pre-registered falsifier

`D_radix3 = D_radix2` with muladds >= 2x lower at |V| = 2^18.

## Cost and hardware

The |V| = 2^6 cell cost 6.5e7 muladds; 2^18 is ~2^12x more work and the |V| = 256 cell was
already censored on the radix-2 arm. Not runnable on this box (91 GB RAM, 44 GB compute cap);
needs isolab/EKS or a memory-lean reducer first.

## Launch

1. Build the round-2 systems per `g3/PLAN.md` (this directory copies that plan):
   `exp build -- cargo build --release --lib` in the crypto crate.
2. Run the three-arm cell (radix 2 / radix 3 / mixed) at m = 2, |V| in {2^6, 2^12, 2^18}
   via `f4_radix` (`src/cryptanalysis/f4_fp_tower_radix.rs`) and report
   `solving_degree_max` and `muladds` per arm.
3. Apply the pre-registered decision.

## Artifacts and evidence

- `g3/PLAN.md` (copied into this directory) — API facts, arm definitions, task card.
- `mythos-run-rho/g3/` — first cell RESULT (out.json, raw.out).
- Evidence: `mythos-run-rho/CLOSURE.md` rows G3.1–G3.4; commit `crypto 89c7bb7c59`.
