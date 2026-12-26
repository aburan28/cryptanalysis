# Stage B report, run 2: the growth regime via the modular + CRT solver

Study `zhang-stage-b-dens`, run 2026-12-17, companion to run 1
(`REPORT.md`, the exact-solver baseline on nine small cells). Instrument
`suite/src/cryptanalysis/zhang_table_crt.rs` (modular + CRT +
continued-fraction rational reconstruction) with the runner
`suite/examples/zhang_table_crt.rs`; the exact solver of run 1 covers the
underdetermined `h=1` cells as a fallback. Raw data `crt-results.jsonl`
(13 lines), bench record `20261217T*-zhang-stage-b-crt`, entry
`benchmarks/20261217-zhang-stage-b-crt/`. Everything below is
`[pcc:unverified]`: one session, one host, no independent validator yet.

## Why a second solver

Run 1's exact solver reduces every intermediate with `num-rational`, so a
GCD of ~2000-bit numbers runs on every operation: the `(8, 2, 65)` cell
took hours. The growth regime — the sizes where a `D*` constant would
show — was out of reach. Run 2 solves the same Lemma 6.1 system by three
fast stages: u64 Gaussian elimination modulo ~60-290 distinct 61-bit
primes, CRT into one residue per weight, and continued-fraction
rational reconstruction with the Hadamard determinant bound. Every
solution is re-checked against the identity on every orbit-multiset row
with exact integer arithmetic, the same control as run 1.

## Result: the denominators grow

All 13 cells verify. The common-denominator bits of the Lemma 6.1
weights, by `(A, h, B)`:

| A | h | B | H_min | den bits | solver | wall |
|---|---|---|---|---|---|---|
| 2 | 1 | 5   | 1   | 1  | modular-crt   | <0.01s |
| 4 | 1 | 17  | 5   | 1  | exact-fallback | <0.01s |
| 6 | 1 | 37  | 13  | 1  | exact-fallback | <0.01s |
| 8 | 1 | 65  | 29  | 1  | exact-fallback | <0.01s |
| 2 | 2 | 5   | 2   | 1  | modular-crt   | <0.01s |
| 4 | 2 | 17  | 10  | 1  | modular-crt   | <0.01s |
| 6 | 2 | 37  | 40  | 3  | modular-crt   | 0.01s |
| 8 | 2 | 65  | 98  | 7  | modular-crt   | 0.05s |
| 10 | 2 | 101 | 248 | 24 | modular-crt | 1.6s |
| 12 | 2 | 145 | 466 | 64 | modular-crt | 24s |
| 2 | 3 | 5   | 3   | 1  | modular-crt   | <0.01s |
| 4 | 3 | 17  | 31  | 6  | modular-crt   | 0.01s |
| 6 | 3 | 37  | 163 | 22 | modular-crt   | 0.6s |

- **The `h=1` weights are integers** (denominator 1) on every measured
  cell, confirming run 1.
- **At `h=2` the denominator grows with `B`**: 1, 1, 3, 7, 24, 64 bits
  as `B` runs 5, 17, 37, 65, 101, 145. The growth is faster than linear
  in `B` and well above the run-1 small cells, though far below the
  Hadamard bound on the determinant (which is loose).
- **At `h=3`** the same picture: 1, 6, 22 bits as `B` runs 5, 17, 37.
- **Cross-validation**: the exact solver of run 1, re-run on the two
  cells it can reach after the row-selection fix, agrees with the modular
  solver exactly — `(8, 2, 65)`: den 7 in 0.43s; `(10, 2, 101)`: den 24
  in 19.8s. Two independent implementations, same denominators.

## Scope and limits

- The modular solver needs a square subsystem (`n = H_min + 1`
  independent rows); the underdetermined `h=1` cells have fewer orbit
  rows than unknowns and fall back to the exact solver's particular
  solution. Their answer (integer weights) is the run-1 one.
- `MAX_SUBSYSTEM = 700` caps the attempt: `(A, h) = (14, 2)` and beyond
  are out of scope here, not attempted. The growth trend at `B <= 145`
  is measured; extrapolation beyond it is not.
- The denominators measured are those of the particular solution the
  reconstruction returns (free variables zero in the fallback, the
  subsystem solution otherwise); a different solution of the same system
  can have a different denominator, but the verified common denominator
  is what the identity charges.

## What this does and does not license

Licensed: on the thirteen measured cells, the Lemma 6.1 table-weight
denominators are exact, verify on every row, grow with `B` at `h >= 2`
(up to 64 bits at `B = 145`), and are integers at `h = 1`; the modular
and exact solvers agree where both run. Not licensed: the full `D*` of
the cost model (the table is one component), any exponent beyond the
measured `B <= 145`, the net-side / interpolation / Gaussian-sum
components of `D*`, and any curve or ECDLP run. The assessment's cost
table stands.