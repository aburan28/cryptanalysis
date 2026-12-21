# Run report

- **Task:** Conductor `T-14030`; PR `#3050`.
- **Mythos:** `optimized-pdp-revision-mythos51-20261218`, succeeded/end_turn.
- **Review:** `PROTOCOL_REVIEW_V2.md` gives final **ACCEPT** after the T-count, operation-ledger, and natural-yield corrections.
- **Frozen design:** `PROTOCOL.md` (v2) and `SEEDS.json`.
- **Harness:** 15/15 lib tests pass (`MontFp` 1-limb and `MontFpN<L>` generic multi-limb CIOS for `L in {1,2,4}` including `p127_mersenne`, `secp256k1`, and `nist_p256` + 256-block `batch_inv`, dense `F_N` Gauss-Jordan + pivot-set certificate replay, matched same-target automorphism-aware Pollard rho for generic and `j=0`/`j=1728` CM curves, polynomial-structure C1/C2/C4/C5 evaluators, and bootstrap 95% CI + Holm-Bonferroni helpers).
- **Claims:** no verified benchmark, speedup, or security claim exists; all numbers below are component-only or toy-only and `[pcc:unverified]`.
- **Polynomial structure:** `POLYNOMIAL_STRUCTURE.md` is design-accepted; executable Rust evaluators for C1 (4-variable split Macaulay rank including auxiliary `X`), C2 (eliminant `E_1 | f`), C4 (pair-symmetric Gaudry invariants), and C5 (coset-sampled `f_bin = x^d - c`) now run across `b=10..20` `[pcc:unverified]`.
- **Diagnostic driver (`smoke-v1`):** 21/21 driver tests pass, including A1 ledger reconciliation, genuine inversion-free `A2-proj` pair setup with hoisted `2M+4E` per G-triple (`776M` vs `1216M` on non-coincident `n=12` target `[pcc:unverified]`), batched-inversion table equivalence (`78I -> 1I` pair setup, `12I -> 1I` target setup `[pcc:unverified]`), multi-limb Table 1 op verification, and end-to-end pilot verification. `run-diagnostic.jsonl` has 32 targets (16 natural and four of each planted class), byte-exact `A0`/`A1`/`A2-aff`/`A2-proj`/`A3` relations, and replay digest `00687ce4b74db9612ea0bae4868cbbee40018d7780fbd5a9b012a08d5204e454` `[pcc:unverified]`.
- **Multi-limb component micro-benchmarks (`bench-limbs`, `L in {2,4}`, `--release`, `suffix=1024`, 30 reps, component-only, no security extrapolation `[pcc:unverified]`):**

| Field | `L` | `A0` ns/triple | `A1` ns/triple | `A2-proj` ns/triple | `A2-aff` ns/triple | `A2-aff / A1` geom (95% CI) | `A2-proj / A1` geom (95% CI) |
|---|---:|---:|---:|---:|---:|---|---|
| `p127_mersenne` | 2 | 46.73 | 19.94 | 6.13 | 1.17 | 0.058 [0.056, 0.060] | 0.307 [0.302, 0.313] |
| `secp256k1` | 4 | 164.71 | 61.71 | 22.96 | 4.69 | 0.076 [0.075, 0.077] | 0.370 [0.363, 0.384] |
| `nist_p256` | 4 | 176.73 | 63.72 | 21.88 | 4.59 | 0.072 [0.071, 0.073] | 0.344 [0.336, 0.350] |

- **Growing-rung multi-replicate natural arbitrary-target ladder (`ladder`, `b=10..20`, `--release`, wall `6.38s`, peak RSS `14.6 MB`, all replicates verified `[pcc:unverified]`):** under one complete cold cost boundary (factor base including rejected candidates/Legendre/sqrts, pair + H-table setup, target generation, relation collection to rank `r=n`, LA + pivot replay, arbitrary coordinate-only target descent `Q=[d]G`, independent verification) vs matched same-target Pollard rho (`A4`), plus C1/C2/C4/C5 checks (all 6 rungs: C1 full row rank `10/10` at deg 5, C2 `E_1 | f`, C4 Gaudry byte-exact, C5 coset `d=12` yielded `5-10` points):

| Rung `b` | Reps | `n` | `A3 / A1` geom (95% CI) | `A3 / A2-aff` geom (95% CI) | Median `A3` cold (am100) | Median `A4` rho cold | `A3 / A4` geom (95% CI) |
|---:|---:|---:|---|---|---:|---:|---|
| 10 | 3 | 16 | 0.1339 [0.1238, 0.1427] | 0.4374 [0.4153, 0.4556] | 7,888 (489) | 12,148 | 0.66x [0.64, 0.68] |
| 12 | 3 | 20 | 0.0753 [0.0645, 0.0932] | 0.2648 [0.2344, 0.3129] | 19,698 (803) | 14,510 | 1.27x [0.90, 1.68] |
| 14 | 3 | 28 | 0.0423 [0.0389, 0.0451] | 0.1434 [0.1330, 0.1518] | 59,025 (2,784) | 18,386 | 2.89x [2.14, 3.52] |
| 16 | 3 | 40 | 0.0268 [0.0249, 0.0297] | 0.0837 [0.0783, 0.0923] | 166,810 (5,511) | 20,544 | 10.10x [6.49, 19.56] |
| 18 | 2 | 56 | 0.0164 [0.0160, 0.0168] | 0.0478 [0.0467, 0.0490] | 586,117 (8,867) | 28,902 | 16.98x [13.87, 20.80] |
| 20 | 2 | 76 | 0.0133 [0.0116, 0.0153] | 0.0366 [0.0319, 0.0419] | 4,865,362 (82,980) | 41,036 | 67.17x [38.06, 118.56] |

- **Evidence taxonomy & scope:** component micro-benchmarks (`L=2,4`) and toy-only end-to-end ladder (`b=10..20`) (`[pcc:unverified]`, no extrapolation). Holm-Bonferroni sign-test p-values across the 6 rungs are floored at `0.75` due to the small replicate count (`2-3` curves/rung; formal power requires the pre-registered `8`/`16` replicates). Within IC arms, `A3` batched cuts cold ops by `75.2x` vs `A1` and `27.3x` vs `A2-aff` at `b=20` `[pcc:unverified]`. Against matched same-target Pollard rho (`A4`), IC cold cost crosses above rho by `b=12` (`1.27x`) and reaches `67.17x` slower at `b=20` (even `K=100` amortized `A3` is `2.02x` slower than cold single-target rho at `b=20`), a clear toy-ladder scoped negative for IC vs rho `[pcc:unverified]`.
- **Remaining blockers:** AVX2/AVX-512 SIMD kernels, hardware cycle/perf_event benchmarks, full 8/16-replicate `b in {24..48}` ladder, Lean 4 proofs (`L1-L11`), and `holdout/v2` reveal remain `BLOCKED`.
