# Run report

- **Task:** Conductor `T-14030`; PR `#3050`.
- **Mythos:** `optimized-pdp-revision-mythos51-20261218`, succeeded/end_turn.
- **Review:** `PROTOCOL_REVIEW_V2.md` gives final **ACCEPT** after the T-count, operation-ledger, and natural-yield corrections.
- **Frozen design:** `PROTOCOL.md` (v2) and `SEEDS.json`.
- **Harness:** 16/16 lib tests pass (`MontFp` 1-limb and `MontFpN<L>` generic multi-limb CIOS for `L in {1,2,4}` including `p127_mersenne`, `secp256k1`, and `nist_p256` + 256-block `batch_inv` + 4-way interleaved `mul_4way`/`horner_eval_quartic_4way_mont`/`a2_proj_4way_mont`/`a2_aff_4way_mont`, dense `F_N` Gauss-Jordan + pivot-set certificate replay, matched same-target automorphism-aware Pollard rho for generic and `j=0`/`j=1728` CM curves, polynomial-structure C1/C2/C4/C5 evaluators, and bootstrap 95% CI + Holm-Bonferroni helpers).
- **Claims:** no verified benchmark, speedup, or security claim exists; all numbers below are component-only or toy-only and `[pcc:unverified]`.
- **Polynomial structure:** `POLYNOMIAL_STRUCTURE.md` is design-accepted; executable Rust evaluators for C1 (4-variable split Macaulay rank including auxiliary `X`), C2 (eliminant `E_1 | f`), C4 (pair-symmetric Gaudry invariants), and C5 (coset-sampled `f_bin = x^d - c`) run across `b=10..20` `[pcc:unverified]`.
- **Diagnostic driver (`smoke-v1`):** 21/21 driver tests pass (`37/37` total), including A1 ledger reconciliation, genuine inversion-free `A2-proj` pair setup with hoisted `2M+4E` per G-triple (`776M` vs `1216M` on non-coincident `n=12` target `[pcc:unverified]`), batched-inversion table equivalence (`78I -> 1I` pair setup, `12I -> 1I` target setup `[pcc:unverified]`), multi-limb scalar + 4-way Table 1 op verification, and end-to-end pilot verification. `run-diagnostic.jsonl` has 32 targets (16 natural and four of each planted class), byte-exact `A0`/`A1`/`A2-aff`/`A2-proj`/`A3` relations, and replay digest `a374bd1da8418e9d79ff826a24d7f0dbae769785b4446df6cd5d70d20adf79fd` `[pcc:unverified]`.
- **Multi-limb scalar vs 4-way interleaved component micro-benchmarks (`bench-limbs`, `L in {2,4}`, `--release`, `suffix=1024`, 30 reps, component-only, no security extrapolation `[pcc:unverified]`):**

| Field | `L` | `A0` ns | `A1` / `A1-4w` ns (`4w/1w` 95% CI) | `A2-proj` / `4w` ns (`4w/1w` 95% CI) | `A2-aff` / `4w` ns (`4w/1w` 95% CI) |
|---|---:|---:|---|---|---|
| `p127_mersenne` | 2 | 46.57 | 19.68 / 16.75 (0.851 [0.850, 0.853]) | 6.09 / 6.58 (1.081 [1.073, 1.087]) | 1.06 / 1.00 (0.946 [0.912, 0.982]) |
| `secp256k1` | 4 | 165.89 | 62.91 / 52.65 (0.838 [0.827, 0.844]) | 23.25 / 29.68 (1.277 [1.267, 1.289]) | 4.79 / 6.08 (1.279 [1.225, 1.336]) |
| `nist_p256` | 4 | 181.63 | 63.81 / 53.96 (0.845 [0.842, 0.850]) | 23.10 / 29.73 (1.287 [1.281, 1.293]) | 4.99 / 6.08 (1.223 [1.185, 1.268]) |

- **4-way interleaving outcome:** 4-way software interleaving speeds up serial-dependency `A1` Horner by `15-16%` across `L=2,4` and `A2-aff` by `5.4%` at `L=2`, whereas `A2-proj` (`L=2,4`) and `A2-aff` (`L=4`) regress (`1.08x-1.29x` slower) due to stack register-spilling without hardware SIMD — recorded honestly as a scoped negative for scalar 4-way unrolling on `A2-proj`/`L=4` `A2-aff` `[pcc:unverified]`.
- **Powered multi-replicate natural arbitrary-target ladder (`ladder`, `b=10..20`, 44 total solves: `8` reps/rung for `b=10..18` and `4` reps for `b=20`, `--release`, CPU `19.19s`, wall `55.01s`, peak RSS `16.5 MB`, all 44 replicates verified `[pcc:unverified]`):** under one complete cold cost boundary vs matched same-target Pollard rho (`A4`), plus C1/C2/C4/C5 checks (all 6 rungs: C1 full row rank `10/10` at deg 5, C2 `E_1 | f`, C4 Gaudry byte-exact, C5 coset `d=12` yielded `5-10` points):

| Rung `b` | Reps | `n` | `A3 / A1` geom (95% CI, Holm `p`) | `A3 / A2-aff` geom (95% CI) | Median `A3` cold (`am10` / `am100`) | Median `A4` rho cold | `A3 / A4` geom (95% CI, Holm `p` for `>1`) |
|---:|---:|---:|---|---|---:|---:|---|
| 10 | 8 | 16 | 0.1359 [0.1264, 0.1440] (`p=0.0234`) | 0.4412 [0.4201, 0.4585] | 8,111 (1,193 / 492) | 12,148 | 0.70x [0.65, 0.78] (`p=1.000`) |
| 12 | 8 | 20 | 0.0717 [0.0664, 0.0788] (`p=0.0234`) | 0.2551 [0.2399, 0.2743] | 20,191 (2,763 / 847) | 15,040 | 1.36x [1.16, 1.60] (`p=0.105`) |
| 14 | 8 | 28 | 0.0418 [0.0396, 0.0447] (`p=0.0234`) | 0.1418 [0.1350, 0.1506] | 49,062 (5,983 / 1,379) | 18,386 | 2.33x [1.85, 2.90] (`p=0.0234`) |
| 16 | 8 | 40 | 0.0262 [0.0250, 0.0275] (`p=0.0234`) | 0.0821 [0.0784, 0.0860] | 169,229 (18,792 / 3,839) | 21,308 | 8.32x [6.47, 11.16] (`p=0.0234`) |
| 18 | 8 | 56 | 0.0168 [0.0163, 0.0176] (`p=0.0234`) | 0.0491 [0.0476, 0.0512] | 586,117 (61,345 / 8,867) | 28,178 | 21.23x [18.08, 24.93] (`p=0.0234`) |
| 20 | 4 | 76 | 0.0135 [0.0122, 0.0148] (`p=0.0625`) | 0.0371 [0.0336, 0.0406] | 2,559,618 (261,081 / 31,573) | 41,036 | 54.49x [29.79, 99.68] (`p=0.125`) |

- **Evidence taxonomy & scope:** component micro-benchmarks (`L=2,4`) and toy-only powered end-to-end ladder (`b=10..20`) (`[pcc:unverified]`, no extrapolation). Within IC arms, `A3` batched beats `A1` with Holm-adjusted `p=0.0234 < 0.05` on all five 8-replicate rungs (`b=10..18`) and reaches `74.1x` lower cold ops at `b=20` (`27.0x` vs `A2-aff`) `[pcc:unverified]`. Against matched same-target Pollard rho (`A4`), IC cold cost is significantly slower with Holm-adjusted `p=0.0234 < 0.05` across `b=14, 16, 18` (`2.33x -> 8.32x -> 21.23x`) and reaches `54.49x` slower at `b=20`: a powered toy-ladder scoped negative for IC vs rho `[pcc:unverified]`.
- **Remaining blockers:** hardware SIMD (NEON/AVX2/AVX-512 IFMA) kernels, hardware cycle/perf_event benchmarks, full 8/16-replicate `b in {24..48}` ladder, Lean 4 proofs (`L1-L11`), and `holdout/v2` reveal remain `BLOCKED`.
