# Decoder Transport Across Curve Models and a 2-Isogeny Class (`L10-DECODER-TRANSPORT-20261220`)

## Executive summary

We executed experiment **L10** to test whether transporting a fixed smooth set `S_3` and `256` target points per curve across Short Weierstrass (`sw_e0`), Montgomery (`mont_e0`), complete Twisted Edwards (`ed_e0`), and a three-curve non-backtracking Velu `2`-isogeny chain (`sw_e0 -> sw_e1 -> sw_e2`) cuts charged `m = 3` meet-in-the-middle (MITM) decomposition cost by `>= 2x` `[pcc:unverified]`. Across all four cofactor-`4r` curves over `p in {131071, 262147}` (`1,024` target instances, `5,120` arm decodes, `20,992` `S_3 x S_3` homomorphism checks), **both pre-registered predictions P1 and P2 hold and the falsifier did not fire** `[pcc:unverified]`:

- **P1 confirmed (exact group-op bijection invariance):** `group_ops(arm) / group_ops(sw_e0) = 1.000000` identically (`max_group_op_ratio_dev = 0.000000`) across all five arms on all four curves, with `0` decomposition parity mismatches (`hits` and `(i, j, k)` triples match `100%`) `[pcc:unverified]`.
- **P2 confirmed (constant-factor field-op bound):** Charged `weighted_fops = 10 muls + adds + 200 invs` ratios across all transported arms lie in `[1.009156, 1.413149]`, strictly inside the frozen `[0.55, 1.50]` band (`mont_e0`: `1.0092-1.0094`; `ed_e0`: `1.4011-1.4131`; `sw_e1`: `1.0283-1.0400`; `sw_e2`: `1.0567-1.0800`) `[pcc:unverified]`. No arm is cheaper than Short Weierstrass baseline; the `<= 0.50` (`>= 2.0x`) falsifier did not fire `[pcc:unverified]`.
- **Otto harness (`otto_lab`):** Registered question (`sha256:4b85e55e...`), hypothesis (`sha256:307c64b8...`), executed `96/96` seeded runs (`16` seeds x `6` arms including disjoint-seed negative control `aa`), judged `refuted` for the `>= 2x` reduction claim, and `otto audit` passed (`99` entries, chain intact, every decision re-derived) `[pcc:unverified]`.
- **Core Lean 4 (`lean/DecoderTransport.lean`):** Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only) formalizes the Montgomery-to-Short-Weierstrass birational map `(x, y) -> (x/B + A/(3B), y/B)` and its two-sided inverse over any commutative ring with invertible `3` and `B` `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before closing the benchmark record. This closes curve-model and `2`-isogeny transport of a fixed smooth set `S_3` as a `>= 2x` MITM decoder speedup route `[pcc:unverified]`.

![Charged m=3 MITM cost ratios across curve models and 2-isogeny chain](REPORT.svg)

## Experimental results (`results-summary.json`)

All measurements below are exact operation counts from the standalone zero-dependency Rust crate (`native/`, `#![forbid(unsafe_code)]`, elapsed `0.036 s`, `0` parity mismatches, `20,992` `S_3 x S_3` pair homomorphism checks) `[pcc:unverified]`.

### Headline cost ratios across all four curves

| Curve `(p, idx, A, r)` | `|S_3|` | Hits / 256 | `sw_e0` group ops | `mont_e0` fop ratio | `ed_e0` fop ratio | `sw_e1` fop ratio | `sw_e2` fop ratio | Max group-op dev |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `(131071, 0, 46, 32797)` | 64 | 199 | 8,206 | `1.009367` | `1.413149` | `1.040010` | `1.080020` | `0.000000` |
| `(131071, 1, 64, 32713)` | 64 | 190 | 8,739 | `1.009310` | `1.410596` | `1.037568` | `1.075137` | `0.000000` |
| `(262147, 0, 31, 65423)` | 80 | 177 | 12,173 | `1.009156` | `1.401105` | `1.028326` | `1.056651` | `0.000000` |
| `(262147, 1, 66, 65563)` | 80 | 191 | 11,203 | `1.009218` | `1.403563` | `1.030778` | `1.061555` | `0.000000` |

### Raw field-operation breakdown (curve 0 at each prime)

| Prime `p` | Arm | Group ops | `F_p` muls | `F_p` adds | `F_p` invs | Weighted fops | Group ratio | Fop ratio |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 131071 | `sw_e0` | 8,206 | 24,682 | 55,490 | 8,206 | 1,943,510 | `1.000000` | `1.000000` |
| 131071 | `mont_e0` | 8,206 | 24,746 | 73,054 | 8,206 | 1,961,714 | `1.000000` | `1.009367` |
| 131071 | `ed_e0` | 8,206 | 100,072 | 40,550 | 8,526 | 2,746,470 | `1.000000` | `1.413149` |
| 131071 | `sw_e1` | 8,206 | 25,962 | 56,450 | 8,526 | 2,021,270 | `1.000000` | `1.040010` |
| 131071 | `sw_e2` | 8,206 | 27,242 | 57,410 | 8,846 | 2,099,030 | `1.000000` | `1.080020` |
| 262147 | `sw_e0` | 12,173 | 36,596 | 82,125 | 12,172 | 2,882,485 | `1.000000` | `1.000000` |
| 262147 | `mont_e0` | 12,173 | 36,676 | 107,717 | 12,172 | 2,908,877 | `1.000000` | `1.009156` |
| 262147 | `ed_e0` | 12,173 | 147,756 | 59,305 | 12,509 | 4,038,665 | `1.000000` | `1.401105` |
| 262147 | `sw_e1` | 12,173 | 37,940 | 83,133 | 12,508 | 2,964,133 | `1.000000` | `1.028326` |
| 262147 | `sw_e2` | 12,173 | 39,284 | 84,141 | 12,844 | 3,045,781 | `1.000000` | `1.056651` |

Every curve bundle has three pairwise distinct `j`-invariants along its `2`-isogeny chain (`(114250, 13503, 9656)`, `(25167, 64761, 110343)`, `(66678, 148671, 253509)`, `(64750, 50447, 79216)`), and `gcd(2, r) = 1` guarantees exact group-isomorphism transport on the prime-order subgroup `G_r` `[pcc:unverified]`.

## Lean 4 formalization (`lean/DecoderTransport.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` and `lean DecoderTransport.lean` exit `0`, `0 sorry`, `#print axioms` reports only `[propext, Classical.choice, Quot.sound]`):

- `mont_to_sw_on_curve`: for any `Lean.Grind.CommRing R` with `3 · inv3 = 1` and `B · invB = 1`, if `B · y^2 = x^3 + A · x^2 + x`, then `(X, Y) = (x · invB + A · inv3 · invB, y · invB)` satisfies `Y^2 = X^3 + swA · X + swB` identically.
- `sw_to_mont_on_curve`: the inverse map `(X, Y) -> (B · X - A · inv3, B · Y)` maps every Short Weierstrass point back onto the Montgomery curve identically.
- `swToMont_montToSw`, `montToSw_swToMont`, `montToSw_neg`: exact two-sided inverse and negation equivariance.

## Controls and claim limits

- **Unit tests & lint:** `cargo test --release` passes `3/3` tests (including `100%` exhaustive pair homomorphism checks `phi(P + Q) == phi(P) + phi(Q)` on `F_107` for `W <-> M <-> E` and `E_0 -> E_1 -> E_2`, plus `p = 131071` MITM parity); `cargo clippy --all-targets -- -D warnings` passes with `0` warnings `[pcc:unverified]`.
- **Limits:** Public synthetic toy curves (`p in {131071, 262147}`, cofactor `4r`) with a fixed smooth set `S_3` transported by group isomorphism under affine addition with per-op inversion (2-way batch inversion for Twisted Edwards). No coordinate-input ECDLP solver is built; no `PCC-*` identifier is minted.
