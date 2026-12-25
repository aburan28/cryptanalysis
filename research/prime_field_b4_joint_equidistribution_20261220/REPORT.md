# Adaptive Joint Equidistribution for the B4 Low-Degree-Query Remainder (`B4-GAP-20261220`)

## Executive summary

We tested whether Kohel–Shparlinski square-root cancellation extends from `t = 1` to `t = 2` and `t = 3` adaptively chosen linear-combination tuples `T_j(k) = (a_j + b_j k) G` on ordinary prime-order elliptic curves `E: y^2 = x^3 + 3x + b` at `p in {1009, 4099, 16411}` (`2` curves per prime, `16` seeded tuples per arm per curve, `64` non-zero joint frequencies per `t`) `[pcc:unverified]`. Across all five non-degenerate tuple families — random `t = 2`, adaptive doubling/shifted `t = 2`, adaptive constant-shift `t = 2`, random `t = 3`, and adaptive multi-step `t = 3` — **square-root cancellation holds with zero exceptions** (`P1 = true`, `P2 = true`, **falsifier did not fire**; runtime `1.970 s`) `[pcc:unverified]`.

- **Bounded normalized character sums (`P1` confirmed):** Across all `6` curves and all `5` non-degenerate arms (`480` tuples, `30,720` joint character sums), `sqrt(r) * max |S|` remains bounded in `[2.825, 3.258]`, well below the pre-registered `6.0` ceiling `[pcc:unverified]`. Every OLS log-log decay slope in `r` sits tightly around `0.500`, ranging from `0.4911` (`adaptive_t3`) to `0.5084` (`random_t3`), inside `[0.42, 0.58]` with A/A curve-replicate slope gaps `<= 0.020` `[pcc:unverified]`.
- **`t = 2` box-discrepancy equidistribution (`P1` confirmed):** On the `8 x 8` grid over `[0, p)^2`, all three non-degenerate `t = 2` arms achieve normalized discrepancy `sqrt(r) * D_box <= 0.485` (ceiling `2.0`) and diagonal-box mass fraction `diag_frac in [0.1227, 0.1307]` (uniform expectation `0.1250`) `[pcc:unverified]`.
- **Degenerate positive controls (`P2` confirmed):** Setting `(a_2, b_2) = -(a_1, b_1)` (Arm C, `t = 2`) and `x(T_1) = x(T_2) = x(T_3)` (Arm F, `t = 3`) yields exact `max |S| = 1.000000` (`sqrt(r) * max |S| = 128.8526` at `r = 16603`, decay slope `0.0000`), and Arm C concentrates `diag_frac = 1.000000` on the diagonal (`D_box = 0.1122..0.1257`), confirming instrument power `[pcc:unverified]`.
- **Otto harness verification:** `otto_lab/` records the question, preregistered hypothesis (`af2dd7079bec`), `56/56` completed runs across all arms and the disjoint-seed A/A control, and decision `supported`; `otto audit` passes with `59` intact hash-chained entries `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before closing the benchmark record. No non-degenerate counterexample tuple family was found; numerical evidence supports extending Kohel–Shparlinski equidistribution to `t = 2, 3` adaptive tuples while a general theoretical proof remains open.

![B4-GAP joint character-sum decay and normalized bounds across all arms](REPORT.svg)

## Selected ordinary prime-order curves

| `p` | Curve 0 (`b`, `r`, `G`) | Curve 1 A/A (`b`, `r`, `G`) |
|---:|---|---|
| `1009` | `b = 29`, `r = 1021`, `G = (0, 188)` | `b = 33`, `r = 1039`, `G = (1, 365)` |
| `4099` | `b = 11`, `r = 4027`, `G = (0, 930)` | `b = 33`, `r = 4091`, `G = (2, 1266)` |
| `16411` | `b = 46`, `r = 16603`, `G = (0, 5113)` | `b = 69`, `r = 16231`, `G = (0, 2616)` |

All six curves satisfy `y^2 = x^3 + 3x + b`, `r` prime, `r != p`, `j != 0, 1728`, and `r * G = O` `[pcc:unverified]`.

## Headline arm summary

| Arm | `t` | Global `max |S|` | `max sqrt(r) |S|` | Decay slope (C0 / C1 / Mean) | A/A gap | `max sqrt(r) D_box` | `diag_frac` range | Verdict |
|---|---:|---:|---:|---|---:|---:|---|---|
| `random_t2` | 2 | `0.0917` | `3.2585` | `0.4913 / 0.5112 / 0.5012` | `0.0200` | `0.4619` | `0.1242–0.1267` | P1 pass |
| `adaptive_doubling_t2` | 2 | `0.0806` | `3.0505` | `0.4978 / 0.4985 / 0.4982` | `0.0007` | `0.4308` | `0.1235–0.1307` | P1 pass |
| `adaptive_shifted_t2` | 2 | `0.0924` | `3.1409` | `0.5104 / 0.4940 / 0.5022` | `0.0164` | `0.4849` | `0.1227–0.1258` | P1 pass |
| `degenerate_t2` (control) | 2 | `1.0000` | `128.8526` | `0.0000 / 0.0000 / 0.0000` | `0.0000` | `14.4641` | `1.0000–1.0000` | P2 pass |
| `random_t3` | 3 | `0.0852` | `2.8254` | `0.4986 / 0.5182 / 0.5084` | `0.0196` | — | — | P1 pass |
| `adaptive_t3` | 3 | `0.0836` | `2.8621` | `0.4998 / 0.4824 / 0.4911` | `0.0174` | — | — | P1 pass |
| `degenerate_t3` (control) | 3 | `1.0000` | `128.8526` | `0.0000 / 0.0000 / 0.0000` | `0.0000` | — | — | P2 pass |

All values are exact outputs from `results-summary.json` `[pcc:unverified]`.

### Per-prime detail (primary curve 0)

| Arm | `p = 1009` (`r = 1021`) `max |S|` (`sqrt(r) |S|`) | `p = 4099` (`r = 4027`) `max |S|` (`sqrt(r) |S|`) | `p = 16411` (`r = 16603`) `max |S|` (`sqrt(r) |S|`) | `D_box` at `p = 16411` |
|---|---|---|---|---:|
| `random_t2` | `0.0799` (`2.553`) | `0.0513` (`3.258`) | `0.0201` (`2.591`) | `0.003048` |
| `adaptive_doubling_t2` | `0.0773` (`2.469`) | `0.0421` (`2.670`) | `0.0204` (`2.630`) | `0.002916` |
| `adaptive_shifted_t2` | `0.0924` (`2.952`) | `0.0495` (`3.141`) | `0.0222` (`2.857`) | `0.003763` |
| `degenerate_t2` | `1.0000` (`31.953`) | `1.0000` (`63.459`) | `1.0000` (`128.853`) | `0.112189` |
| `random_t3` | `0.0784` (`2.505`) | `0.0426` (`2.704`) | `0.0219` (`2.825`) | — |
| `adaptive_t3` | `0.0796` (`2.543`) | `0.0397` (`2.516`) | `0.0201` (`2.587`) | — |
| `degenerate_t3` | `1.0000` (`31.953`) | `1.0000` (`63.459`) | `1.0000` (`128.853`) | — |

All entries are empirical measurements on toy prime-order curves `[pcc:unverified]`.

## Structural interpretation and claim limits

- **Why adaptive doubling/shifted tuples cancel:** On `E(F_p)`, `x(2P)` is a degree-`4` rational function of `x(P)` and `x(P + C)` (`C != O`) has poles at `-C != O` distinct from `x(P)`. Consequently, for any non-degenerate tuple `(T_1(k), ..., T_t(k))` with pairwise distinct non-negated affine maps `(a_j, b_j) != +-(a_i, b_i)` and any non-zero `(h_1, ..., h_t) in (F_p^*)^t`, the combined phase function `sum_j h_j x(T_j(k))` is a non-constant rational function on `E`, placing the complete sum in the Bombieri–Weil / Kohel–Shparlinski `O(deg / sqrt(r))` regime `[pcc:unverified]`.
- **Verification & hygiene:** Standalone zero-dependency Rust crate `native/` (`#![forbid(unsafe_code)]`) passes `4/4` release unit tests (including `< 1e-12` naive-trig cross-check) and `cargo clippy --all-targets -- -D warnings` with `0` warnings `[pcc:unverified]`.
- **Limits:** Measurements cover synthetic toy primes `p <= 16411` and `64` sampled frequencies per `t` for fixed-degree adaptive schedules (`b_2 in {b_1, 2 b_1}`, `b_3 in {2 b_1, 3 b_1}`). They do not constitute a formal proof for arbitrary adaptive schedules of unbounded degree, nor do they construct an ECDLP solver or mint a `PCC-*` claim.
