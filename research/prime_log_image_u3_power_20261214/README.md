# Minimum detectable quadratic-phase correlation of the Gowers-`U^3` panel (power study for #2796)

Status: in progress. The draft PR (isogeny-labs/cryptanalysis#2829) was opened as the task's first step
(owner rule, 2026-11-16). Conductor task `T-739`.

## Question
What quadratic-phase correlation can the `U^3` instrument detect as a function of group order and density, and does the
closure in PR isogeny-labs/cryptanalysis#2796 hold above that threshold?

This is the named "Next discriminating test" of #2796's own `REPORT.md`:

> A power study: plant quadratic-phase structure at graded strength in `|B| ~ p^0.5` and find the smallest planted
> strength at which `U^3` fires at `N <= 8200`; only then would larger `N` (FFT is `O(N^2 log N)`) change the closure.
> Not done here.

#2796 decided `negative-for-this-protocol` for ordinary x-interval, Kummer, Dickson and split-graph factor-base log
images, but its own `U^3` positive control fired in only 7 of 15 ordinary cells (none at `p = 1279`), so the reach of that
closure was left unmeasured. This study measures the reach.

## Mechanism
`A = log_G(V) subset Z/N` is scored by `U3 = ||1_A - alpha||_{U^3}^8` against a size-matched random negation-closed null.
Quadratic-phase structure is graded with a dial `theta` that mixes `theta` of the set from the quadratic Bohr set
`{k : 17 k^2 mod N smallest}` with `1 - theta` uniform; `theta = 1` reproduces #2796's `PLANTED_quadBohr` exactly.
The effect size is the quadratic-phase correlation
`Gamma_a(A) = |sum_x (1_A - alpha)(x) e(a x^2 / N)| / |A|`, reported at the planted frequency (`Gamma_17`) and maximised
over frequencies (`Gamma*`). The deliverable is the firing rate of #2796's own `z >= +3` rule as a function of `Gamma`,
per group order and density, and the placement of #2796's real bases on the same axis.

## Instrument provenance (why the power transfers)
`native/u3-power/src/{stats,ec,families,sha256}.rs` are copied **verbatim** from #2796's crate
(`research/prime_log_image_u3_ex_20261213/native/log-image-u3-ex/src/`); see `SHA256SUMS`. The statistic is therefore not
re-implemented, and `parity.csv` recomputes every deterministic row of #2796's committed `cells.csv`
(`ref-2796-cells.csv`) as a gate before any power number is interpreted. New code is only `phase.rs` and `main.rs`.

## Frozen protocol
`PROTOCOL.md` (frozen 2026-12-14 before any measurement) and `SEEDS.json` (root written first).

## Standing
Public synthetic toy instances only (`N <= 8219`). Every number in this directory is an unverified assertion tagged
`[pcc:unverified]` until a signed verdict exists. No `PCC-*` id is minted: no coordinate-input evaluator
`f(E, G, x(Q), y(Q))` is built here, so by the `AGENTS.md` Coordinate-Input Gate this study is entitled to zero. No
sub-rho, ECDLP-advance or NIST-size claim is made or implied; the gap to Pollard rho is not measured and is unknown,
never zero.

## Layout
| path | what |
|---|---|
| `PROTOCOL.md`, `SEEDS.json` | frozen before measurement |
| `ref-2796-cells.csv` | #2796's committed per-cell observations, the parity reference |
| `native/u3-power/` | the crate (copied instrument + `phase.rs` + `main.rs`) |
| `lean/QuadPhaseDilation.lean` | generator-independence of `Gamma*`: the histogram dilation identity |
| `parity.csv` | the parity gate's row-by-row result |
| `power-summary.csv`, `thresholds.csv` | firing rate per (cell, dial, theta); threshold brackets |
| `locate.csv` | where #2796's real bases sit on the `Gamma` axis |
| `REPORT.md` | question, inputs and hashes, results with failures, checks, costs, limits, decision |
