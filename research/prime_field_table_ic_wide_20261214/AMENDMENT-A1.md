# Amendment A1 (`PRIME-FIELD-TABLE-IC-WIDE-20261214`)

Written after run `r1` (`benchmarks/records/20261215T0416Z-prime-table-ic-wide-r1.json`, raw data `results-summary-r1-negation-rho.json`) and before any run of the replacement reference arm `[pcc:unverified]`. `PROTOCOL.json`, `SEEDS.json` and `PREDICTIONS.md` are unchanged.

## What run `r1` showed

The table solver recovered every instance of the twelve cells it ran. The matched rho arm of the protocol (`solve_rho_negation_coordinate_only`, an 8-step table with a negation map) stopped behaving like a square-root algorithm above `r` about `2^22`. Its walk steps over `sqrt(r)` were `1.3`-`3.0` for `r` up to `4.2e6`, then `4.9` (`1.7e7`), `25.7` (`6.7e7`), `23.2` (`2.7e8`), `63.5` (`1.1e9`), `105.6` (`4.3e9`), and the `k = 34` cell exhausted `64` restarts and was excluded. I read this as fruitless cycles of the negation map, which occur at a rate independent of `r` and so dominate once the walk is long, but I have not tested that explanation. Whatever the cause, this arm is not a valid reference for `r` above about `2^22`.

Consequence for `r1`: its rho slope over `k >= 22` (`1.078`) and the table-over-rho ratios of `1.3`, `2.0`, `0.9` and `0.7` at `k = 26..32` are artifacts of the reference arm and are not evidence that the table solver beats rho `[pcc:unverified]`. No crossover claim is made from them.

## Replacement reference arm

`solve_rho_plain_brent`: plain Pollard rho for `d` with `Q = dG`, a 20-partition additive Teske walk on `R = aG + bQ` (partition by abscissa), Brent cycle detection, random restarts. It has no negation map, so no fruitless two-cycles. A unit test checks that it recovers scalars at `p = 1031`, `65537` and `16777259` with walk steps below `6 sqrt(r)`. Run `r2` reruns the whole protocol with both rho arms recorded; the table arm and instances are unchanged (same seeds, same curves), so its numbers should reproduce `r1`.

## Amended predictions (frozen before `r2`)

- **A1 (reference validity):** plain rho's walk steps over `sqrt(r)` lie in `[1.0, 3.5]` at every cell, including `k = 34` `[pcc:unverified]`.
- **A2 (rho exponent):** plain rho's slope of total charged ops against `r` over all thirteen cells lies in `[0.47, 0.56]` `[pcc:unverified]`.
- **A3 (no crossover, widening gap):** the table solver costs more than plain rho at every cell, and its ratio at `k = 34` is at least `1.5x` the ratio at `k = 20` `[pcc:unverified]`.
- **A4 (elimination share at the top):** at the best `n` of the `k = 34` cell, elimination is between `5%` and `25%` of total ops (original P6) `[pcc:unverified]`.
- Original P1 (BSGS correct), P2 (all recovered) and P3 (table exponent over `k >= 22` in `[0.62, 0.85]`; `r1` measured `0.709`) stand; P3 is recomputed on `r2`. Original P4, P5 and P6 are superseded by A2, A3 and A4.

## Kill criteria (unchanged, restated)

A wrong scalar; a BSGS order disagreeing with a point count; the table solver beating plain rho at any cell (report the cell and repeat on independent seeds before any claim); the `r1` finding stays reported either way.
