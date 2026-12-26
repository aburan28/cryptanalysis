# Prefix-budgeted multi-base 2LP walks

Status: original panel and frozen confirmatory extension complete; `[pcc:unverified]`.
Stacked PR #3565. Implementation `a9f0da5c22e08937c64cf25f984f5835a178fa47`;
extension protocol `a24c12417b428033957b0d4c4ffe14837ecd7c10`.

## Decision

B8 improved aggregate operation count on the original 12–18-bit toy panel, but that gain
failed the frozen 20–26-bit confirmatory extension. B8 required 16.3% more aggregate complete
work than D0 on the extension and was slower in 9/12 cells. B4 did not improve aggregate work
over D0. No strict-subquadratic, asymptotic, wall-time, or sub-rho algorithm is established.
`[pcc:unverified]`

## Mechanism and controls

B4/B8 take base steps every second total step only until budgets 4/8, then continue the original
G/Q walk with fixed tracked coefficients and base-selection stream. No restart or reset occurs.
The exact identities are `total=natural+base`, `base=min(total//2,budget)`, and
`max_extra_terms<=budget`. Relation witnesses and target recovery use the reviewed multi-base
algebra, producer replay, independent residual_walk replay, and rank B+1 admission.

- Focused library tests **10/10**, example tests **5/5**, analysis guards **3/3**.
- Budget controls verify exact exhaustion, point replay, width bounds, and coefficient/stream freeze.
- D0 reproduces all 12 pinned corrected dense cells with zero mismatches.
- Original smoke: 9 cells/18 clean repeats and 9 independent CLI replays passed.
`[pcc:unverified]`

## Original 12–18-bit panel

All **36 cells and 72 invocations** completed cleanly; every arm admitted 12/12 at rank B+1.
All repeat pairs matched. Independent audit found no discrepancies and freshly replayed
**3,167 relations, 4,927 partials, 11,222 extra terms, and 36 targets**, with all 144 work and
36 schedule identities exact. `[pcc:unverified]`

| arm | exponent | partials/independent | work/independent | aggregate work | max width |
|---|---:|---:|---:|---:|---:|
| D0 | 2.1503584643653433 | 4.556354916067146 | 24,967.800959232613 | 10,411,573 | 0 |
| B4 | 2.092484396862696 | 4.011990407673861 | 26,008.99520383693 | 10,845,751 | 4 |
| B8 | 1.8647089420343108 | 3.2470023980815346 | 21,237.187050359713 | 8,855,907 | 8 |

| comparison | median | lower/higher/ties | range | sign p |
|---|---:|---:|---:|---:|
| B4/D0 | 1.0543215845143101 | 5/7/0 | 0.5300471997252117..2.813662861730722 | 0.7744140625 |
| B8/D0 | 0.9963830797040585 | 6/6/0 | 0.531377299971367..2.1103554102762883 | 1.0 |
| B4/M2 | 0.8969893025986231 | 7/4/1 | 0.5410947184494944..1.6422024568733553 | 0.548828125 |
| B8/M2 | 0.957297360333959 | 6/2/4 | 0.4854641366339964..1.160391288298265 | 0.2890625 |

B8's original aggregate B8/D0 ratio was **0.8505830002824741**, a 14.94% toy reduction,
but its paired median was near one with a 6/6 split. Its finite 12-cell OLS screen below 2 was
not an asymptotic result. `[pcc:unverified]`

## Frozen 20–26-bit confirmation

B8 alone was selected after the original outcomes. D0/B8 then ran at 20/22/24/26 bits with the
same three seeds and unchanged budget 8, adding exactly **24 cells and 48 invocations**. All 24
were admitted; no cell was selected or rerun. Independent audit found no discrepancies and freshly
replayed **20,608 relations, 29,249 partials, 107,224 extra terms, and 24 targets**, with all 96
work and 24 width/schedule identities exact. `[pcc:unverified]`

| fit | D0 exponent | B8 exponent | samples/distinct B per arm |
|---|---:|---:|---:|
| Extension only | 1.754451679802513 | 1.7604029289223388 | 12/11 |
| Original + extension | 1.950166937950993 | 1.9796318546053984 | 24/20 |

Extension B8/D0 paired median **1.2487026895765245**, range
**0.5758795800151807–1.403654317759438**, candidate lower/higher **3/9**, sign p=**0.14599609375**.
Aggregate D0 work **288,441,949**, B8 work **335,475,946**, ratio **1.1630622631800343**;
`confirmatory_improvement=false`. `[pcc:unverified]`

Across all original+extension rows, aggregate B8/D0 is
`344331853/298853522 = 1.1521759914209744`. Both combined finite OLS screens are below 2,
but D0's exponent is lower than B8's. These 24-sample toy fits establish neither an asymptotic
subquadratic algorithm nor a sub-rho result.

## Evidence and reproduction

Full local and remote readback passed all **288 original+extension files and 91,060,482 bytes**.

Original raw prefix:
`gs://clyde-frog/artifacts/budgeted-multibase-walk-20261226/final-20261226T022005Z/`.
`ARTIFACTS.json` binds **188 files and 8,488,488 bytes**. Original results SHA-256
`b0d1c45a30bc2db579fe5b9e1ea28247ab789854749f25f14ab12d22db510391`; rows SHA-256
`1aaa8c1ffdb6882e38a2786ca9c858fbcecf0eb605000aaf5e849a63958ce13d`.

Extension raw prefix:
`gs://clyde-frog/artifacts/budgeted-multibase-walk-20261226/extension-20261226T022719Z/`.
`ARTIFACTS-EXTENSION.json` binds **100 files and 82,571,994 bytes**. Extension results SHA-256
`38e3ff989c77caca2c0386494e4ff25291385eabc0b359a53706bbb485c3c59e`; rows SHA-256
`06d1855ab0fc8cd195d5954e9f1e328a09f3c93b66f54145fd4823255def2a3f`.

Binary SHA-256 `6661f0396c9f6c71352a5bb04908b82f6453db9ceb872ebd923fe0aefcdefa18`;
protocol SHA-256 `722330fdfc8d48db7d967fb5bad1662695a4eb79a00a1eed7e078aafb9017627`;
seeds SHA-256 `7c74adf2e67f57a3ff3616a46d10c639b337d385c83a1ba1f39059ebcef0b418`.

```sh
python3 research/budgeted_multibase_walk_20261226/run_ladder.py --repeat --out .../original
python3 research/budgeted_multibase_walk_20261226/fit_results.py .../original \
  --reference-d0 /path/to/corrected-d0.json --reference-m2 /path/to/audited-m2.json \
  --out .../original/results.json
python3 research/budgeted_multibase_walk_20261226/run_ladder.py \
  --bits 20 22 24 26 --arms d0 b8 --repeat --out .../extension
python3 research/budgeted_multibase_walk_20261226/fit_extension.py \
  .../original/results.json .../extension --out .../extension/results.json
```

Every output directory must be fresh. Timing is an algorithmic diagnostic only.

## Limits and next direction

Deterministic repeats are not independent replicates. All 60 original+extension cells completed,
but this remains a synthetic 12–26-bit panel with no matched-rho measurement. The original B8
aggregate improvement is historical evidence within this study and is superseded as a scaling
hypothesis by the failed confirmation. A new candidate must show growing-rung complete-work gains
under a fresh protocol rather than rely on the original finite slope or aggregate ratio.
