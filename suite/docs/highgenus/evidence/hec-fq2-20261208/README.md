# Fast degree-1 factor-base enumeration over F_(p²), genus-3 index calculus — measured A/B (study hec-fq2-20261208)

Lever 7 of 8 of the parallel cover-and-decomposition programme (owner "All in parallel", 2026-12-08). Pre-registration: [`PREREG.md`](PREREG.md)
(frozen before any run; Amendments 1–2 dated and disclosed below). Runner [`profile_ab.sh`](profile_ab.sh); summarizer
[`profile_summary.py`](profile_summary.py) (every table below regenerates from the raw runs); visuals [`make_visuals.py`](make_visuals.py)
→ [`chart.svg`](chart.svg), [`report.pdf`](report.pdf); raw runs [`fq2-runs.tar.gz`](fq2-runs.tar.gz) (52 run JSONs, `runs.tsv`, `host.log`).
Everything here is `[pcc:unverified]`: a within-engine A/B on one shared cloud container, not a leaderboard result.

## What the lever is

On `main`, `--fast-places` (degree-1 place enumeration by Euler's criterion and one square root, replaying the generic splitter's random
draws by Legendre tests) was gated to **prime fields**. The Vitse–Joux genus-3 curves live over F_q with q = p² (odd p), where the degree-1
places kept the generic extension-polynomial root finder (`places_above` → `ExtPoly::roots` → `split_linear` on `t² − f(a)`). This change relaxes
the guard to **odd characteristic, word-size q, h = 0** (prime or extension), so the fast enumeration applies over F_(p²). The enumeration body was
already field-generic; the equal-degree-splitting replay by Legendre symbols matches the generic path's random stream **for any odd q** (in the
`a² = c` branch the drawn element carries its sign, so `legendre(2a)` decides the split with no dependence on `legendre(−1)`). Characteristic 2 and
`h ≠ 0` keep the generic path. Default-off flag unchanged. Unit test `fast_places_match_over_extension_fields` (in `suite/src/highgenus/ic.rs`)
proves the identity over F_(p²) (several p) and F_(p³) (p ≡ 1 and 3 mod 4), bound 1, genus 1–3: same places, keys, divisors and the next 8
random-stream draws. `[pcc:unverified]`

## Instances and arms

`ca-ic hec <arm> --model hyperelliptic --genus 3 --source random --field P^2 --seed SEED --no-fold --fb-cap 400000 --force --json`,
`RAYON_NUM_THREADS=1`, single thread, serial, one host. Sizes P ∈ {101, 163, 197} (orders ≈ q³ = p⁶ ≈ 2⁴⁰·⁰, 2⁴⁴·², 2⁴⁵·⁷). The curve, its order
#Jac(F_(p²)) ≈ q³ by BSGS point-counting, the planted DLP and the large prime subgroup N are drawn in prepare, before the flag takes effect, and
shared by both arms. Arms: **d2** = `--relations decomposition --decomp-fold --decomp-fb-alpha 0.75 --large-primes 2 --restart-comb 8` (the ±
fold, the only fold that applies to a generic genus-3 curve over F_(p²)); **walk** = `--relations walk --restart-comb 8` (P ≤ 163); **rhop** =
`hec rho --rho-predict-only` (matched negation-map rho cost model). `fb0` = lever off, `fb1` = `--fast-places`. Three measured seeds, plus a replay
of seed 1 (pass 2) for A/A. Binary `ca-ic` sha256 `e687ee3fa651db695776bb68972c2597f964cc83070fc4bc358a18ec83bf0e07` (highgenus source at commit
`28adcba9e`, byte-identical through the main-merge).

## Result

**Identity gate E0 holds in every pair** (the fast path's output — places, order, N, relations, matrix, recovered logarithm and counted group
operations — is identical to the generic path's; only the factor-base field operations and timings differ). Every run verified its planted
logarithm. All predictions P1–P7 of the PREREG held. `[pcc:unverified]`

### H1 — lever on (`fb1`) vs off (`fb0`), median over 3 seeds

| family@P | N_bits | total | seconds_total | S_8 | S_32 | wall | fb_mul | fb_inv | improves | robust |
|---|---|---|---|---|---|---|---|---|---|---|
| d2@101 | 24 | 0.953 | 0.912 | 0.746 | 0.574 | 1.022 | 0.268 | 0.000 | ✓ | ✓ |
| d2@163 | 27 | 0.963 | 0.869 | 0.781 | 0.610 | 0.977 | 0.299 | 0.000 | ✓ | ✓ |
| d2@197 | 41 | 0.967 | 0.899 | 0.800 | 0.630 | 1.003 | 0.271 | 0.000 | ✓ | ✓ |
| walk@101 | 24 | 0.982 | 0.663 | 0.860 | 0.643 | 0.941 | 0.268 | 0.000 | ✓ | ✓ |
| walk@163 | 27 | 0.999 | 0.952 | 0.988 | 0.957 | 1.026 | 0.299 | 0.000 | ✓ | ✓ |

**H1 holds and is robust for d2 at all three sizes and for walk at both sizes** (E0 holds, counted `total` and end-to-end `seconds_total` lower in
the median and in ≥2 of 3 seeds, with S_8 and S_32 lower too). Per the PREREG's outcome table this is a **measured improvement of the F_(p²)
engine's end-to-end cost by the lever**, the output identical and the registered wall within noise. The saving is a constant factor on the degree-1
factor-base enumeration: **factor-base inversions go from 5.6–23 M to 0, products to ≈0.27×** (H5 below); it does not change the index-calculus
exponent (the relation stage is untouched). `[pcc:unverified]`

### H3 — distance to matched rho (`rhop`), d2 (the distance remaining)

The matched-rho cost model scales as √N, while index calculus pays its ≈q-sized factor-base cost **independent of N**. In the `random`
construction the planted large-prime subgroup N (the DLP modulus) varies strongly by seed, so `total / rho-model` is **strongly N-dependent and
the per-seed ratios are widely dispersed**; a median across seeds is therefore not representative. The honest picture is per-seed
(`total` = la mulmods + ic.mul; model total = rhop `expected_group_ops` × `c_j.add_mul`, recomputed from the raw runs and confirmed by the
independent fact-check):

| P | seed | N_bits | rho expected_group_ops | d2_fb0 total/model | d2_fb1 total/model |
|---|---|---|---|---|---|
| 101 | 562978288 | 27 | 8 418 | 61.41 | 58.51 |
| 101 | 2456364950 | 21 | 979 | 670.60 | 645.87 |
| 101 | 728974102 | 24 | 3 448 | 144.45 | 137.48 |
| 163 | 562978288 | 21 | 1 227 | 2224.97 | 2173.68 |
| 163 | 2456364950 | 38 | 413 461 | 4.146 | 3.994 |
| 163 | 728974102 | 27 | 8 005 | 208.23 | 200.37 |
| 197 | 562978288 | 31 | 36 243 | 79.70 | 76.96 |
| 197 | 2456364950 | 41 | 1 201 862 | 2.527 | 2.444 |
| 197 | 728974102 | **44** | 3 373 004 | **0.873** | **0.844** |

The ratio tracks N, exactly as the √N-vs-q theory predicts. **For the one instance whose N is a 44-bit prime — almost the full group order
≈ q³ = p⁶ at p = 197, the Vitse–Joux large-N regime — index calculus `total` is already below the matched-rho cost *model* (0.873×), and the lever
lowers it further to 0.844×.** This is **not** a claim that index calculus beats rho: it is a single toy instance, against a rho *cost model* (not a
measured rho walk), with no robustness across growing n and no independent replay — the repository's bar for a "beats rho" claim (end-to-end cold S
below the matched rho's, robust at growing n, independently replayed) is explicitly not met. It is reported as distance-remaining data: the distance
to rho collapses toward and below 1 precisely as N → q³, and the lever is a constant-factor improvement on top of that (0.873 → 0.844 here; 2.527 →
2.444 at N = 41 bits; the same ≈0.95–0.97× constant everywhere). Per the PREREG, H3 is reported, never a gate. `[pcc:unverified]`

### H5 — where the saving comes from (d2, median)

| P | fb_inv (fb0→fb1) | fb_mul (fb0→fb1) | total (fb0→fb1) | seconds_total (fb0→fb1) | outside share (fb0) |
|---|---|---|---|---|---|
| 101 | 5 618 860 → 0 | 7 739 574 → 2 076 486 | 1.210e8 → 1.153e8 | 25.59 → 22.00 | 0.130 |
| 163 | 15 274 538 → 0 | 20 975 845 → 6 254 099 | 4.012e8 → 3.865e8 | 74.58 → 64.68 | 0.124 |
| 197 | 23 215 960 → 0 | 31 789 598 → 8 637 186 | 6.894e8 → 6.664e8 | 116.81 → 106.31 | 0.115 |

The entire saving is in the degree-1 factor-base enumeration: the fast path performs **no factor-base inversions** (Euler's criterion + one square
root per split place) and ≈0.27× the products. The counted `total` drops by exactly the factor-base-product saving; `seconds_total` drops a little
less, because point-counting (the `outside` share, ≈12–13 %, common to both arms) and the relation stage are untouched.

## Disclosures

1. **Scope.** `random`-source genus-3 `y² = f(x)` over F_(p²), toy/synthetic public parameters, p ∈ {101, 163, 197}. In the code the flag applies to
   every `y² = f(x)` over a word-size field of odd characteristic (prime or extension). No asymptotic claim; the lever is a constant factor on a
   Θ(q log q) stage.
2. **No novelty claim.** The research-kb MCP server was unreachable from this session (no executable on PATH, server not connected); the method
   (Euler's criterion + a finite-field square root) is textbook. No "first"/"best"/"not tried" claim is made.
3. **E0 Amendment 1** (before the measured stage): the E0 string comparison strips decimal-second tokens (`\d+\.\d+s`), because the only field that
   ever differed between an `fb0`/`fb1` pair was an embedded order-computation wall-time inside the `shape.curve` description string; the curve,
   field, interval width and group-op counts in that same string were identical. It could not mask a mathematical change.
4. **Host restart / Amendment 2.** The container restarted mid-measured-stage; it returned on a different host (2.30 GHz → 2.80 GHz Xeon). Per the
   execution rules the whole stage was re-run on the current single host (archived `host.log` shows one host throughout), and P = 251 was replaced by
   P = 197 (its F_(p⁴) point-counting took >11 min/run, beyond "seconds to minutes" and restart-prone). The discarded 2.30 GHz partial is not used.
5. **Bench record host field.** `benchmarks/records/20261209T0000Z-hec-fq2-fastplaces.json` was created on the 2.30 GHz host (its `host` field and
   `commit` 9f30d8f1 reflect creation time); the committed measured data is the single-host 2.80 GHz re-run. The archived `host.log` is the
   authoritative per-cell host record. The binary sha256 is unchanged.
6. **N variation.** The `random` construction's planted N (largest prime subgroup) varied by seed; medians were 24/27/41 bits at p = 101/163/197. The
   PREREG's degenerate rule (replace N < 24 bits) did not trigger. The rho distance is only informative where N is large (p = 197).
7. **Store / CI.** S3 credentials are invalid in this container, so the `artifacts`, `store` and `records` CI checks fail (they fail on `main` too);
   the raw archive is committed in Git (25.8 KB, under the 64 KiB `size` cap) rather than uploaded. `shellcheck + actionlint` fails on
   `scripts/install.sh:12` on `main` as well (not this change).
8. **A/A.** Pass-1 vs pass-2 `seconds_total` ratios for seed 1 ranged 0.92–1.14 (one p = 197 `d2_fb1` cell at 1.14 is the noise ceiling); the H1
   verdict rests on the deterministic counted `total` and on `seconds_total` medians across three seeds, not a single replay.
9. **Independent fact-check.** A separate agent recomputed every table from the raw runs with its own code: H1 ratios reproduced within |Δ| ≤ 0.0005;
   the per-run invariants (verified, matches_planted, ext_degree = 2, fast_places matching the arm) and `fb_inv = 0` in every `fb1` run all held; it
   confirmed `index_calculus.mul = relations.mul + factor_base.mul` and that each pair's `total` drop equals exactly the `factor_base.mul` drop with
   `linear_algebra.mulmods` and `field_ops.relations` unchanged (the saving is solely cheaper factor-base multiplications). It noted two fields that
   differ between `fb0`/`fb1` besides the ignored `field_ops.{factor_base,index_calculus}`: `field_ops.index_calculus_in_additions` (all pairs) and
   the string `plan.predicted.predicted` (most walk pairs). **Both are fields the PREREG's E0 explicitly ignores** (`index_calculus_in_additions` is
   named in Gate 2; `plan.predicted.predicted` is a string-valued `predicted` key, and a predicted-runtime string); the fact-check prompt was given a
   narrower ignore list than the frozen PREREG, so these are not E0 violations. `index_calculus_in_additions` is a derived cost aggregate that moves
   with the factor-base saving (the point of the lever), not a change in the math. E0 under the frozen spec holds in all pairs (`summary.json`
   `e0_all_ok: true`). `[pcc:unverified]`
10. **Chart caveat.** The H3 panel of `chart.svg`/`report.pdf` plots the per-size *median* `total/model`, which (per H3 above) is dominated by the
    seed-to-seed N variation and is not representative; the per-seed table in H3 is the authoritative view. The H1 panel (the headline) is unaffected.

## Reproduce

```
cargo build --release --bin ca-ic                        # highgenus source at 28adcba9e; sha256 e687ee3f...
cd suite/docs/highgenus/evidence/hec-fq2-20261208
SIZES="101 163 197" bash profile_ab.sh OUT/measured      # serial, RAYON_NUM_THREADS=1, one host
python3 -I profile_summary.py measured OUT/measured --json summary.json --md tables.md
python3 make_visuals.py summary.json chart.svg report.pdf
```
