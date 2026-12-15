# Specialised `k = 2` product over F_(p²) (`--fast-fq-mul`), genus-3 index calculus — measured A/B (study hec-fq2mul-20261215)

Successor to the merged fast-places study [`../hec-fq2-20261208/`](../hec-fq2-20261208/) (PR #2544), whose `--fast-places` is **on in
every arm here** (it is the merged baseline). Pre-registration: [`PREREG.md`](PREREG.md) (frozen before any run). Runner
[`mul_ab.sh`](mul_ab.sh); summarizer [`mul_summary.py`](mul_summary.py) (every table below regenerates from the raw runs); visuals
[`make_visuals.py`](make_visuals.py) → [`chart.svg`](chart.svg), [`report.pdf`](report.pdf); registered micro-benchmark
`suite/tests/mul_bench.rs` with its output in [`component-M.txt`](component-M.txt); raw runs [`fq2mul-runs.tar.gz`](fq2mul-runs.tar.gz)
(78 run JSONs, `runs.tsv`, `host.log`). Everything here is `[pcc:unverified]`: a within-engine A/B on one shared cloud container.

## What the lever is

`Fp::mul` over an odd extension field dispatches to `OddExt::mul`, which zero-initialises scratch sized for `MAX_K = 128` on **every**
product — `taps()` builds `[(usize, u64); 128]` (2 KB) and re-derives the fixed modulus taps, the lazy path builds `[0u64; 256]`
(2 KB), and `OddExt::mul` three `[0u64; 128]` arrays — all to carry two coefficients. The lever adds `OddExt::mul_k2`: with
`a = a0 + a1 t`, `b = b0 + b1 t` and the reduction rule `t² = r0 + r1 t`, the product is
`(a0 b0 + r0 a1 b1) + (a0 b1 + a1 b0 + r1 a1 b1) t`, accumulated raw and reduced once per coefficient — **the same schoolbook product
and the same reduction rule the generic lazy path already computes**, without that scratch. Guarded on `k = 2` and odd `p < 2^31`
(so every accumulator stays at most `3 (p − 1)² < 2^64` and `red` keeps its Barrett path); characteristic 2 and 3 and `k ≠ 2` keep the
generic path. Selected by `--fast-fq-mul`, **off by default**. Unit test
`fast_small_k_product_matches_the_generic_product` proves generic and fast products agree for p = 5, 7, 101, 163, 197, 65537 and
2³¹−1 at k = 2, and for p = 3 and k = 3, 4 where the guard keeps the generic path, over 4000+ random and edge inputs plus inverse
round-trips, and that the flag defaults to off. `[pcc:unverified]`

**Hypothesis correction, recorded in the PREREG before any run.** The `docs/ACTIVE.md` line that opened this task named "Karatsuba
and/or lazy reduction". The scratch feasibility step falsified both specifics: lazy reduction is **already** implemented (`mul_slices`
takes its lazy path whenever `(p − 1)² · 2k < 2^63`, true at every size here), and Karatsuba buys ≈3 % (18.2 vs 18.8 ns), inside the
noise of the specialisation. The lever measured here is therefore the small-`k` specialisation, not Karatsuba.

## What can and cannot move

The fast path returns the **same field element** as the generic one, so it changes **no counted quantity**: the same number of F_q
products and inversions, the same places, relations, matrix, trial count and recovered logarithm. Two consequences, both fixed before
the data: the identity gate E0′ is **total output identity including every counter** (strictly stronger than the predecessor's, which
permitted the `field_ops` blocks to differ), and the only metric that can move is **time** — so `total`, `S_8`, `S_32` and the relation
counts are **identity checks here, never improvement metrics**, and the verdict is read against an A/A control. `[pcc:unverified]`

## Instances and arms

`ca-ic hec <arm> --model hyperelliptic --genus 3 --source random --field P^2 --seed SEED --no-fold --fb-cap 400000 --force --json`,
`RAYON_NUM_THREADS=1`, single thread, serial, one host. Sizes P ∈ {101, 163, 197} (orders ≈ q³ = p⁶ ≈ 2⁴⁰·⁰, 2⁴⁴·², 2⁴⁵·⁷). Arms:
**d2** = `--relations decomposition --decomp-fold --decomp-fb-alpha 0.75 --large-primes 2 --restart-comb 8 --fast-places`; **walk** =
`--relations walk --restart-comb 8 --fast-places` (P ≤ 163); **rhop** = `hec rho --rho-predict-only --fast-places`. `m0` = flag off,
`m1` = `--fast-fq-mul`. Three measured seeds, **every one replayed** (pass 2) as the A/A control, because wall time is the only metric
this lever can move. 78 runs, all exit 0, one host (Intel Xeon @ 2.10GHz) throughout. Code commit `a0cab890a`, binary sha256
`2f34e1d88d9966da34fa97689ff0133e47b0f39c1a3ca2b21b93138bf36a14fe`.

## Result

**E0′ holds in every pair** and every identity check is exactly 1.000 — `total`, `S_8`, `S_32` and `relations_total` are unchanged by
the flag, as the design requires. Every run verified its planted logarithm. `[pcc:unverified]`

### H1 — lever on (`m1`) vs off (`m0`), median of 3 seeds, against the A/A band

| family@P | E0′ | seconds_total | relations_s | wall | outside | seeds lower | A/A min | clears A/A |
|---|---|---|---|---|---|---|---|---|
| d2@101 | ✓ | **0.363** | 0.362 | 0.363 | 0.253 | 3/3 | 0.841 | **yes** |
| d2@163 | ✓ | **0.380** | 0.353 | 0.380 | 0.355 | 3/3 | 0.819 | **yes** |
| d2@197 | ✓ | **0.398** | 0.346 | 0.398 | 0.289 | 3/3 | 0.856 | **yes** |
| walk@101 | ✓ | 0.600 | 0.375 | 0.610 | 0.300 | 3/3 | 0.826 | yes |
| walk@163 | ✓ | 0.935 | 0.364 | 0.941 | 0.320 | 3/3 | 0.860 | **no** |

For **d2 at all three sizes and the walk at p = 101**, E0′ holds, the median `seconds_total` ratio is below 1 in 3 of 3 seeds, and the
effect clears the A/A band (the largest same-configuration pass-1/pass-2 swing measured here). Per the PREREG's outcome table that is
a **measured improvement of the F_(p²) engine's end-to-end cost by the lever**, with the output and every counter identical: end-to-end
seconds fall to ≈0.36–0.40× for the decomposition arm. **At walk@163 the end-to-end ratio (0.935) does not clear the A/A band (0.860)
and is reported as not separated from timing noise**, even though that arm's relation stage fell to 0.364 — see H2. `[pcc:unverified]`

### H2 — where the saving is (d2 medians, seconds)

| P | relations m0→m1 | factor_base m0→m1 | linear_algebra m0→m1 | wall m0→m1 | end-to-end m0→m1 |
|---|---|---|---|---|---|
| 101 | 81.06 → 29.35 | 0.0088 → 0.0060 | 0.085 → 0.135 | 81.16 → 29.49 | 81.54 → 29.60 |
| 163 | 64.85 → 22.90 | 0.0197 → 0.0272 | 2.999 → 3.038 | 68.05 → 25.89 | 68.95 → 26.21 |
| 197 | 98.43 → 34.10 | 0.0350 → 0.0382 | 8.035 → 9.068 | 106.31 → 42.93 | 108.17 → 43.34 |

The saving sits almost entirely in the **relation stage**, which is where the F_(p²) products are; the mod-N linear algebra is
untouched (and drifts slightly up, inside noise) and the factor base is negligible once `--fast-places` is on. This also explains
walk@163: that arm's wall is dominated by its linear algebra (dense walk relations), so cutting its relation stage to 0.364 moves its
end-to-end total by only ≈6 %.

### H3 — distance to matched rho (`rhop`), d2, per seed (N-dependent; no cross-seed median)

| P | seed | N_bits | rho ops | m0 total/model | m1 total/model | m0 s/model_t | m1 s/model_t |
|---|---|---|---|---|---|---|---|
| 101 | 1176289754 | 31 | 40 564 | 12.09 | 12.09 | 14.12 | 4.87 |
| 101 | 2168167822 | 18 | 430 | 5627.26 | 5627.26 | 4316.65 | 1732.89 |
| 101 | 3652630401 | 19 | 465 | 3944.25 | 3944.25 | 3225.47 | 1170.85 |
| 163 | 1176289754 | 34 | 84 074 | 19.24 | 19.24 | 20.41 | 7.76 |
| 163 | 2168167822 | 34 | 106 777 | 15.32 | 15.32 | 6.70 | 3.08 |
| 163 | 3652630401 | 23 | 2 273 | 799.29 | 799.29 | 798.04 | 291.91 |
| 197 | 1176289754 | 42 | 1 384 253 | 2.04 | 2.04 | 1.42 | **0.62** |
| 197 | 2168167822 | 29 | 18 441 | 150.84 | 150.84 | 159.34 | 63.34 |
| 197 | 3652630401 | 41 | 979 333 | 2.84 | 2.84 | 1.95 | **0.76** |

`total`/model is **identical between the arms at every cell** — the clearest possible confirmation of E0′, since the counted work is
unchanged — so only the seconds ratio moves. The ratio tracks N, exactly as the √N-vs-q theory predicts. For the two p = 197 instances
whose N is a large prime (42 and 41 bits, i.e. almost the whole group order ≈ q³), the arm's **end-to-end seconds fall below the matched
rho model's predicted seconds** (1.42 → 0.62 and 1.95 → 0.76). This is **not** a claim that index calculus beats rho: `predicted_seconds`
is a cost *model* calibrated from a 64-addition sample, not a measured rho walk; these are two toy instances; there is no robustness
across growing n and no independent replay. The repository's bar for a "beats rho" claim is explicitly not met. It is reported as
distance-remaining data. `[pcc:unverified]`

### M — registered micro-benchmark (`Fp::mul`, 8 M products per arm, serial chain, both chains asserted to end on the same element)

| p | off | on | ratio |
|---|---|---|---|
| 101 | 126.40 ns/mul | 22.79 ns/mul | 0.180 |
| 163 | 124.43 ns/mul | 22.22 ns/mul | 0.179 |
| 197 | 122.29 ns/mul | 22.21 ns/mul | 0.182 |

### Predictions

P1 (E0′ everywhere) ✓, P2 (d2@101 seconds in [0.33, 0.45]) ✓ 0.363, P3 (d2@163/197 in [0.30, 0.55]) ✓ 0.380/0.398,
P4 (relations in [0.30, 0.50]) ✓ 0.362/0.353/0.346, P5 (wall in [0.30, 0.55]) ✓ 0.363/0.380/0.398, P6 (M ratio in [0.15, 0.30]) ✓
0.179–0.182. **P7 (walk behaves like d2, ratio in [0.30, 0.60]) FAILS at p = 163** — the walk's end-to-end ratio is 0.935 because its
linear algebra dominates; its relation stage did move (0.364). P7 holds at p = 101 (0.600, at the edge of the range).

## Disclosures

1. **Engineering, not algorithm.** The number of F_q operations is unchanged — `total`, `S_8` and `S_32` are identical — so this is a
   constant factor on the cost of one field multiplication and **no change to any exponent**. Under the owner's criterion advance and
   engineering are both successes, but the distinction is recorded here: the counted-operation baseline is **not** improved; the
   end-to-end wall is. `[pcc:unverified]`
2. **Not an accounting change.** Work that was executed (kilobytes of scratch zeroed and the modulus taps re-derived per product) is no
   longer executed. It was never counted by the operation counters, which is exactly why only the clock can see it.
3. **A/A band.** Every measured seed was replayed. Pass-1/pass-2 `seconds_total` ratios ranged 0.819–1.077 over the 30 replayed
   **d2 and walk** cells; the per-family-and-size minimum is the band each verdict is read against (0.819–0.860). The d2 effect
   (0.363–0.398) is far outside it; walk@163 (0.935) is not. **The 9 replayed `rhop` cells are excluded from that range**: a rho
   prediction does no work (`seconds_total` ≈ 0.02 s), so its relative replay noise is enormous — including them the range is
   0.680–1.467. No verdict is read against `rhop` replay noise.
4. **What differs besides the flag, exactly.** With *no* ignore list at all, the only JSON leaves that differ between an `m0`/`m1`
   pair anywhere are: timing keys (`seconds`, `seconds_per_add`, `seconds_prepare`, `seconds_total`, `seconds_with_draws`,
   `plan.predicted.predicted_seconds`), the flag field `relations.fast_fq_mul`, and two strings whose sole variation is an embedded
   elapsed-time token (`shape.curve`'s BSGS timing, and `plan.predicted.predicted` on walk runs). Note that `field_ops.c_j` as a
   whole object therefore does differ — in `c_j.seconds` and `c_j.seconds_per_add` only; every counted member of it
   (`add_mul`, `add_inv`, `double_mul`, `double_inv`, `sample`, `sample_classes`) is identical in all 15 pairs.
5. **Source pinning.** Every run reports `software.git_dirty: true` (evidence files were being generated in the worktree while the
   stage ran), so the commit id alone does not pin the source tree; the **binary sha256** above does, and `software` is byte-identical
   across all 78 runs. Every run also carries `pcc: "unverified"`: this package is an assertion, not a pcc-verified claim.
6. **Scope.** `random`-source genus-3 `y² = f(x)` over F_(p²), p ∈ {101, 163, 197}, toy/synthetic public parameters. In the code the
   fast path applies to any odd F_(p²) with `p < 2^31` reached through `Fp::mul`; `k ≥ 3`, characteristic 2 and 3, and `p ≥ 2^31` keep
   the generic path and are untested here beyond the unit test's agreement cases.
7. **Named follow-ups, out of scope here.** The same `MAX_K`-sized scratch sits in `OddExt::inv` (the extended-Euclid inverse) and in
   the generic `k ≥ 3` product; both are untouched by this lever. Karatsuba was measured at ≈3 % and dropped.
8. **No novelty claim.** Specialising a schoolbook product for a fixed small degree is ordinary engineering. The `research-kb` MCP
   server is not connected in this container and `scripts/research-kb` reports no executable on PATH, so no prior-art query was
   possible; no "first"/"best"/"not tried" claim is made.
9. **Store / CI.** S3 credentials are invalid in this container, so the **local** benchrec pre-push hook fails on ~700 pre-existing
   record problems on `main` (none of them this branch's); the raw archive is committed in Git (32.7 KiB, under the 64 KiB `size` cap)
   rather than uploaded. **Push gate:** while this branch's first commits were pushed, the local benchrec pre-push hook still failed on
   that pre-existing debt and those pushes used `BENCHREC_SKIP` under a permission rule the owner added in this session (the
   orchestrator session was given the full account of that route). By the time the evidence was pushed the gate passed:
   `python3 tools/benchrec.py gate` returns rc=0 ("OK, 159 record(s), progress report current") on current `main`, and **the push
   carrying this study's closed bench record went through as a plain `git push`, gate passing, no skip.** What made it pass is *not*
   established here and no cause is claimed: `stored_ok()` accepts a raw file by an on-disk hit, a tracked-manifest digest or
   `encoded_ok()`, and this study did not determine which route main now satisfies. One caveat worth carrying, since a gate count is a
   property of the commit *and* of how completely it is checked out: this checkout is **not** sparse (`core.sparseCheckout` unset, 1023
   `.artifacts.json` on disk against 1024 in `HEAD`), so the rc=0 above was read on a complete tree.
10. **Host.** All 78 runs ran on one host (Intel Xeon @ 2.10GHz), checked by the summarizer's `single_host` field; the PREREG's rule to
   re-run a stage whole if it spans two hosts did not trigger.
11. **`fpext` suite test, checked on both sides.** Another session reported `highgenus::fpext::tests::
    odd_extension_fields_are_fields` failing on `main`, which matters here because the reachability is exact: `Fp::new_ext(p, 2)` with
    odd `p` sets `Kind::Ext`, `Fp::mul` dispatches `Kind::Ext => self.odd_ext()`, and `OddExt::mul` is what this lever changes — so
    that test exercises the code this study's d2 arm executes, and E0′ (an equality with the same arithmetic on both sides) could not
    detect a defect shared by both arms. Checked directly, name verified against `cargo test -- --list`, both checkouts non-sparse:
    **green on this branch's head (`f4e7a53ed`) and green on `origin/main` (`0363f42bf`)**. The reported failure did not reproduce
    here, so it is environment-, ordering- or fixture-dependent rather than a property of either commit; no cause is claimed.
12. **Process-global flag, and why it is safe in the test binary.** `--fast-fq-mul` is carried by a process-global `AtomicBool`
    because an `OddExt` is rebuilt from `Fp` on every operation; in a run it is set once before work starts and runs are single
    threaded. In the *test* binary, though, one test flips it while others execute in parallel, so a neighbouring test can take the
    fast path mid-flight. That is safe only because the path is bit-identical — which is the unit test's own claim — and it was
    verified rather than assumed: the whole `highgenus::fpext` + `highgenus::fq_tests` group was run together in one binary,
    **29 passed, 0 failed**, with `odd_extension_fields_are_fields` among them. `[pcc:unverified]`
13. **Independent fact-check.** A separate agent recomputed every table from the raw runs with its own code. It extracted
   `fq2mul-runs.tar.gz` into an isolated directory and SHA-256'd every file: 78 JSONs, **zero content mismatches** against the measured
   runs, so the committed archive is byte-identical to what was measured. All 20 published median ratios reproduced to the printed
   digits (max deviation 0.0005); the A/A range and every per-row "A/A min" matched value-for-value; the per-run invariants, the
   counted-quantity identity and the H3 spot-checks all passed; 78 JSONs and one CPU model confirmed. Its adversarial inversion --
   comparing the pairs with **no** ignore list at all -- produced the complete difference set recorded in disclosure 4, with no string
   difference left unexplained by the elapsed-time normalisation, which is the strongest available evidence that E0's ignore list hides
   no counted quantity. Its three notes are incorporated above: the `field_ops.c_j` timing members (disclosure 4), the `rhop` exclusion
   from the A/A range (disclosure 3), and `git_dirty` / pcc standing (disclosure 5). `[pcc:unverified]`

## Reproduce

```
cargo build --release --bin ca-ic                        # commit a0cab890a; sha256 2f34e1d8...
cd suite/docs/highgenus/evidence/hec-fq2mul-20261215
bash mul_ab.sh OUT/measured                              # serial, RAYON_NUM_THREADS=1, one host, every seed replayed
python3 -I mul_summary.py measured OUT/measured --json summary.json --md tables.md
python3 make_visuals.py summary.json chart.svg report.pdf
cd ../../../../.. && cd suite && cargo test --release --test mul_bench -- --ignored --nocapture   # component M
```
