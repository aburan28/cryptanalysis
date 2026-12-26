# LEAD-3 COPRSA: first discriminating test, local results

**local development check, not a benchmark record, [pcc:unverified]**

Run 2026-11-29 04:07-04:16 UTC on a 4-core Intel Xeon 2.1 GHz container, one reduction per child process, one core, release build,
load average 2.5-2.9 from another agent compiling in the same checkout (wall/CPU numbers are noisy; one outlier, m=5 / 2048-bit / replicate 2,
52 s against 27 s for its two siblings). No S3 store, no replay certificate, no validator report, no matched rho, no `benchrec` record.
Code under test: `suite/src/cryptanalysis/lattice.rs` (`lll_compress`, `is_lll_reduced`, `gram_determinant`, refactored `lll_reduce_hp`),
`suite/src/cryptanalysis/factoring/rsa_attacks.rs` (`coppersmith_partial_p`, `LatticeReduction`), `suite/src/bin/coprsa_panel.rs`
(binary sha256 in `panel_binary.sha256`). Base commit `a19f9a8951331d34b18d8f5f5944a648837ec986`, working tree uncommitted.

Files: `seeds.json` (frozen before the first run; sha256 `be417b05...53d18`, `seeds.sha256`), `results.jsonl` (1782 reductions, final code),
`results_v1_compress_first_version.jsonl` (1732 records of the first, defective `lll_compress`; kept, not used for conclusions),
`seeds_addendum.json` + `results_addendum.jsonl` (post-hoc small-modulus positive controls, 72 reductions), `h3_fplll.py/.log/.json` (fplll timing),
`make_seeds*.py`, `analyze.py`, `RESULTS_tables.md` (all tables, generated).

## Defects in the preregistered card (reported, thresholds not moved)

1. **The k panel is not realisable as written.** RSA-155 has p = 255.83 bits (256-bit p, 256-bit q). "k = known high bits of p in {272..248}, bound 256 of 512" cannot hold: k > 256 is undefined (12 `literal_card` reductions return `undefined_k_exceeds_bits_of_p`), and the Coppersmith bound for beta = 1/2 is N^(1/4) = 2^127.93, i.e. about **128 known bits of p** (128 unknown), not 256. I kept the card's offsets (+16, +12, +8, +4, 0, -4, -8 bits, negative control -16) and re-centred them on 128 known bits: k in {144,140,136,132,128,124,120}, negative control k = 112. This is a re-centring of the panel, not a change of H1-H3.
2. **The literal negative control cannot fail.** k = 240 of a 256-bit p is 16 unknown bits, which is trivially recoverable: the three `literal_card` k=240 cells with `lll_compress` recovered p (3/3). A literal "recovery MUST fail" would have been mis-read as a leak. In the re-centred panel the negative control (k = 112, 144 unknown bits, beyond N^(1/4)) recovered **0 of 144** reductions (and 0 of 27 at the 1024/2048-bit negatives), so no leak.
3. **"8 seeds of which bits are revealed per k"** is empty for a high-bits-known attack (the revealed bits are the top k bits, one choice). For RSA-155 the 8 replicates are repeated timings of one deterministic instance; the synthetic panel (8 distinct seeded N per cell; N is 511 or 512 bits) carries the instance-to-instance variation.
4. **The positive control's premise is false.** The card assumes `lll_reduce_hp` "is documented to work" on the 512-bit, dim <= 12 lattice. It does not (below). The detector's positive control is therefore `lll_compress` itself inside its reach, with every success verified by `p*q = N`.
5. **H2's "within 4 bits of theory at m = 5" is below what the t = m lattice can deliver.** The determinant bound of the Howgrave-Graham lattice with t = m (delta 0.99) is 108.9 / 113.0 / 115.7 unknown bits at m = 3 / 4 / 5, against the asymptotic 127.9: a gap of 19 / 15 / 12.2 bits that is the finite-m term epsilon(m), not an implementation loss.

## Outcomes per hypothesis (as defined by the card)

**H1, headline clause: SUPPORTED at 2048-bit, dim 9 (m = 4).** `lll_compress` reduced the t = m Howgrave-Graham lattice for synthetic 2048-bit N (entries 8189 bits) in 6.5 / 6.9 / 6.7 s wall on one core (3 distinct N, u = 440 unknown bits), the output passes the exact LLL check (integer Gram determinants, no floats), and p was recovered and verified (`p*q = N`) in 3/3. `lll_reduce_hp` on the same lattices returned `Ok(())` in 0.27-0.60 s with a basis that is **not** reduced (entries grew 8189 -> 13.3k-16.5k bits; 3/3 recoveries failed). `lll_reduce` (f64) returned `Ok(())` in 0.1 ms with the basis unchanged. So the baseline "fails on precision" silently: neither routine reports an error. At m = 5 (dim 11, 10236-bit entries) compress took 27 / 28 / 52 s and recovered p 3/3; hp and f64 again failed silently. Synthetic 1024-bit, m = 4: compress 1.6-2.1 s, 3/3 recovered; hp not reduced.

**H1, falsification clause "slower than `lll_reduce_hp` where both finish": TRIGGERED at 512-bit.** On the 512-bit lattices (dim 7/9/11) `lll_reduce_hp` returns `Ok(())` in a median 15 / 26 / 51 ms and `lll_compress` in 34 / 135 / 705 ms: 2.2x / 5.3x / 12.6x slower (median of paired wall-time ratios). But `lll_reduce_hp`'s output is exactly LLL-reduced in only 14 of 564 reductions of 511-bit-and-larger N (|mu| up to 2^592 in the one case inspected, RSA-155 m=4), versus 564 of 564 for `lll_compress` and 0 of 564 for f64 `lll_reduce`, so "finish" for hp means "returned Ok", not "reduced". `lll_compress` never failed to reduce a lattice (no `reduce_err`, timeout or panic in the 1746 + 72 reductions that ran; 36 literal-card cells with k > 256 are `undefined`).

**H2 (reach): NOT SUPPORTED as literally stated, with the cause identified.** Largest unknown-bit count recovered in every replicate (`lll_compress`; the other two arms recover nothing at 512-bit): public RSA-155 m = 3: none of 112..136 (synthetic edge scan: 108); m = 4: 112; m = 5: 116. Synthetic (8 distinct N): m = 3: 108 (110 fails 0/8), m = 4: 112 (114 fails), m = 5: 114 all, 116 for 5 of 8 (118 fails). Against N^(1/4) = 127.93 bits the reach at m = 5 is 11.9 bits short (public) / 13.9 bits (synthetic all-replicates), i.e. more than the card's 4-bit limit; against the finite-(m, t = m) determinant bound (115.7 at m = 5) it is at the bound. Beyond the asymptote the claim "fails for |x| > N^(1/4) on every instance" holds: all cells with u >= 120 (m = 3, 4, 5, public and synthetic) failed, including u = 128..136. Negative control: 0 recoveries (no leak). Larger m would close the gap (epsilon(m) -> 0); only m = 3, 4, 5 were run.

**H3 (speed vs fplll): NOT SUPPORTED (fplll is 96-694x faster); dim >= 80 NOT TESTED.** `fpylll` 0.6.4 (bundled libfplll) installed with one `pip install fpylll` plus its missing runtime dependency `cysignals` (2.4 s); `fplll` binary is not installed. `LLL.reduction` default options (delta 0.99) against `lll_compress` on identical integer lattices, ABBA order with fplll run twice (A/A: F1 vs F2 medians agree within 0.05-0.9 ms, i.e. 0-30 %), 5 repetitions: RSA-155 m=3/4/5 (dim 7/9/11): fplll 0.42 / 1.26 / 3.41 ms, compress 40 / 170 / 714 ms (96x / 135x / 210x); synthetic 1024-bit m=4 (dim 9): 5.2 ms vs 1.53 s (294x); 2048-bit m=4 (dim 9): 12.4 ms vs 6.43 s (521x); 2048-bit m=5 (dim 11): 39.6 ms vs 27.5 s (694x); 512-bit m=10 (dim 21, 5110-bit entries): 262 ms vs 95.8 s (366x). The card's bar (within 2x at dim <= 40) fails at every measured dimension (7-21). The lattice for fplll was built in Python with the same construction as the Rust code (lattice sizes and entry bits match: 1536/2047/2559 bits); the compress timing is the isolated routine in a separate release binary of the same `lattice.rs`, the fplll timing is in-process Python (wall and CPU agree).

## Controls and instrument checks

- Negative control: 0 recoveries in 144 reductions at k = 112 (public + synthetic, 3 arms, 3 m) and 0 in 27 at the 1024/2048-bit negatives (u = 272, 528).
- Instrument: every counted success is `p*q == N` computed in the panel binary from the attack's own output; the attack receives only N and the top k bits of p. `compress` successes: all 100 % also matched the true p. Volume (Gram determinant) preserved in every output (0 violations).
- Positive control: `lll_reduce_hp` does not work on 512-bit lattices (premise of the card false). Post-hoc addendum (written after seeing the 512-bit results; `seeds_addendum.json`): synthetic 128/192/256/384-bit N, m = 3, 4, u = 8 bits inside the determinant bound, 3 distinct N each: hp recovered p in 21/24 and every one of those agrees with compress; compress 24/24; f64 6/24. The HP envelope on this lattice family is therefore N <= 256 bits (both m) and 384 bits at m = 3, failing at 384-bit m = 4 (0/3) and at every 512-bit cell.
- Probe (ad hoc, not in the manifest): a unimodular scramble (120-bit multipliers) of a 16-bit-entry dim-12 lattice with 4055-bit entries: `lll_compress` -> 17-bit entries, exact-reduced, 13.0 s wall; `lll_reduce_hp` -> returned `Ok(())` with entries of 10173 bits in 15.0 s. The same unit test (`compress_handles_4000_bit_entries_dim_12`) is `#[ignore]` (minutes in debug).

## Process notes

- Two ad hoc probes ran before `seeds.json` was written (RSA-155 m=3 k=140, and one synthetic 2048-bit cell with seed sha256("probe-2048")); they are exploratory and not in any table.
- The first version of `lll_compress` (precision capped at 2048 bits, full-width pass accepted without a potential check) was run over the whole panel up to the 2048-bit cells, where it timed out (600 s) on a 2048-bit cell and did not finish within 120 s (offline, 4 random 2048-bit lattices) on 3 of 4, because the capped-precision full-width pass made the basis worse; the run was killed, the records are kept in `results_v1_compress_first_version.jsonl`, and the algorithm was fixed (precision t + 2*dim + 64 with an exact potential check and precision doubling up to 8 attempts on the full-width pass), then the **whole** panel was rerun with the fixed code. All conclusions use `results.jsonl` only. The fix was found by watching outcomes on the panel's own lattices, so `lll_compress` is tuned on the same instance family it is measured on: label this when citing it.
- A second defect found during tuning (fixed before the final run): a full-width pass with a fixed 2048-bit fixed-point precision can silently increase the LLL potential on lattices with entries above about 2000 bits; the retained code reverts any full-width pass that does not lower (or, for pure size-reduction, hold) the exact potential.
- `lll_reduce_hp` itself was only refactored to take a precision and an optional transform; its output on the 512-bit lattices is bit-identical to the original code (compared against `git show HEAD:` in an isolated crate on three lattices).
- `lll_compress` is an own implementation of the iterated-truncation idea, not a port of `flatter`: no recursive profile slicing, no fast matrix multiplication; its cost on these lattices is dominated by the final full-width pass.
- The synthetic instance generator uses a fixed-base Miller-Rabin (24 prime bases): "probable prime", no OS randomness. RSA-155 N, p, q were checked by multiplication and Miller-Rabin in this session; the digits are those of the public factorisation (not found in the repository).

# LEAD-3 COPRSA, first discriminating test: results

**local development check, not a benchmark record, [pcc:unverified]** (no S3 store, no replay certificate, no validator report, no matched rho; load average on the 4-core host was 2-5 from another agent building in the same checkout, so wall/CPU numbers carry that noise).

## Controls

- Negative control (k = 112 known bits = 16 below the 128-bit asymptotic bound; 144 reductions, public + synthetic, all arms): recoveries = **0** (a recovery here would be a leak and a blocking defect).
- Positive control (card: lll_reduce_hp on the same lattice at 512-bit N, dim <= 12, new routine must agree on p): cells where both compress and lll_hp recovered p and agree = **24**; cells where exactly one of the two recovered p = **186** (all with compress succeeding and lll_hp not, if any; see the tables). The card's premise (lll_hp works at 512-bit N, dim <= 12) is **not** met: lll_hp returns Ok but not an LLL-reduced basis.
- Instrument check: every success counted here is `p*q == n` by one multiplication in the panel binary (`verified_pq_eq_n`), with p, q the attack's own output; the true p never enters the attack (only n and the top k bits).

### Reach edge, public RSA-155 (primary cells, u = 112..136 unknown bits)

| m | arm | largest u, all replicates succeed | largest u, any replicate succeeds | smallest u failing every replicate | asymptotic N^1/4 bits | finite-(m,t) bound bits |
|--:|:--|--:|--:|--:|--:|--:|
| 3 | lll_hp | - | - | 112 | 128 | 109 |
| 3 | compress | - | - | 112 | 128 | 109 |
| 3 | lll_f64 | - | - | 112 | 128 | 109 |
| 4 | lll_hp | - | - | 112 | 128 | 113 |
| 4 | compress | 112 | 112 | 116 | 128 | 113 |
| 4 | lll_f64 | - | - | 112 | 128 | 113 |
| 5 | lll_hp | - | - | 112 | 128 | 116 |
| 5 | compress | 116 | 116 | 120 | 128 | 116 |
| 5 | lll_f64 | - | - | 112 | 128 | 116 |

### Reach edge, synthetic 512-bit semiprimes (primary + edge scan, 8 distinct N per cell)

| m | arm | largest u, all replicates succeed | largest u, any replicate succeeds | smallest u failing every replicate | asymptotic N^1/4 bits | finite-(m,t) bound bits |
|--:|:--|--:|--:|--:|--:|--:|
| 3 | lll_hp | - | - | 96 | 128 | 109 |
| 3 | compress | 108 | 108 | 110 | 128 | 109 |
| 3 | lll_f64 | - | - | 96 | 128 | 109 |
| 4 | lll_hp | - | - | 96 | 128 | 113 |
| 4 | compress | 112 | 112 | 114 | 128 | 113 |
| 4 | lll_f64 | - | - | 96 | 128 | 113 |
| 5 | lll_hp | - | - | 96 | 128 | 116 |
| 5 | compress | 114 | 116 | 118 | 128 | 116 |
| 5 | lll_f64 | - | - | 96 | 128 | 116 |

### Public RSA-155: Howgrave-Graham partial p, t = m, delta = 0.99 (8 replicates = repeated timings of the same deterministic instance)

| role | m | k known | u unknown | finite thm bits | lll_hp: ok/n, exact-reduced, med wall ms, med CPU ms | compress: ok/n, exact-reduced, med wall ms, med CPU ms | lll_f64: ok/n, exact-reduced, med wall ms, med CPU ms |
|:--|--:|--:|--:|--:|:--|:--|:--|
| negative_control | 3 | 112 | 144 | 109 | 0/8, 0/8, 6.2, 6.2 | 0/8, 8/8, 31.0, 31.0 | 0/8, 0/8, 0.1, 0.1 |
| negative_control | 4 | 112 | 144 | 113 | 0/8, 0/8, 12.3, 12.2 | 0/8, 8/8, 109, 106 | 0/8, 0/8, 0.2, 0.2 |
| negative_control | 5 | 112 | 144 | 116 | 0/8, 0/8, 40.5, 39.6 | 0/8, 8/8, 609, 601 | 0/8, 0/8, 0.2, 0.2 |
| primary | 3 | 120 | 136 | 109 | 0/8, 0/8, 5.8, 5.8 | 0/8, 8/8, 22.9, 22.9 | 0/8, 0/8, 0.1, 0.1 |
| primary | 3 | 124 | 132 | 109 | 0/8, 8/8, 4.8, 4.8 | 0/8, 8/8, 22.7, 22.5 | 0/8, 0/8, 0.1, 0.1 |
| primary | 3 | 128 | 128 | 109 | 0/8, 0/8, 5.4, 5.4 | 0/8, 8/8, 24.4, 24.1 | 0/8, 0/8, 0.1, 0.1 |
| primary | 3 | 132 | 124 | 109 | 0/8, 0/8, 10.9, 10.8 | 0/8, 8/8, 27.3, 26.7 | 0/8, 0/8, 0.1, 0.1 |
| primary | 3 | 136 | 120 | 109 | 0/8, 0/8, 14.8, 14.7 | 0/8, 8/8, 32.4, 32.2 | 0/8, 0/8, 0.1, 0.1 |
| primary | 3 | 140 | 116 | 109 | 0/8, 0/8, 18.7, 18.7 | 0/8, 8/8, 41.6, 41.3 | 0/8, 0/8, 0.1, 0.1 |
| primary | 3 | 144 | 112 | 109 | 0/8, 0/8, 21.3, 21.1 | 0/8, 8/8, 39.5, 38.8 | 0/8, 0/8, 0.1, 0.1 |
| primary | 4 | 120 | 136 | 113 | 0/8, 0/8, 10.0, 9.5 | 0/8, 8/8, 90.3, 87.5 | 0/8, 0/8, 0.1, 0.1 |
| primary | 4 | 124 | 132 | 113 | 0/8, 0/8, 13.7, 13.7 | 0/8, 8/8, 121, 121 | 0/8, 0/8, 0.2, 0.2 |
| primary | 4 | 128 | 128 | 113 | 0/8, 0/8, 11.2, 10.9 | 0/8, 8/8, 114, 112 | 0/8, 0/8, 0.1, 0.1 |
| primary | 4 | 132 | 124 | 113 | 0/8, 0/8, 17.8, 17.3 | 0/8, 8/8, 108, 107 | 0/8, 0/8, 0.1, 0.1 |
| primary | 4 | 136 | 120 | 113 | 0/8, 0/8, 21.0, 21.0 | 0/8, 8/8, 125, 125 | 0/8, 0/8, 0.1, 0.1 |
| primary | 4 | 140 | 116 | 113 | 0/8, 0/8, 28.8, 28.6 | 0/8, 8/8, 146, 145 | 0/8, 0/8, 0.1, 0.1 |
| primary | 4 | 144 | 112 | 113 | 0/8, 0/8, 36.2, 36.2 | 8/8, 8/8, 171, 171 | 0/8, 0/8, 0.1, 0.1 |
| primary | 5 | 120 | 136 | 116 | 0/8, 0/8, 42.1, 40.7 | 0/8, 8/8, 699, 686 | 0/8, 0/8, 0.2, 0.2 |
| primary | 5 | 124 | 132 | 116 | 0/8, 0/8, 36.9, 36.9 | 0/8, 8/8, 746, 734 | 0/8, 0/8, 0.2, 0.2 |
| primary | 5 | 128 | 128 | 116 | 0/8, 0/8, 41.6, 41.6 | 0/8, 8/8, 445, 444 | 0/8, 0/8, 0.2, 0.2 |
| primary | 5 | 132 | 124 | 116 | 0/8, 0/8, 44.0, 43.8 | 0/8, 8/8, 535, 532 | 0/8, 0/8, 0.2, 0.2 |
| primary | 5 | 136 | 120 | 116 | 0/8, 0/8, 49.3, 49.2 | 0/8, 8/8, 632, 621 | 0/8, 0/8, 0.2, 0.2 |
| primary | 5 | 140 | 116 | 116 | 0/8, 0/8, 50.8, 50.8 | 8/8, 8/8, 1106, 1099 | 0/8, 0/8, 0.2, 0.2 |
| primary | 5 | 144 | 112 | 116 | 0/8, 0/8, 56.0, 56.1 | 8/8, 8/8, 662, 654 | 0/8, 0/8, 0.2, 0.2 |

### Synthetic 512-bit (8 distinct seeded N per cell)

| role | m | k known | u unknown | finite thm bits | lll_hp: ok/n, exact-reduced, med wall ms, med CPU ms | compress: ok/n, exact-reduced, med wall ms, med CPU ms | lll_f64: ok/n, exact-reduced, med wall ms, med CPU ms |
|:--|--:|--:|--:|--:|:--|:--|:--|
| synthetic_negative_control | 3 | 112 | 144 | 109 | 0/8, 2/8, 7.4, 6.6 | 0/8, 8/8, 29.9, 23.1 | 0/8, 0/8, 0.1, 0.1 |
| synthetic_negative_control | 4 | 112 | 144 | 113 | 0/8, 0/8, 10.4, 10.4 | 0/8, 8/8, 97.5, 96.3 | 0/8, 0/8, 0.1, 0.1 |
| synthetic_negative_control | 5 | 112 | 144 | 116 | 0/8, 0/8, 40.5, 40.5 | 0/8, 8/8, 545, 536 | 0/8, 0/8, 0.3, 0.2 |
| synthetic_primary | 3 | 120 | 136 | 109 | 0/8, 2/8, 5.4, 5.4 | 0/8, 8/8, 24.0, 23.0 | 0/8, 0/8, 0.1, 0.1 |
| synthetic_primary | 3 | 124 | 132 | 109 | 0/8, 0/8, 5.4, 5.3 | 0/8, 8/8, 22.4, 22.4 | 0/8, 0/8, 0.1, 0.1 |
| synthetic_primary | 3 | 128 | 128 | 109 | 0/8, 2/8, 5.5, 5.5 | 0/8, 8/8, 22.8, 22.8 | 0/8, 0/8, 0.1, 0.1 |
| synthetic_primary | 3 | 132 | 124 | 109 | 0/8, 0/8, 9.3, 9.3 | 0/8, 8/8, 26.4, 26.4 | 0/8, 0/8, 0.1, 0.1 |
| synthetic_primary | 3 | 136 | 120 | 109 | 0/8, 0/8, 13.6, 13.6 | 0/8, 8/8, 30.6, 30.5 | 0/8, 0/8, 0.1, 0.1 |
| synthetic_primary | 3 | 140 | 116 | 109 | 0/8, 0/8, 19.5, 19.5 | 0/8, 8/8, 36.9, 36.8 | 0/8, 0/8, 0.1, 0.1 |
| synthetic_primary | 3 | 144 | 112 | 109 | 0/8, 0/8, 21.7, 21.7 | 0/8, 8/8, 41.4, 40.5 | 0/8, 0/8, 0.1, 0.1 |
| synthetic_primary | 4 | 120 | 136 | 113 | 0/8, 0/8, 10.7, 10.7 | 0/8, 8/8, 89.6, 87.0 | 0/8, 0/8, 0.1, 0.1 |
| synthetic_primary | 4 | 124 | 132 | 113 | 0/8, 0/8, 10.7, 10.7 | 0/8, 8/8, 85.9, 85.3 | 0/8, 0/8, 0.1, 0.1 |
| synthetic_primary | 4 | 128 | 128 | 113 | 0/8, 0/8, 11.2, 11.2 | 0/8, 8/8, 101, 100 | 0/8, 0/8, 0.1, 0.1 |
| synthetic_primary | 4 | 132 | 124 | 113 | 0/8, 0/8, 18.2, 18.2 | 0/8, 8/8, 99.1, 99.0 | 0/8, 0/8, 0.1, 0.1 |
| synthetic_primary | 4 | 136 | 120 | 113 | 0/8, 0/8, 25.3, 24.9 | 0/8, 8/8, 126, 125 | 0/8, 0/8, 0.1, 0.1 |
| synthetic_primary | 4 | 140 | 116 | 113 | 0/8, 0/8, 31.9, 31.9 | 0/8, 8/8, 152, 152 | 0/8, 0/8, 0.1, 0.1 |
| synthetic_primary | 4 | 144 | 112 | 113 | 0/8, 0/8, 35.7, 35.6 | 8/8, 8/8, 174, 172 | 0/8, 0/8, 0.1, 0.1 |
| synthetic_primary | 5 | 120 | 136 | 116 | 0/8, 0/8, 47.6, 47.5 | 0/8, 8/8, 688, 683 | 0/8, 0/8, 0.2, 0.2 |
| synthetic_primary | 5 | 124 | 132 | 116 | 0/8, 0/8, 43.0, 42.9 | 0/8, 8/8, 699, 689 | 0/8, 0/8, 0.2, 0.2 |
| synthetic_primary | 5 | 128 | 128 | 116 | 0/8, 0/8, 43.2, 43.3 | 0/8, 8/8, 403, 402 | 0/8, 0/8, 0.2, 0.2 |
| synthetic_primary | 5 | 132 | 124 | 116 | 0/8, 0/8, 44.3, 43.7 | 0/8, 8/8, 484, 482 | 0/8, 0/8, 0.2, 0.2 |
| synthetic_primary | 5 | 136 | 120 | 116 | 0/8, 0/8, 46.5, 46.5 | 0/8, 8/8, 650, 642 | 0/8, 0/8, 0.2, 0.2 |
| synthetic_primary | 5 | 140 | 116 | 116 | 0/8, 0/8, 51.2, 51.0 | 5/8, 8/8, 955, 951 | 0/8, 0/8, 0.2, 0.2 |
| synthetic_primary | 5 | 144 | 112 | 116 | 0/8, 0/8, 62.7, 60.3 | 8/8, 8/8, 828, 815 | 0/8, 0/8, 0.2, 0.2 |

### Supplementary edge scan (NOT preregistered), synthetic 512-bit

| role | m | k known | u unknown | finite thm bits | lll_hp: ok/n, exact-reduced, med wall ms, med CPU ms | compress: ok/n, exact-reduced, med wall ms, med CPU ms | lll_f64: ok/n, exact-reduced, med wall ms, med CPU ms |
|:--|--:|--:|--:|--:|:--|:--|:--|
| edge_scan | 3 | 138 | 118 | 109 | 0/8, 0/8, 16.6, 16.5 | 0/8, 8/8, 36.1, 35.4 | 0/8, 0/8, 0.1, 0.1 |
| edge_scan | 3 | 142 | 114 | 109 | 0/8, 0/8, 18.6, 18.4 | 0/8, 8/8, 36.0, 35.8 | 0/8, 0/8, 0.1, 0.1 |
| edge_scan | 3 | 146 | 110 | 109 | 0/8, 0/8, 23.7, 23.6 | 0/8, 8/8, 39.0, 38.7 | 0/8, 0/8, 0.1, 0.1 |
| edge_scan | 3 | 148 | 108 | 109 | 0/8, 0/8, 26.0, 25.9 | 8/8, 8/8, 41.7, 41.7 | 0/8, 0/8, 0.1, 0.1 |
| edge_scan | 3 | 152 | 104 | 109 | 0/8, 0/8, 35.6, 35.5 | 8/8, 8/8, 47.6, 47.5 | 0/8, 0/8, 0.1, 0.1 |
| edge_scan | 3 | 156 | 100 | 109 | 0/8, 0/8, 42.7, 40.1 | 8/8, 8/8, 65.6, 64.0 | 0/8, 0/8, 0.1, 0.1 |
| edge_scan | 3 | 160 | 96 | 109 | 0/8, 0/8, 41.8, 41.8 | 8/8, 8/8, 63.1, 63.1 | 0/8, 0/8, 0.1, 0.1 |
| edge_scan | 4 | 138 | 118 | 113 | 0/8, 0/8, 27.4, 27.4 | 0/8, 8/8, 135, 134 | 0/8, 0/8, 0.1, 0.1 |
| edge_scan | 4 | 142 | 114 | 113 | 0/8, 0/8, 36.1, 36.0 | 0/8, 8/8, 164, 157 | 0/8, 0/8, 0.1, 0.1 |
| edge_scan | 4 | 146 | 110 | 113 | 0/8, 0/8, 40.9, 40.4 | 8/8, 8/8, 216, 214 | 0/8, 0/8, 0.1, 0.1 |
| edge_scan | 4 | 148 | 108 | 113 | 0/8, 0/8, 49.7, 48.8 | 8/8, 8/8, 234, 232 | 0/8, 0/8, 0.1, 0.1 |
| edge_scan | 4 | 152 | 104 | 113 | 0/8, 0/8, 83.9, 83.9 | 8/8, 8/8, 293, 280 | 0/8, 0/8, 0.2, 0.2 |
| edge_scan | 4 | 156 | 100 | 113 | 0/8, 0/8, 84.3, 83.0 | 8/8, 8/8, 275, 274 | 0/8, 0/8, 0.2, 0.2 |
| edge_scan | 4 | 160 | 96 | 113 | 0/8, 0/8, 91.9, 91.0 | 8/8, 8/8, 391, 386 | 0/8, 0/8, 0.1, 0.1 |
| edge_scan | 5 | 138 | 118 | 116 | 0/8, 0/8, 51.5, 50.3 | 0/8, 8/8, 658, 655 | 0/8, 0/8, 0.2, 0.2 |
| edge_scan | 5 | 142 | 114 | 116 | 0/8, 0/8, 56.2, 55.5 | 8/8, 8/8, 987, 983 | 0/8, 0/8, 0.2, 0.2 |
| edge_scan | 5 | 146 | 110 | 116 | 0/8, 0/8, 76.6, 72.3 | 8/8, 8/8, 831, 830 | 0/8, 0/8, 0.2, 0.2 |
| edge_scan | 5 | 148 | 108 | 116 | 0/8, 0/8, 85.3, 85.1 | 8/8, 8/8, 1117, 1102 | 0/8, 0/8, 0.2, 0.2 |
| edge_scan | 5 | 152 | 104 | 116 | 0/8, 0/8, 144, 143 | 8/8, 8/8, 1237, 1235 | 0/8, 0/8, 0.3, 0.3 |
| edge_scan | 5 | 156 | 100 | 116 | 0/8, 0/8, 214, 212 | 8/8, 8/8, 1400, 1389 | 0/8, 0/8, 0.2, 0.2 |
| edge_scan | 5 | 160 | 96 | 116 | 0/8, 0/8, 284, 284 | 8/8, 8/8, 1348, 1340 | 0/8, 0/8, 0.2, 0.2 |

### Literal card k values (k counts known bits of a 256-bit p; k > 256 is undefined)

| role | m | k known | u unknown | finite thm bits | lll_hp: ok/n, exact-reduced, med wall ms, med CPU ms | compress: ok/n, exact-reduced, med wall ms, med CPU ms | lll_f64: ok/n, exact-reduced, med wall ms, med CPU ms |
|:--|--:|--:|--:|--:|:--|:--|:--|
| literal_card | 3 | 240 | 16 | 109 | 0/1, 0/1, 79.2, 79.1 | 1/1, 1/1, 137, 137 | 0/1, 0/1, 0.1, 0.1 |
| literal_card | 3 | 248 | 8 | 109 | 1/1, 0/1, 76.5, 72.8 | 1/1, 1/1, 170, 148 | 0/1, 0/1, 0.0, 0.0 |
| literal_card | 3 | 252 | 4 | 109 | 1/1, 0/1, 80.8, 80.7 | 1/1, 1/1, 148, 148 | 0/1, 0/1, 0.0, 0.0 |
| literal_card | 3 | 256 | 0 | 109 | 1/1, 0/1, 110, 110 | 1/1, 1/1, 242, 242 | 0/1, 0/1, 0.0, 0.0 |
| literal_card | 3 | 260 | - | - | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 |
| literal_card | 3 | 264 | - | - | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 |
| literal_card | 3 | 268 | - | - | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 |
| literal_card | 3 | 272 | - | - | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 |
| literal_card | 4 | 240 | 16 | 113 | 0/1, 0/1, 383, 382 | 1/1, 1/1, 557, 557 | 0/1, 0/1, 0.1, 0.1 |
| literal_card | 4 | 248 | 8 | 113 | 0/1, 0/1, 406, 404 | 1/1, 1/1, 640, 632 | 0/1, 0/1, 0.1, 0.1 |
| literal_card | 4 | 252 | 4 | 113 | 0/1, 0/1, 421, 420 | 1/1, 1/1, 803, 760 | 0/1, 0/1, 0.0, 0.0 |
| literal_card | 4 | 256 | 0 | 113 | 0/1, 0/1, 471, 468 | 1/1, 1/1, 631, 630 | 0/1, 0/1, 0.0, 0.0 |
| literal_card | 4 | 260 | - | - | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 |
| literal_card | 4 | 264 | - | - | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 |
| literal_card | 4 | 268 | - | - | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 |
| literal_card | 4 | 272 | - | - | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 |
| literal_card | 5 | 240 | 16 | 116 | 0/1, 0/1, 1066, 1055 | 1/1, 1/1, 3357, 3342 | 0/1, 0/1, 0.3, 0.3 |
| literal_card | 5 | 248 | 8 | 116 | 0/1, 0/1, 1231, 1223 | 1/1, 1/1, 3281, 3261 | 0/1, 0/1, 0.0, 0.0 |
| literal_card | 5 | 252 | 4 | 116 | 0/1, 0/1, 1203, 1202 | 1/1, 1/1, 3367, 3345 | 0/1, 0/1, 0.0, 0.0 |
| literal_card | 5 | 256 | 0 | 116 | 0/1, 0/1, 1239, 1238 | 1/1, 1/1, 4602, 4584 | 0/1, 0/1, 0.0, 0.0 |
| literal_card | 5 | 260 | - | - | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 |
| literal_card | 5 | 264 | - | - | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 |
| literal_card | 5 | 268 | - | - | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 |
| literal_card | 5 | 272 | - | - | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 | 0/1, 0/1, -, - undefined_k_exceeds_bits_of_px1 |

### POST-HOC positive control, small synthetic moduli (seeds_addendum.json)

| role | m | k known | u unknown | finite thm bits | lll_hp: ok/n, exact-reduced, med wall ms, med CPU ms | compress: ok/n, exact-reduced, med wall ms, med CPU ms | lll_f64: ok/n, exact-reduced, med wall ms, med CPU ms |
|:--|--:|--:|--:|--:|:--|:--|:--|
| positive_control_small | 3 | 46 | 18 | 26.4 | 3/3, 3/3, 15.2, 15.1 | 3/3, 3/3, 12.4, 12.4 | 3/3, 0/3, 0.1, 0.1 |
| positive_control_small | 3 | 64 | 32 | 40.4 | 3/3, 3/3, 18.0, 18.0 | 3/3, 3/3, 26.2, 26.2 | 0/3, 0/3, 0.1, 0.1 |
| positive_control_small | 3 | 82 | 46 | 53.6 | 3/3, 3/3, 19.8, 19.8 | 3/3, 3/3, 18.0, 18.0 | 0/3, 0/3, 0.1, 0.1 |
| positive_control_small | 3 | 119 | 73 | 81.0 | 3/3, 3/3, 28.4, 26.4 | 3/3, 3/3, 32.3, 32.3 | 0/3, 0/3, 0.1, 0.1 |
| positive_control_small | 4 | 45 | 19 | 27.5 | 3/3, 3/3, 71.1, 63.9 | 3/3, 3/3, 38.8, 38.5 | 3/3, 0/3, 0.3, 0.3 |
| positive_control_small | 4 | 62 | 34 | 42.0 | 3/3, 3/3, 57.1, 56.7 | 3/3, 3/3, 42.4, 41.9 | 0/3, 0/3, 0.2, 0.2 |
| positive_control_small | 4 | 80 | 48 | 55.7 | 3/3, 3/3, 63.8, 63.5 | 3/3, 3/3, 76.6, 76.3 | 0/3, 0/3, 0.2, 0.2 |
| positive_control_small | 4 | 116 | 76 | 84.1 | 0/3, 0/3, 71.4, 71.2 | 3/3, 3/3, 118, 118 | 0/3, 0/3, 0.2, 0.2 |

### H1 at full size (synthetic 1024/2048-bit N; RSA-1024/RSA-2048 challenge digits not available offline)

| role | m | k | u | arm | rep | status | exact-reduced | recovered p | reduce wall ms | reduce CPU ms | max entry bits before->after |
|:--|--:|--:|--:|:--|--:|:--|:--|:--|--:|--:|:--|
| h1_1024 | 4 | 240 | 272 | lll_hp | 0 | ok | False | False | 212 | 212 | 4093->7182 |
| h1_1024 | 4 | 240 | 272 | compress | 0 | ok | True | False | 303 | 303 | 4093->2298 |
| h1_1024 | 4 | 240 | 272 | lll_f64 | 0 | ok | False | False | 0.1 | 0.1 | 4093->4093 |
| h1_1024 | 4 | 240 | 272 | lll_hp | 1 | ok | False | False | 357 | 356 | 4093->8741 |
| h1_1024 | 4 | 240 | 272 | compress | 1 | ok | True | False | 354 | 354 | 4093->2298 |
| h1_1024 | 4 | 240 | 272 | lll_f64 | 1 | ok | False | False | 0.1 | 0.1 | 4093->4093 |
| h1_1024 | 4 | 240 | 272 | lll_hp | 2 | ok | False | False | 160 | 158 | 4095->8147 |
| h1_1024 | 4 | 240 | 272 | compress | 2 | ok | True | False | 311 | 310 | 4095->2301 |
| h1_1024 | 4 | 240 | 272 | lll_f64 | 2 | ok | False | False | 0.1 | 0.1 | 4095->4095 |
| h1_1024 | 4 | 312 | 200 | lll_hp | 0 | ok | False | False | 382 | 381 | 4093->7538 |
| h1_1024 | 4 | 312 | 200 | compress | 0 | ok | True | True | 1595 | 1588 | 4093->2044 |
| h1_1024 | 4 | 312 | 200 | lll_f64 | 0 | ok | False | False | 0.1 | 0.1 | 4093->4093 |
| h1_1024 | 4 | 312 | 200 | lll_hp | 1 | ok | False | False | 376 | 376 | 4093->9171 |
| h1_1024 | 4 | 312 | 200 | compress | 1 | ok | True | True | 1614 | 1598 | 4093->2042 |
| h1_1024 | 4 | 312 | 200 | lll_f64 | 1 | ok | False | False | 0.1 | 0.1 | 4093->4093 |
| h1_1024 | 4 | 312 | 200 | lll_hp | 2 | ok | False | False | 151 | 151 | 4095->8791 |
| h1_1024 | 4 | 312 | 200 | compress | 2 | ok | True | True | 2124 | 2120 | 4095->2047 |
| h1_1024 | 4 | 312 | 200 | lll_f64 | 2 | ok | False | False | 0.1 | 0.1 | 4095->4095 |
| h1_2048 | 4 | 496 | 528 | lll_hp | 0 | ok | False | False | 665 | 665 | 8189->19500 |
| h1_2048 | 4 | 496 | 528 | compress | 0 | ok | True | False | 1225 | 1224 | 8189->4473 |
| h1_2048 | 4 | 496 | 528 | lll_f64 | 0 | ok | False | False | 0.1 | 0.1 | 8189->8189 |
| h1_2048 | 4 | 496 | 528 | lll_hp | 1 | ok | False | False | 547 | 547 | 8189->16995 |
| h1_2048 | 4 | 496 | 528 | compress | 1 | ok | True | False | 1188 | 1188 | 8189->4473 |
| h1_2048 | 4 | 496 | 528 | lll_f64 | 1 | ok | False | False | 0.1 | 0.1 | 8189->8189 |
| h1_2048 | 4 | 496 | 528 | lll_hp | 2 | ok | False | False | 627 | 626 | 8191->17002 |
| h1_2048 | 4 | 496 | 528 | compress | 2 | ok | True | False | 1211 | 1210 | 8191->4473 |
| h1_2048 | 4 | 496 | 528 | lll_f64 | 2 | ok | False | False | 0.1 | 0.1 | 8191->8191 |
| h1_2048 | 4 | 584 | 440 | lll_hp | 0 | ok | False | False | 265 | 264 | 8189->16534 |
| h1_2048 | 4 | 584 | 440 | compress | 0 | ok | True | True | 6541 | 6515 | 8189->4094 |
| h1_2048 | 4 | 584 | 440 | lll_f64 | 0 | ok | False | False | 0.1 | 0.1 | 8189->8189 |
| h1_2048 | 4 | 584 | 440 | lll_hp | 1 | ok | False | False | 570 | 568 | 8189->13297 |
| h1_2048 | 4 | 584 | 440 | compress | 1 | ok | True | True | 6861 | 6733 | 8189->4092 |
| h1_2048 | 4 | 584 | 440 | lll_f64 | 1 | ok | False | False | 0.1 | 0.1 | 8189->8189 |
| h1_2048 | 4 | 584 | 440 | lll_hp | 2 | ok | False | False | 596 | 596 | 8191->14450 |
| h1_2048 | 4 | 584 | 440 | compress | 2 | ok | True | True | 6685 | 6639 | 8191->4095 |
| h1_2048 | 4 | 584 | 440 | lll_f64 | 2 | ok | False | False | 0.1 | 0.1 | 8191->8191 |
| h1_2048 | 5 | 496 | 528 | lll_hp | 0 | ok | False | False | 1392 | 1388 | 10236->20750 |
| h1_2048 | 5 | 496 | 528 | compress | 0 | ok | True | False | 16653 | 16609 | 10236->5529 |
| h1_2048 | 5 | 496 | 528 | lll_f64 | 0 | ok | False | False | 0.1 | 0.1 | 10236->10236 |
| h1_2048 | 5 | 496 | 528 | lll_hp | 1 | ok | False | False | 1553 | 1533 | 10236->20721 |
| h1_2048 | 5 | 496 | 528 | compress | 1 | ok | True | False | 15855 | 15769 | 10236->5530 |
| h1_2048 | 5 | 496 | 528 | lll_f64 | 1 | ok | False | False | 0.1 | 0.1 | 10236->10236 |
| h1_2048 | 5 | 496 | 528 | lll_hp | 2 | ok | False | False | 1362 | 1361 | 10239->20733 |
| h1_2048 | 5 | 496 | 528 | compress | 2 | ok | True | False | 16715 | 16654 | 10239->5529 |
| h1_2048 | 5 | 496 | 528 | lll_f64 | 2 | ok | False | False | 0.1 | 0.1 | 10239->10239 |
| h1_2048 | 5 | 584 | 440 | lll_hp | 0 | ok | False | False | 1650 | 1644 | 10236->22156 |
| h1_2048 | 5 | 584 | 440 | compress | 0 | ok | True | True | 27353 | 27105 | 10236->5117 |
| h1_2048 | 5 | 584 | 440 | lll_f64 | 0 | ok | False | False | 0.1 | 0.1 | 10236->10236 |
| h1_2048 | 5 | 584 | 440 | lll_hp | 1 | ok | False | False | 1607 | 1598 | 10236->21152 |
| h1_2048 | 5 | 584 | 440 | compress | 1 | ok | True | True | 27640 | 27307 | 10236->5115 |
| h1_2048 | 5 | 584 | 440 | lll_f64 | 1 | ok | False | False | 0.1 | 0.1 | 10236->10236 |
| h1_2048 | 5 | 584 | 440 | lll_hp | 2 | ok | False | False | 1595 | 1561 | 10239->21166 |
| h1_2048 | 5 | 584 | 440 | compress | 2 | ok | True | True | 52113 | 51387 | 10239->5119 |
| h1_2048 | 5 | 584 | 440 | lll_f64 | 2 | ok | False | False | 0.2 | 0.2 | 10239->10239 |

### Speed: lll_compress vs lll_reduce_hp where both return Ok (public RSA-155 + synthetic 512-bit, all cells)

| m | dim | median hp ms | median compress ms | median ratio compress/hp |
|--:|--:|--:|--:|--:|
| 3 | 7 | 15.4 | 34.0 | 2.2 |
| 4 | 9 | 25.5 | 135 | 5.3 |
| 5 | 11 | 50.8 | 705 | 12.6 |

## Commands and exit codes

- `cargo check --lib` 0 (start); `python3 make_seeds.py` 0 (594 cells, 1782 reductions; sha256 in `seeds.sha256`); `python3 make_seeds_addendum.py` 0.
- `cargo build --release --bin coprsa_panel` 0; `coprsa_panel run --seeds seeds.json --out results.jsonl --timeout-secs 600` 0 (04:07:29-04:16 UTC); `coprsa_panel run --seeds seeds_addendum.json --out results_addendum.jsonl` 0.
- `python3 h3_fplll.py` 0 (needs `pip install fpylll cysignals`, both 0).
- `cargo test --lib -- cryptanalysis::lattice:: factoring::rsa_attacks::` (debug) 0: 27 passed, 1 ignored. `cargo test --release --lib -- cryptanalysis::lattice:: factoring::rsa_attacks::` 0: 28 passed (before the `#[ignore]` was added). `cargo test --release --lib -- --ignored compress_handles --nocapture` 0: 1 passed (17.5 s).
- `rustfmt --check` on the three edited source files 0; `cargo clippy --lib --bin coprsa_panel` 0 with no warning in the edited files (18 pre-existing lib warnings elsewhere).
- After the last panel run two cosmetic edits were made to `coprsa_panel.rs` (a clippy `op_ref` fix and removal of an unused import); the measured binary (`panel_binary.sha256`) is the build before them, semantically identical.
