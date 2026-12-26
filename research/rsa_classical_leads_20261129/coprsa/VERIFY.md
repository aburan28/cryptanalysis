# LEAD-3 COPRSA: independent verification notes

**local development check, not a benchmark record, [pcc:unverified]**

- Verifier: an adversarial subagent of session `session_01AXUKfTMFu4ffewxzax273n`, 2026-11-29 04:40-05:00 UTC, in the same 4-core container. Another agent was compiling during the whole check (load average 4-6), so every wall and CPU time below carries that noise.
- Scope: re-derive the COPRSA numbers in `RESULTS.md` from the raw files, re-run a subset of the panel, cross-check with an independent implementation, and review the code for answer leaks and inexact verification. I edited no file except this one. Nothing was committed. The verifier made no network connections: the build log shows no crate downloads, and the scripts use only local files and in-process fpylll. Inputs were RSA-155 (public) and synthetic semiprimes from seeds.
- Verifier scratch files are under `/tmp/claude-0/-home-user/133cecb8-4534-518e-a915-a323fa08121d/scratchpad/v/` and are not durable.

## Seeds

- The implementer's `seeds.json` hashes to sha256 `be417b05…5b53d18`, which matches `seeds.sha256`. Its mtime is 03:16:46, before the first panel run (v1, about 03:2x) and before the final run (04:07:29). `seeds_addendum.json` matches `seeds_addendum.sha256`; the addendum calls itself post-hoc.
- Verifier subset `seeds_verify_subset.json` (sha256 `4b3a9ee0…46a52bf4e9`) was written at 04:42:22, before the re-run. It holds 109 cells and 327 reductions, copied verbatim from `seeds.json`, so no new randomness is drawn. Its selection:
  - RSA-155 primary and negative cells, replicates 0-1.
  - Synthetic primary and negative cells: m = 4, 5; k = 144, 140, 112; replicates 0-3.
  - Edge scan: m = 3, k = 148, 146.
  - Literal-card cells: k = 240, 256, 260.
  - All h1_1024 cells, and the h1_2048 cells with m = 4.
- Verifier `seeds_verify_hp.json` (sha256 `b72ba2a3…4e50a4de1`) was written before use. Base seed `c0ffee5eed2026b9`. Streams `coprsa-verify/2048/inst/0` and `coprsa-verify/1024/inst/0`. PRNG is Python `random.Random`, seeded by the first 8 bytes of SHA-256(policy|base|stream).

## (a) Numbers in RESULTS.md against the raw results and a re-run

All checks below were recomputed by my own scripts, not by `analyze.py`.

| check | RESULTS.md | recomputed from raw file | agrees |
|:--|:--|:--|:--|
| records in `results.jsonl`, against the manifest | 1782 | 1782; 0 missing, 0 extra, 0 duplicates; 1746 `ok` + 36 `undefined_k_exceeds_bits_of_p` | yes |
| exact-reduced outputs at N of 511-512 bits (564 per arm) | compress 564, hp 14, f64 0 | compress 564, hp 14, f64 0 | yes |
| negative control k = 112 | 0/144 | 0/144 | yes |
| 1024/2048-bit negatives (u = 272, 528) | 0/27 | 0/27 | yes |
| any success at u ≥ 120, N ≤ 512 bits | none | 0 | yes |
| RSA-155 reach, compress, m = 3/4/5 (all replicates) | none of 112..136 / 112 / 116 | none / 112 / 116 | yes |
| synthetic reach, all replicates (any replicate), m = 3/4/5 | 108 / 112 / 114 (116 in 5/8) | 108 / 112 / 114 (116 in 5/8) | yes |
| finite (m, t = m) bound | 108.9 / 113.0 / 115.7 | 108.94 / 113.07 / 115.71, from the raw field and re-derived by hand from the determinant condition | yes |
| gap to N^(1/4) = 127.93 at m = 5 | 11.9 / 13.9 | 11.93 / 13.93 | yes |
| median wall hp / compress (ms) and median paired ratio, 512-bit, m = 3/4/5 | 15.4/34.0 (2.2), 25.5/135 (5.3), 50.8/705 (12.6) | 15.4/34.0 (2.24), 25.5/134.5 (5.34), 50.8/705.0 (12.6); 188 pairs per m | yes; see note N4 |
| H1 2048-bit m = 4, compress wall (ms) | 6541, 6861, 6685 | 6541, 6861, 6685 | yes |
| H1 2048-bit m = 4, hp wall (ms) | 265, 570, 596 | 265, 570, 596 | yes |
| H1 2048-bit m = 5, compress wall (ms) | 27353, 27640, 52113 | same | yes |
| H1 1024-bit m = 4, compress wall (ms) | 1595, 1614, 2124 | same | yes |
| successes where the true p does not match | (claimed 0) | 0, in both the main panel and the addendum | yes |
| addendum recoveries: hp / compress / f64 | 21/24, 24/24, 6/24 | 21, 24, 6 of 24 | yes |
| v1 (first compress) records | 1732, one 600 s timeout at 2048-bit | 1732; one timeout, `h1_2048:coprsa/2048/4/584/0` compress; the only success difference from the final run is that cell | yes |
| H3 fplll vs compress medians (ms) | 0.42/1.26/3.41 vs 40/170/714; 5.2 vs 1525; 12.4 vs 6430; 39.6 vs 27497; 262 vs 95850 | 0.42/1.26/3.41 vs 40.1/170.2/713.9; 5.18 vs 1525; 12.35 vs 6430; 39.6 vs 27497; 262 vs 95850 (ratios 96/135/210/294/521/694/366) | yes |
| fplll A/A (F1 vs F2 medians) | within 0.05-0.9 ms | the largest difference is RSA-155 m = 5: 2.97 vs 3.87 ms | yes |

**Re-run with the measured binary.** I re-ran the subset with `target/release/coprsa_panel`, whose sha256 `cf6d58fe…31aa90` matches `panel_binary.sha256`. Exit code 0; 96.5 s real, 83.7 s user, 1.3 s sys.

- All 327 reductions reproduce the original records exactly in these fields: `status`, `success`, `lll_reduced_exact`, `max_entry_bits_after`, `b0_log2`, `volume_preserved`, `matches_true_p`, `unknown_bits` and `lattice_dim`. There are 0 mismatches.
- Negative controls in the subset: 0 recoveries.
- Compress wall time, re-run against original, median ratio 1.03 (range 0.61-1.91; the host was loaded).
- 2048-bit m = 4 compress: 6975 / 7092 / 6615 ms wall and 6585 / 6631 / 6595 ms CPU, exact-reduced, recovered 3/3.
- 2048-bit m = 4 hp: 260 / 566 / 601 ms, not reduced, 0/3.

**Re-run with a fresh build of the current tree.** I built the current working tree with `CARGO_TARGET_DIR=<scratch> cargo build --release --bin coprsa_panel` (exit 0, 6 min 01 s; the binary's sha256 is `92e32b63…6558f0`, different from the measured one) and re-ran the same 327-reduction subset. Exit code 0; 90.4 s real, 83.7 s user. Result: 0 mismatches against `results.jsonl` in the same deterministic fields. The source edits made after the measured binary was built therefore did not change behaviour on these cells.

## (b) COPRSA-specific checks

1. **A success is only counted after p·q = N.** Three things show this:
   - `coppersmith_recover_from_reduced` reports a factor only through `set_factor`, which calls `verified_pair`. That function requires `n mod p = 0` and `p·q == n`.
   - The panel child then recomputes `a*b == n` on the attack's own output, so `success` is the same as `verified_pq_eq_n` in all 1782 records.
   - The attack receives only `n`, `p_high = p >> u` and `u`. The true p is used only in `matches_true_p`, after the fact.

   I found no leak path in `rsa_attacks.rs` or `coprsa_panel.rs`. Limitation: the raw records store only booleans, not the recovered p, so p·q = N cannot be re-checked from `results.jsonl` alone. I checked it independently instead (item 4).
2. **Negative controls.**
   - **The literal card control (k = 240) does not fail.** Compress recovers p at m = 3, 4 and 5 (3/3); hp and f64 fail. This is not a leak. k = 240 of a 256-bit p leaves 16 unknown bits. I recovered p by exhaustive search over all 2^16 candidates: 1 hit, 0.045 s wall, 0.021 s CPU. The card's control is ill-posed: it states the bound as "256 of 512", but the bound is about 128 known bits of a 256-bit p.
   - **The re-centred control (k = 112, 144 unknown bits, 16 beyond N^(1/4)) fails:** 0/144 in the original run, 0 in my subset, and 0/27 at the 1024/2048-bit negatives.
   - The re-centring is a deviation from the preregistered panel. It is disclosed, but the card has to be amended by the main session; this verifier does not decide that.
3. **The final verification in `lll_compress` is exact.**
   - `lll_compress` returns `Ok` only when `int_gs_is_reduced` passes. It uses Cohen Alg. 2.6.7: integral Gram determinants `d_i` and `λ_ij`, with exact divisions guaranteed by the algorithm.
   - Size reduction is checked as `2|λ_ij| ≤ d_{j+1}`. The Lovász condition is checked as `δ_den(d_{k+1}d_{k-1} + λ²) ≥ δ_num·d_k²`, with δ read once as ⌊0.99·2^53⌋/2^53.
   - Floats appear only in the heuristic profile and precision choice, never in the accept or reject test. `is_lll_reduced`, which the panel uses as an external certificate, is the same exact code.
   - Independently, on five fresh lattices (RSA-155 m = 3 u = 112, m = 4 u = 112, m = 5 u = 116; seeded synthetic 1024-bit m = 4 u = 200 and 2048-bit m = 4 u = 440), I checked the `lll_compress` output with Python `fractions.Fraction` Gram-Schmidt. Results:
     - All five are size-reduced and satisfy Lovász at that δ.
     - All five are the same lattice as the input: U = C·B⁻¹ is integral with |det U| = 1.
     - Blind recovery from row 0 with my own integer root finder gives p with p·q = N in 4/5. The exception is RSA-155 m = 3 u = 112, which is beyond the 108.9 bound, as expected.
4. **Independent reach cross-check (fpylll 0.6.4, δ = 0.99, my own lattice construction and root finder, accepting only N mod p = 0).** RSA-155 recovered at:
   - m = 3: u = 104 and 108; failed at 110 and 112.
   - m = 4: u = 110 and 112; failed at 114 and 116.
   - m = 5: u = 114 and 116; failed at 118, 120 and 144.

   These match the implementer's edges (m = 4: 112, m = 5: 116) and the finite bound.
5. **The public modulus is RSA-155.** N is the 155-digit, 512-bit RSA-155 value. p = 1026395928…1307779 (256 bits) and q = N/p = 1066034883…2808643 (256 bits). p·q = N holds by multiplication, and the factors are the published 1999 factorisation. The same constants appear in `coprsa_panel.rs`, `seeds.json` and `h3_fplll.py`. The "2048-bit" and "1024-bit" instances are synthetic and are labelled as synthetic.
6. **The hp baseline was not broken by the refactor.** I compiled HEAD's `lattice.rs` (`git show HEAD:`) and the working-tree `lattice.rs` side by side in an isolated crate and ran both on the five fresh lattices. The old and new `lll_reduce_hp` outputs are identical in 5/5 cases. Both return `Ok(())` with a basis that is not LLL-reduced:
   - entries grew 4095 → 9180 bits at 1024-bit N and 8190 → 17398 bits at 2048-bit N;
   - at RSA-155, maximum entries were 840, 1627 and 2632 bits against compress's 776, 1022 and 1278.

   So the "hp fails silently" finding is a property of HEAD's routine, not an artefact of the edit.

## Issues found

No number failed to reproduce. No success was counted without p·q = N. No re-centred negative control recovered. The verifier made no network connections: the build log shows no crate downloads, and the scripts use only local files and in-process fpylll.

Notes, none blocking in my reading. The main session decides the card questions.

- **N1 (preregistration).** The literal negative control k = 240 "passes": compress recovers p 3/3. The reason is that the card is ill-posed (16 unknown bits; exhaustive search finds p in 0.045 s), not a leak. The panel was re-centred on 128 known bits. That is a disclosed deviation from the frozen card, and the card should be amended by the main session before any citation.
- **N2 (H1 verdict wording).** RESULTS.md reports the H1 headline clause as "SUPPORTED" while the card's own falsification clause ("slower than `lll_reduce_hp` where both finish") triggers at 512-bit: compress is 2.2-12.6x slower. "Finish" was read as "returns an exactly reduced basis". That reading is defensible, because hp is exact-reduced in 14/564 reductions, but it is an interpretation. H1 should be cited as mixed, with both clauses stated, not as "supported".
- **N3 (provenance statement inaccurate).** The implementer's report says only two cosmetic edits to `coprsa_panel.rs` post-date the measured binary (built 04:07:08). In fact `rsa_attacks.rs` (mtime 04:19:06) and `lattice.rs` (04:29:42) were also modified after it. The fresh-build re-run shows identical results on 327 reductions, so this is a wording defect, not a result defect.
- **N4 (labelling).** The speed table "public RSA-155 + synthetic 512-bit, all cells" also includes the 12 literal-card cells with k ≤ 256 (188 pairs per m, not 184). Excluding them gives 14.8/33.6 (2.25x), 25.3/134.1 (5.41x) and 50.6/700.8 (12.7x) ms. This is immaterial.
- **N5 (missing file).** RESULTS.md lists `RESULTS_tables.md (all tables, generated)`, but that file does not exist. The tables are appended to RESULTS.md itself.
- **N6 (H3 provenance).** `h3_fplll.py` times compress through `scratchpad/compress_runner`, whose source is not in the repository; the binary was built 04:17, before the last `lattice.rs` edit. Its synthetic moduli come from `random.Random(7)`, not from a seed manifest, which departs from the seed policy. fplll's output is not checked for reducedness; it is accepted as the reference. The H3 ratios reproduce from `h3_fplll.json`, but I did not re-time fplll against compress. Dimension ≥ 80 was not run.
- **N7 (raw-record content).** `results.jsonl` stores the success booleans but not the recovered p. A third party cannot re-check p·q = N from the raw file. I covered this with the independent recomputation in (b) items 3-4.
- **N8 (not re-run).** I did not re-run the 2048-bit m = 5 cells, the dim-12 scramble probe, the cargo test suites or the fplll timing. My numbers are all from the local loaded host. There is no S3 store, `benchrec`, checkpoint, replay certificate or validator report.
