# VERIFY item 3 (COPRSA, Howgrave-Graham partial-p at dim 41, m = t = 20)

**Local development check, not a benchmark record, [pcc:unverified].** Independent adversarial verifier, 2026-11-29 08:38-08:58 UTC, loopback/no network, public RSA-155 and seeded synthetic moduli only. Read first: `../REPORT.md`, `../RED_TEAM.md`, `../LEAD-3-COPRSA-coppersmith-at-scale.md`. Implementer evidence: `item3/` and `suite/src/bin/coprsa_dim41.rs`. Nothing was committed, stashed, checked out or reset; the only file written under the repository is this one. My scratch work (scripts, my own `seeds.json`, outputs) is in `/tmp/claude-0/-home-user/133cecb8-4534-518e-a915-a323fa08121d/scratchpad/v3/`.

## Verdict: FAIL (narrow; one blocking item, every dim-41 core result reproduced)

The core claims reproduce: both dim-41 `lll_compress` outputs are exactly LLL-reduced bases of the original lattice (I re-checked with my own exact integer Gram-Schmidt), p is recovered blind with p*q = N, fplll takes 2.7 s / 3.7 s, `lll_reduce_hp` output is not reduced. The one blocking item is the **implied exponent (5.34-5.36), the dim-81 figure (about 38 h) and the sentence "the dim 7-21 fit the red team made (about 7.2) overstated it"**: they come from a dim-21 anchor that is not comparable and did not reproduce (B1).

## Blocking

**B1. The implied exponent 5.3-5.4 does not survive a matched-protocol re-measurement; the rebuttal of the red team's 7.2 is unsupported.**
- The arithmetic reproduces from the inputs the rule names (`ln(3470.1/95.85)/ln(41/21)` = 5.36; `ln(3411.9/95.85)/ln(41/21)` = 5.34; dim 81 at e = 5.4 is 3470 x (81/41)^5.4 = about 38 h; I recomputed all three).
- The input does not hold up. The dim-21 anchor in `h3_fplll.json` (median 95.85 s) is `m = 10, u = 100`, a 512-bit N from `random.Random(7)` and the unadmitted `compress_runner`. The dim-41 cells use `u = floor(finite bound) - 2` (122 / 121), i.e. next to the reach edge. RESULTS.md says the families have "entry size growing in the same way" and ignores `u`. It matters by a factor of about 3.4:
  - dim 21, `u = 119` (= floor(121.138) - 2, same rule as dim 41), synthetic 512-bit N from my frozen stream: **reduce wall 36.98 s**, CPU 36.67 s, idle host (loadavg 0.06 to 0.92).
  - dim 21, `u = 100` (the implementer's anchor setting), same N, same binary `coprsa_dim41.bin` (sha256 `a46539b0...`): **reduce wall 126.7 s** (CPU 125.6 s) on a near-idle host (loadavg 0.36 to 0.95); an earlier run under load 3-5 gave 133.0 s. The implementer's 95.85 s for this setting did **not reproduce** (+32 %; different N and a different binary, so the gap is unexplained, but it is not a load effect).
  - dim 31 (m = 15), `u = 121` (floor(123.294) - 2), synthetic 512-bit N from my stream: **reduce wall 585.3 s**, CPU 579.5 s (ran concurrently with my verification jobs, loadavg 0.06 start, 2.09 end, up to about 4.8 in between).
- Exponents with the same u-rule at every dimension (reduce walls, implementer's 3470.1 s / 3411.9 s at dim 41): 21 to 31: **7.09**; 31 to 41: **6.37** (RSA-155) / **6.31** (synthetic); 21 to 41: **6.79** / **6.76**. With the implementer's own u = 100 setting on my idle re-run (126.7 s): 4.95 / 4.92. So the exponent between dim 21 and 41 is anywhere from 4.9 to 6.8 depending on the anchor's `u`; the matched series says about 6.3-7.1, consistent with the red team's 7.2, not "overstated". Dim-81 extrapolation at 6.4 / 6.8 / 7.0: about 75 / 95 / 113 h (unmeasured) against the reported 38 h.
- Required fix: state the exponent as a range with the anchor's `u` named, or replace the anchor by a matched `u = floor(bound) - 2` point (the dim-21 and dim-31 numbers above are available), and delete or restate "overstated it" and the 38 h figure. The direction of the lane conclusion (compress is three orders slower than fplll and grows faster) is unchanged and is in fact strengthened: compress/fplll at my matched anchors is 389x (dim 21; fplll 0.095 s) -> 982x (dim 31; fplll 0.596 s) -> 1281x (dim 41).

## What reproduced (numbers and checks)

All fplll and exactness numbers are mine, from the implementer's exported lattices (`work/*_export.lattice.txt.gz`) and reduced bases; the sha256 of every decompressed file equals the hash in the implementer's stage lines.

| claim (RESULTS.md) | my check | result |
|:--|:--|:--|
| `seeds.json` frozen before any reduction, sha256 `ec18f756...` | file hash matches `seeds.sha256`; `frozen_at 06:22:34Z`, first reduction row starts 06:23:56Z | reproduces |
| synthetic N from stream `coprsa/item3/512/0` | SHA-256(policy\|base\|stream) equals the manifest `instance_seed_hex`; `coprsa_dim41 params` regenerates the manifest N and p exactly | reproduces |
| RSA-155 and synthetic: p*q = N, 256-bit primes | Python Miller-Rabin and multiplication; RSA-155 q ends in `...193062808643` as published | reproduces |
| finite bounds 124.4281 / 123.9470, u = 122 / 121 | independent Python closed form equals Rust output to full printed precision (`124.4280550699948`, `123.94697840274253`); rule floor - 2 gives 122 / 121 | reproduces |
| lattice = Howgrave-Graham (m = t = 20, dim 41) | my own Python construction (rows N^(m-i) f^i for i < m, then x^j f^m for j = 0..m, column k scaled by 2^(uk), f = x + (p>>u)<<u) equals the exported lattice entry for entry, row for row, both instances; both lattices are lower triangular | reproduces |
| compress outputs exactly LLL(0.99)-reduced, volume preserved | my integral Gram-Schmidt (Cohen) with exact fractions: RSA-155 max abs(mu) 0.49913, synthetic 0.49998 (both below 1/2), 0 Lovasz(0.99) violations, Gram det equals det(B)^2 exactly; every row is an integer combination of the original basis and the coefficient matrix has determinant +1 (RSA-155) / -1 (synthetic) (Bareiss), i.e. the output is a basis of the same lattice | reproduces |
| fplll outputs reduced | same exact check: 0 Lovasz violations, max abs(mu) 0.5060 / 0.5074 (above 1/2, below fplll's eta = 0.51), unimodular (det -1 both) | reproduces; note fplll is eta = 0.51-reduced, not 1/2 |
| p recovered on both (compress), p*q = N | my independent blind scan: integer root of the first reduced vector's polynomial in [0, 2^u) by sampled sign changes plus bisection (no use of p), 1 root each; (p_high<<u)+root equals the true p, divides N, cofactor times it equals N (RSA-155 and synthetic, compress and fplll outputs, 4/4); recovery code `coppersmith_recover_from_reduced` takes only n, p_high, u and the basis, and `set_factor` re-checks n mod f = 0 | reproduces; also closes "fplll recovery is only a known-answer check" |
| fplll reference 2.63 / 2.71 / 3.04 s (RSA-155), 3.70 / 3.69 / 3.86 s (syn) | `LLL.reduction(delta=0.99)` re-run, order R S S R R S, host loadavg about 1.2: RSA-155 **2.672, 2.742, 2.634 s** (CPU 2.82, 2.72, 2.63); syn **3.679, 3.927, 3.667 s** (CPU 3.68, 3.89, 3.65); reduced-basis sha256 identical to the implementer's in 6/6 | reproduces (medians 2.672 / 3.679 against 2.709 / 3.703) |
| ratios 1281x / 921x, hp 911x / 586x | recomputed from `results.jsonl` (1280.8, 921.4, 911.5, 586.0); with my fplll medians 1299x / 927x | arithmetic reproduces; CPU-time ratio equal within 1.6 % (3441.1 / 2.67), so concurrency load does not drive it |
| 11 rows in `results.jsonl`, every number in RESULTS.md | all wall, CPU, RSS, load, status, exactness fields in the table match `results.jsonl` and the per-arm `work/*.stdout` lines; timestamps and `.heartbeat` files consistent (compress 06:25:21 -> 07:25:06 for 3584.6 s; heartbeat child CPU 2974 s at wall 3000 s); repeat run has identical reduced sha256 | reproduces |
| hp output not reduced (entries 120603 / 121215 bits, b0 5238.5) | volume argument redone by me (RSA-155): log2 det = 207498.4; if delta-reduced with eta 1/2, log2 det >= 41 x 5238.5 - 0.2158 x 820 = 214601.3 > 207498.4 (eta 0.51: 214593.1) so impossible; the hp rows are integer combinations of the original basis; max entry 120603 bits | reproduces (unimodularity of the hp output taken from the Rust `volume_preserved`, not re-derived: Bareiss on 120k-bit entries was too slow) |
| fpylll `LLL.is_reduced(0.99)` false positive on hp output | re-run on the RSA-155 hp basis: returns True in under 0.1 s although the volume argument rules reducedness out | reproduces; the implementer's caveat is correct |

Not re-run (cost): `lll_compress` at dim 41 (58 min each, over the 20-minute limit) and `lll_reduce_hp` at dim 41 (36-41 min). Their timings are supported only by the raw logs (internally consistent) and by my dim-31 point (585 s) extrapolating to 3470 s at the measured local exponent 6.3-6.4. Their outputs are verified exactly as above.

## Controls (do they control what they claim)

- **Negative controls on dim-41 lattices, by me, with fplll (compress is too slow to re-run); the implementer ran none for the dim-41 recovery.** True p_high, u = floor(bound) + 4: RSA-155 u = 128, synthetic u = 127: 0 integer roots in range, 0 factors (first vector log2 norm 5116.5 / 5101.7). Garbage p_high (random k-bit with top bit set, frozen streams `verify3/garbage/rsa155/0`, `verify3/garbage/syn/0`, redrawn if equal to the truth), u = floor - 2: 0 roots, 0 factors. Positive pair (true p_high, u = floor - 2): 1 root, equals true p, both instances. So the instrument does not leak, and the success at u = 122 / 121 is real. Not a must-fail clause: synthetic at u = floor + 1 = 124 (0.05 bit past the finite bound) recovers the true p; RSA-155 at u = 125 does not. Consistent with the edge in `../RESULTS.md`.
- The implementer's own controls: the exactness check is a positive/negative pair (compress passes, hp fails, in Rust, in my independent code and by volume), and the fpylll checker is shown fallible. The root test for the fplll arm was a known-answer check only; I replaced it by a blind one (above).
- A/A: fplll repeated 3 times per instance (spread 2.63-3.04 s, my re-run 2.63-2.74 s). No A/A for compress except the single RSA-155 repeat (3470.1 vs 3517.7 s, 1.4 %; identical output hash). Compress, hp and fplll were not interleaved (ABBA not applicable, disclosed).

## Scope and preregistration audit

- **Scope:** `coprsa_dim41.rs` has no network or file access beyond the lattice and reduced-basis dumps and stage JSON on stdout; instances are RSA-155 (public, factored) and a seeded synthetic 512-bit N. No non-public modulus, no loopback service needed. No scope violation.
- **Thresholds:** none moved. The 2 h cap, delta 0.99, `u = floor(finite bound) - 2` (fixed before any reduction) and the decision rule quoted in `seeds.json` match the red-team "cheapest test" in REPORT.md. The sentence in RESULTS.md "the card's H3 clause ('equal or better than fplll at dim >= 80') is not met at dim 41" is loose wording (dim 41 is in neither the <= 40 nor the >= 80 clause); the within-2x clause at dim <= 40 was already failed at dim 7-21 in the earlier lane.
- **Drift from the frozen v2 manifest (not disclosed in RESULTS.md):** `item5/seeds_v2.json` already froze an optional m = 20 (dim 41) cell, stream `coprsa/v2/512/h3/20/0`, `u = 120`, arms compress + fplll F1/F2, ABBA, 7200 s cap, under base seed `8ffb7edf46f2c2cf`. Item 3 instead froze its own manifest (base seed `d74a039e6758c455`, streams `coprsa/item3/...`, u = 122 / 121, extra `lll_reduce_hp` arm, no ABBA, concurrent arms, an unplanned compress repeat). It was frozen before any run and is internally consistent, but a reader of the v2 manifest will not find the cell that was executed. Non-blocking; RESULTS.md should say why v2's cell was not used (the v2 preconditions of a committed SHA and a committed manifest were not met locally).
- **Provenance:** the measured binaries match the recorded hashes (`coprsa_dim41` `a46539b0...`, `coprsa_panel` `3e656238...`), and `lattice.rs` (`7a1d81e1...`), `rsa_attacks.rs` (`5717f419...`), `coprsa_dim41.rs` (`ec1f4c3f...`) in the working tree still hash to what `binary.sha256` recorded. Still uncommitted (red-team finding 1). fpylll wheel hash and fplll version not recorded (fpylll 0.6.4 confirmed installed).

## Non-blocking notes

1. One lattice per instance cell, no distinct-N replicates at dim 41; the exponent is a two-point slope, and the dim-81 figure is an unmeasured extrapolation (see B1).
2. Compress and hp walls were taken with up to 3 of the implementer's single-threaded processes plus other agents on 4 shared vCPUs (loadavg 2-4); CPU times agree with walls within 1-2 %, so the ratios stand, but absolute walls carry load noise.
3. RSS values in RESULTS.md (73, 80 MB) are floors of the rusage figures (72.x, 79.x); trivial.
4. fplll is eta = 0.51-reduced (max abs(mu) 0.506-0.507); the table's "exactly reduced" for fplll rows rests on fpylll with that eta, which my exact check confirms.
5. `flatter` not measured; frontier reference absent (disclosed).

## Frozen verifier seeds (policy `isogeny-labs/experiment-seeds/v1`)

`/tmp/claude-0/-home-user/133cecb8-4534-518e-a915-a323fa08121d/scratchpad/v3/seeds.json`, sha256 `3b192e89ca8e37e406f6ab7e63e169445459711905cefdf16cee18e61dc4146b`, frozen 2026-11-29T08:40:24Z before any run. Base seed `5e3c9a17b0d24f86`, seed32 = SHA-256(policy|base|stream). Streams: `verify3/syn512/m10/0` (`dfe24eb4...`, dim-21 anchor), `verify3/syn512/m15/0` (`b72f7708...`, dim-31 anchor), `verify3/garbage/rsa155/0` and `verify3/garbage/syn/0` (Python Mersenne Twister `random.Random(int(seed32, 16))`). Rust instances: ChaCha12 `StdRng` via `coprsa_dim41 --inst-seed`. The `u = 100` dim-21 run (two repetitions) was **not** in the frozen plan; it was added after the first dim-21 timing to test the anchor (same stream, only u differs); disclosed here. The dim-21/31 cells use `u = floor(finite bound) - 2` (119 / 121) as frozen.

## Commands, exit codes, wall and CPU (all local development check, [pcc:unverified])

Timed runs by `runc.py` (timeout 1500 s wrapper, binary `coprsa_dim41.bin run --instance syn --arm lll_compress`); wall and CPU from `wait4`, loadavg 1/5/15 min at start and end:

| run | u | exit | process wall s | process CPU s | reduce wall s | reduce CPU s | max RSS MB | loadavg start | loadavg end | notes |
|:--|--:|--:|--:|--:|--:|--:|--:|:--|:--|:--|
| dim 21 compress (m = 10) | 119 | 0 | 38.9 | 38.6 | 36.98 | 36.67 | 13 | 0.06 0.99 1.64 | 0.92 1.10 1.65 | exact-reduced, p recovered |
| dim 31 compress (m = 15) | 121 | 0 | 606.1 | 600.1 | 585.30 | 579.55 | 25 | 0.06 0.99 1.64 | 2.09 2.93 2.51 | exact-reduced, p recovered; concurrent with verifier jobs |
| dim 21 compress, anchor setting | 100 | 0 | 135.0 | 132.4 | 133.04 | 130.57 | 13 | 3.14 1.78 1.83 | 4.81 2.96 2.26 | loaded host (5 processes on 4 vCPU) |
| dim 21 compress, anchor setting, idle | 100 | 0 | 128.6 | 127.5 | 126.70 | 125.65 | 13 | 0.36 1.67 2.08 | 0.95 1.44 1.94 | |

| step | command | exit |
|:--|:--|:--|
| params, both anchor instances | `coprsa_dim41.bin params --instance syn --inst-seed <stream> --bits 512 --m 10 / 15` | 0 |
| independent lattice construction, unimodularity, exact LLL check | `chk.py rsa155`, `chk.py syn` (Python, Cohen integral Gram-Schmidt, Bareiss) | 0 (about 4 min each) |
| blind root scan, recovery | `root2.py` and inline | 0 |
| fplll re-run | `cellA.py` (fpylll 0.6.4, 6 runs), plus dim 21 (0.095 s wall) and dim 31 (0.596 s wall) lattices | 0 |
| negative controls | `cellE.py` (fplll, my construction, root scan with 100000 samples) | 0 |
| hp checks | fpylll `is_reduced`, volume argument, membership | 0 |
| seed/instance re-derivation, bounds | inline Python and `coprsa_dim41 params` | 0 |

Total verifier compute that counts toward the 20-minute limit: about 16 minutes of timed compress runs (run concurrently where possible) plus checks.

## What failed or could not be done

- `sympy` real-root isolation (`Poly.count_roots` / `intervals`) on the degree-40, 5000-bit polynomial did not finish in 7 minutes and was killed; replaced by my own sign-change scan (`root2.py`), which found the root in 0.5 s. This is a limitation of my root finder, not of the implementer's.
- Could not re-run the dim-41 compress (58 min) or hp arms; could not independently verify unimodularity of the hp output (Rust `volume_preserved` only); no flatter; no S3, benchrec, replay certificate or pcc claim id, so every number here is `[pcc:unverified]`.
