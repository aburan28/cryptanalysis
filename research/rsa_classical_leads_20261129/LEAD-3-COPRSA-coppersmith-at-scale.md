# LEAD-3 — COPRSA: Coppersmith-family RSA attacks at scale

- **Date frozen:** 2026-11-29. **Status:** preregistered; not run.
- **Kind:** tooling gap plus a measured comparison against the repository's
  own baseline. **This is the recommended first lane.**

## Mechanism

Coppersmith (1996) / Howgrave-Graham (1997): a univariate polynomial
f(x) ≡ 0 (mod b), b | N, b ≥ N^β, has all roots |x| < N^{β²/δ} found in
polynomial time by LLL on a lattice of dimension about δ·m + t. Instances:

| attack | polynomial | reach | reference |
|:--|:--|:--|:--|
| partial p (high bits known) | f(x) = p̃ + x mod p, β = 1/2 | |x| < N^{1/4}: half the bits of p | Coppersmith 1996, Howgrave-Graham 1997 |
| small d | bivariate, Boneh–Durfee | d < N^{0.292} | Boneh–Durfee 1999; Herrmann–May 2010 |
| partial d / CRT exponents | bivariate–trivariate | published bounds | Takayasu–Kunihiro 2014–19; May–Nowakowski–Sarkar 2021 |
| stereotyped message / small e | univariate | |x| < N^{1/e} | Coppersmith 1996 |

None of these is in `rsa_attacks.rs`. The lattices involved for 2048-bit N
have dimension 40–200 and entries of 2048·m bits (m = 3..8): far outside
`lattice.rs`'s documented envelope (≤30 dim, ≤256-bit entries, f64
Gram–Schmidt; the HP fixed-point variant was added for P-521 HNP). Modern
practice (Ryan–Heninger, "Fast practical lattice reduction through iterated
compression", CRYPTO 2023 — `flatter`) reduces such lattices in seconds to
minutes by reducing a sequence of precision-truncated copies and lifting.

## Hypotheses (preregistered)

**H1 (tooling).** An iterated-compression LLL in Rust (`lattice.rs`, new
`lll_compress`) reduces the Howgrave-Graham partial-p lattice for 2048-bit N
at m = 4 (dim 2m+1 … 2(m+1)) in under 10 minutes on one core, where the
existing `lll_reduce_hp` does not finish in 24 hours or fails on precision.

**H2 (reach).** With the lattice reduced, recovery succeeds for every
instance whose unknown part satisfies |x| < N^{1/4 − ε(m)} with ε(m) the
published term (ε → 0 as m grows), and fails for |x| > N^{1/4} on every
instance. Reach is measured in bits and compared with the theoretical bound;
the gap in bits is the quantity reported.

**H3 (speed vs reference).** Against `fplll` (`fplll -a lll`, default
options) on the identical integer lattice, the new routine's wall is within
2× (worse) at dim ≤ 40 and equal or better at dim ≥ 80. This is the honest
distance-remaining number: `fplll` is the reference, `flatter` the frontier.

## Instances (public and synthetic only)

- **Public, known answer:** RSA-129, RSA-155 (RSA-512), RSA-768 — publicly
  factored challenge numbers. Build partial-p instances by revealing the top
  k bits of the known p; sweep k from 50 % + 16 bits down to 50 % − 8 bits.
- **Public, no known answer:** RSA-1024, RSA-2048 — used only to time the
  reduction at full size (H1, H3); no recovery is possible or attempted.
- **Synthetic:** seeded 1024- and 2048-bit semiprimes from a frozen panel
  (`experiment-seeds/v1`, stream `coprsa/<bits>/<m>/<k>/<replicate>`, 8
  replicates per cell), for H2's reach curve with full control of k.

## Controls (controlled-experiment skill)

- **Negative control:** instances with k below the theoretical bound by 16
  bits; recovery must fail. A routine that "recovers" here is leaking the
  answer (e.g. through the test fixture).
- **Positive control:** the existing `lll_reduce_hp` on the same lattice at
  512-bit N, dim ≤ 12, where it is documented to work; the new routine must
  agree on the recovered p.
- **A/A arm:** `fplll` run twice, interleaved, for the timing noise floor.
- **Confounders isolated:** same host and build for every arm; interleaved
  ABBA order; wall and CPU; lattice construction timed separately from
  reduction; analyst masked to the routine label when reading reach.
- **Instrument check:** every recovered p is verified by one multiplication
  (`p · q = N`), never by the lattice code's own report.

## Cheapest discriminating test

Howgrave-Graham partial-p on **RSA-155 only**, m = 3, 4, 5, k from 272 down
to 248 known bits of p (bound: 256 of 512), 8 seeds of "which bits are
revealed" per k, three arms (`lll_reduce_hp`, new routine, `fplll`). About
400 reductions; under a CPU-hour if H1 holds. This single panel decides H1
(does the old routine finish?), H2 (is the reach edge at 256 ± ε bits?) and
gives the first H3 point.

## Falsification

- H1 false if the new routine fails to reduce the dim-9 … dim-12 RSA-155
  lattices or is slower than `lll_reduce_hp` where both finish.
- H2 false if reach is more than 4 bits short of theory at m = 5, or if any
  negative-control instance "recovers".
- H3 false if `fplll` beats the new routine by more than 2× at dim 80 on
  RSA-2048 lattices; then the lane's result is "use `fplll`/`flatter`
  through FFI", which is still a useful negative.

## What a success is

A `bench.record/v1` row: reach in bits against theory and wall against
`fplll`, with replay certificate (`p · q = N` on every recovered instance),
validator report and the SVG/PDF under `benchmarks/<date>-coprsa/`. Not a
leaderboard row (the IC leaderboard is ECDLP). Not a claim about any
deployed key.

## Why this lane first

It needs no cluster, no credentials and no target: public factored moduli
carry their own answer. It fills the one tool the hygiene-audit offer lists
as missing. And the baseline it must beat is in this repository, so the
success criterion applies cleanly.

## Deviations and amendments (2026-11-29, after the first local test)

Local development check, not a benchmark record, [pcc:unverified]. Disclosed in `coprsa/RESULTS.md` ("Defects in the preregistered card") and `coprsa/VERIFY.md` (N1, N2, N3, N6); red-team finding numbers in `RED_TEAM.md`. **None of these changes a preregistered threshold retroactively; they are amendments for the next frozen manifest.** The text above is left as written.

- **k panel re-centred.** RSA-155 has a 256-bit p and the Coppersmith bound is N^(1/4), about 128 known bits, so "k in {272..248}" is undefined above 256. The run kept the card's offsets and re-centred them on 128 known bits (k = 144..120, negative control k = 112).
- **The literal k = 240 negative control is not a must-fail control.** It leaves 16 unknown bits, which is trivially recoverable (exhaustive search over 2^16, 0.045 s in the verifier's check; `lll_compress` recovered p 3/3).
- **"8 seeds of which bits are revealed per k"** is empty for a high-bits-known attack. It became 8 repeated timings of the one public instance (RSA-155) plus 8 distinct seeded synthetic N per cell.
- **Positive control and edge scan added post hoc.** The card's premise that `lll_reduce_hp` works on the 512-bit, dim <= 12 lattice is false, so the positive control became `lll_compress` inside its reach, plus a post-hoc small-modulus addendum (`seeds_addendum.json`); the edge scan is also not preregistered.
- **H2 threshold amended.** "Within 4 bits of N^(1/4) at m = 5" is unreachable by the t = m determinant bound (115.7 unknown bits against 127.9 asymptotic). Amend to "within 4 bits of the finite (m, t) bound".
- **Negative control placement (red-team finding 9).** The negative control should sit at the finite bound + 4 bits per m, not at k = 112 (28 bits past the bound at m = 5); add a per-cell garbage-`p_high` arm.
- **H1 reading (red-team findings 2, 3).** H1 is classified as a capability added (see `README.md` "First local tests"), not as "supported"; the card's dim 40-200 setting was not measured (dim 9 and 11 only).

## Frozen manifest v2 (2026-11-29)

Local development check, not a benchmark record, [pcc:unverified]. **Seeds only: nothing in this section has been run.** v2 governs **the next run only**. **No threshold of this card as preregistered above (H1, H2, H3, the falsification clauses) is changed retroactively**; the text above and the "Deviations and amendments" section are left as written, v1 results (`coprsa/RESULTS.md`, `coprsa/seeds.json`) keep their v1 labels, and v2 instances are held out from every v1 instance (new base seed). Closes the card side of red-team findings 9, 10, 12 and 14 (`RED_TEAM.md`). Files: `coprsa/item5/seeds_v2.json` (sha256 in `coprsa/item5/seeds_v2.sha256`), `coprsa/item5/MANIFEST.md`, generator `coprsa/item5/make_seeds_v2.py`, table `coprsa/item5/bounds_v2.md`.

**Cells.** m in {3, 4, 5, 6} (dim D = 2m + 1 = 7, 9, 11, 13), t = m, delta = 0.99. Unknown bits u = floor(B_m) + offset, offset in {-8, -6, -4, -2, 0, +2, +4, +6}, where B_m is the finite (m, t = m) determinant bound at RSA-155's exact log2 N = 511.7068 and log2 p = 255.8261 (formula and code: `coppersmith_partial_p_reach_bits` in `rsa_attacks.rs`; same as `coprsa/make_seeds_addendum.py` `reach()`). Known bits k = 256 - u.

| m | D | finite bound B_m (bits) | asymptote N^(1/4) minus B_m | u grid (offsets -8 .. +6) | negative control u = floor(B) + 4 |
|--:|--:|--:|--:|:--|--:|
| 3 | 7 | 108.939 | 18.99 | 100, 102, 104, 106, 108, 110, 112, 114 | 112 |
| 4 | 9 | 113.072 | 14.85 | 105, 107, 109, 111, 113, 115, 117, 119 | 117 |
| 5 | 11 | 115.707 | 12.22 | 107, 109, 111, 113, 115, 117, 119, 121 | 119 |
| 6 | 13 | 117.533 | 10.39 | 109, 111, 113, 115, 117, 119, 121, 123 | 121 |

For synthetic N the bound moves with the actual log2 p and log2 q (p, q 256-bit with the top bit forced): B_m ranges over 108.31..109.03 / 112.44..113.16 / 115.07..115.80 / 116.90..117.63 at m = 3 / 4 / 5 / 6. The grid is anchored to RSA-155 so that every u is a frozen integer; each record carries its own instance bound and `u - bound`, and the analysis reports both.

**Controls.**
- **Negative control** at floor(B_m) + 4 bits per m (u = 112 / 117 / 119 / 121, i.e. 3.06 / 3.93 / 3.29 / 3.47 bits past B_m at RSA-155's values; 2.97 to 4.56 bits past an instance's own bound over the synthetic envelope): recovery must fail on every replicate and every arm; a recovery is a leak and a blocking defect. This replaces the card's "16 bits below" and v1's k = 112 (28 bits past the bound at m = 5).
- **Garbage-p_high arm** in every cell: `compress` on a random k-bit p_high of the right size (top bit set, uniform, drawn from the cell's `/garbage` stream, redrawn if it equals the true high bits); must fail on every replicate, including the cells well inside the bound.
- Positive control, A/A arm, ABBA order, instrument check (`p * q = N` by one multiplication) are as in the card above; arms are `compress`, `lll_hp`, `lll_f64`.

**Instances and streams.** Policy `isogeny-labs/experiment-seeds/v1`; seed32 = SHA-256(policy | base | stream), ChaCha12 `StdRng::from_seed`; base seed `8ffb7edf46f2c2cf` (v1's `7a22e12366c44ae4` is not reused). Cell stream `coprsa/v2/<bits>/<m>/<u>/<replicate>` (public: bits label `512pub`), replicates 0..7: **8 distinct seeded N per cell** (a different N for every (m, u, replicate); the three arms and the garbage arm of a cell share that N, so arms are paired) **plus the public RSA-155** (fixed; its 8 replicates are repeated timings and 8 distinct garbage draws). 512 cells, 2048 reductions (3 arms + garbage), all frozen in `seeds_v2.json`.

**H3 timing instances** come from the same manifest, streams `coprsa/v2/<bits>/h3/<m>/<replicate>`, not `random.Random(7)`: RSA-155 at m = 3..6; synthetic 512-bit m = 10 (dim 21), 1024-bit m = 4, 2048-bit m = 4 and 5; 5 replicates each, u = floor(nominal B) - 4; plus one optional synthetic 512-bit m = 20 (dim 41) instance with a 2 h compress cap (red-team finding 2's cheapest test, run only if commissioned). Arms: `compress` and `fplll` twice (A/A), ABBA; wall and CPU; `/proc/loadavg` at start and end. The H3 thresholds of the card (within 2x at dim <= 40, equal or better at dim >= 80) are unchanged; no dim >= 80 cell is feasible here and that clause stays untested.

**Per-record fields to add in the next panel binary** (finding 12): `p` (decimal), `b0` (first reduced vector), lattice dimension, max entry bits (before and after), `u - instance bound`, wall and CPU ms, `/proc/loadavg` at start and end, and for the dump sample a path and sha256 of the dumped reduced basis. **A 2 % sample** of all reduction records (41 of 2048, chosen now by hash rank, listed in `seeds_v2.json`) is dumped, and each dump is checked in a fresh process with fpylll `LLL.is_reduced`; compress dumps are expected reduced, `lll_hp` and `lll_f64` dumps double as a control of the external checker; any disagreement with the in-binary exact check is blocking.

**`compress_runner` (finding 10).** Its binary lived only in a session scratchpad and no source is in the repository, so it is **not admissible** for v2. Either its source is checked in at the committed SHA, or (the manifest's choice) H3 is re-timed with the panel binary's own `h3` subcommand on the manifest's lattices; if neither exists, H3 is not run.

**Preconditions before any v2 run:** panel binary built at one committed SHA (git SHA and binary sha256 recorded), the manifest and its sha256 committed first, the binary re-derives every seed from the manifest and refuses a mismatch and checks that synthetic N are distinct, `.resume/RESUME.md` filled, a `bench.record/v1` record opened. None of these exists in the local development environment (no S3).
