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
