# Montgomery-batched candidate residuals

Status: full panel and analysis complete; all empirical results are `[pcc:unverified]`.
Source and analysis commit: `c3b95e66c8c4ca7066f934663c141cdcf50a9448`; draft PR #3633.

## Question and frozen experiment

Can one Montgomery batch inversion per non-infinity walk state replace the independent denominator
inversions used for all `R-P_i`, while preserving the exact residuals, replay documents, rank, and target
recovery? The comparison uses public synthetic prime-field curves, coordinate-only target ingestion,
12/14/16/18/20/22/24/26-bit primes, seeds 11/23/37, `B=ceil(r^(1/3))`, `L=ceil(B^1.10)`, inversion weight
16, and a 100,000,000 total-work cap. Every cell has two clean repeats, a 120-second CPU cap, and a
2-GiB memory cap. The exact protocol and seeds are frozen in this directory.

D0/P8 use independent residual inversions and full affine independent replay. D0B/P8B change only
candidate residual generation. The corrected full-replay baseline is pinned by SHA-256
`54d0dcd76c7ad2763875872f63abb69c0ceb41245c4135a3ec2a9fc95a8c8f31`.

## Results

All 96 cells and 192 invocation slots completed. Repeat mathematical JSON and replay bytes are
identical. All 48 D0/P8 baselines reproduce their producer, independent-replay, and total counters.
All 45 mutually admitted D0/D0B and P8/P8B pairs have byte-identical replay documents and identical
independent-replay work. Admission is D0/P8/D0B/P8B = 24/21/24/21, with no transitions.

| Matched comparison | Wins | Median candidate/baseline | Range | Matched aggregate | Saved charged work | Exact two-sided sign p |
|---|---:|---:|---:|---:|---:|---:|
| D0B / D0 | 24/24 | 0.9842456992149373 | 0.9800371849853946–0.9901480628117747 | 0.9827542283036879 | 8,286,769 | 1.1920928955078125e-7 |
| P8B / P8 | 21/21 | 0.9886383426961746 | 0.9834248490021887–0.9938323851968168 | 0.9864318544980674 | 3,151,119 | 9.5367431640625e-7 |

D0 producer work falls from 298,853,522 to 290,566,753; replay remains 181,656,666 in both arms.
D0 producer inversions fall from 9,178,656 to 8,538,868 over 3,009 candidate batches. P8 producer work
falls from 139,046,278 to 135,895,159; replay remains 93,197,620. P8 producer inversions fall from
4,329,535 to 4,086,073 over 1,675 candidate batches.

Descriptive finite fits of total charged work against `B` give exponents D0 1.9157672659073184,
D0B 1.9136573820178429, P8 1.791117472418295, and P8B 1.7883246851578405. These fits do not establish
an asymptotic exponent or a changed complexity class.

The six censored cells are the 26-bit P8/P8B pairs. Their P8/P8B complete work is 109391713/107534494
(seed 11), 139803414/137800582 (seed 23), and 114491940/112717588 (seed 37). They remain in the raw
rows and receive no paired comparison credit.

## Correctness and independent review

The exhaustive 12-bit control compares every batched residual against the original subtraction path for
all 2,887 subgroup scalars, including infinity and equal-abscissa cases. Fifteen example tests, ten dense
library tests, and five analysis tests pass. A synthetic over-cap candidate control confirms that other
admitted comparisons survive and the transition is reported. Independent agent-47 review cleared the
subtraction formula, exceptional cases, charging, replay parity, and cap-analysis fix before the ladder.

The full replay totals cover 47,578 closed relations, 67,234 partial relations, and 96 targets. Clippy
with `-D warnings` is blocked by 41 pre-existing library lints outside this change; those unrelated files
were left untouched.

## Evidence and interpretation

Raw run: `research/batched_residuals_20261226/data/ladder-v1-20261226T080443Z`.
Remote archive: `gs://clyde-frog/artifacts/batched-residuals-20261226/v1/`.
The manifest binds 390 raw objects totaling 185,811,139 bytes. Full remote readback passed for all
391 objects (390 raw objects plus the manifest), with no size or hash failures.

- Results SHA-256: `79ec04b6da1a723469a060f104f1742cf6ef1db930b20b00f9c630feb6bfd2d1`.
- Raw rows SHA-256: `f5c1689235d49e9a796e3f03e5725245d773b7f9a4a3aba2a7e3ace318f2da07`.
- Artifact manifest SHA-256: `3534bb1876b882faa22cd39163f0f7f8b721d9b9ccc816f2e3105941c8d451f8`.

This is a uniform toy constant-factor reduction in candidate-generation work under full affine replay,
not a novel relation collector, an asymptotic improvement, a wall-time result, or a sub-rho algorithm.
The next discriminating engineering step is to combine D0B/P8B with the reviewed width-8 closed replay
and compare against the stronger D0X/P8X incumbent under a fresh frozen protocol.
