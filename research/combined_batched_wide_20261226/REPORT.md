# Combined batched residuals and width-8 replay

Status: full panel and analysis complete; all empirical results are `[pcc:unverified]`.
Implementation and analysis commit: `830feb6827`; draft PR #3647.

## Question and frozen experiment

Does combining Montgomery-batched candidate residual evaluation with width-8 closed replay reduce exact
charged work against the stronger D0X/P8X incumbent while preserving residuals, replay documents, rank,
and coordinate-only target recovery? Public synthetic prime-field curves use 12–26-bit primes, seeds
11/23/37, `B=ceil(r^(1/3))`, `L=ceil(B^1.10)`, inversion weight 16, a 100,000,000 total-work cap, two clean
repeats, a 120-second CPU cap, and a 2-GiB memory cap. The exact protocol and seeds are frozen here.

D0X/P8X use independent residual inversions. D0BX/P8BX change only candidate residual generation to one
Montgomery batch per non-infinity walk state. All arms use the same width-8 independent replay with 508
actual table additions and zero replay inversions. The baseline analysis is pinned by SHA-256
`baec94df92725bf958cfce8da37fbeae8d520a36f26acbea60c613f505a1e0e5`.

## Results

All 96 cells and 192 invocation slots completed with identical repeat mathematical JSON and replay bytes.
All 48 D0X/P8X baselines reproduce exactly. All 45 mutually admitted baseline/combined pairs have
byte-identical replay documents and identical independent-replay work.

| Matched comparison | Wins | Median combined/baseline | Range | Matched aggregate | Saved charged work | Exact two-sided sign p |
|---|---:|---:|---:|---:|---:|---:|
| D0BX / D0X | 24/24 | 0.9816266413934416 | 0.9778332280705570–0.9883629733407517 | 0.9809766527689746 | 8,286,769 | 1.1920928955078125e-7 |
| P8BX / P8X | 21/21 | 0.9867352893156682 | 0.9815993320365303–0.9925694664669152 | 0.9848656025484998 | 3,151,119 | 9.5367431640625e-7 |

D0X producer work is 298,853,522 and independent replay is 136,756,936; D0BX preserves replay and lowers
producer work to 290,566,753 over 3,009 candidate batches. Matched P8X producer work is 139,046,278 and
replay is 69,162,804; P8BX preserves replay and lowers producer work to 135,895,159 over 1,675 batches.
All replay inversion counts are zero.

Admission is D0X/P8X/D0BX/P8BX = 24/21/24/22, for 91 admitted cells. At 26-bit seed 11, P8X work is
101,290,181 and cap-censored, while P8BX work is 99,432,962 and admitted. This single admission transition
is excluded from the matched ratios above. The other censored rows are P8X/P8BX 129513710/127510878
(26-bit seed 23) and 105085173/103310821 (26-bit seed 37). No D0 transition occurs.

Descriptive finite fits give D0X 1.958939808749845, D0BX 1.9572628463479314, P8X 1.8310200855294851,
and P8BX 1.8305833729147576. P8BX has 22 admitted samples because of the transition; the other fits have
24 or 21. These fits establish no asymptotic exponent or changed complexity class.

## Correctness and independent review

The exhaustive batched-residual control compares all 2,887 subgroup scalars against the original
subtraction path. Sixteen example tests, ten dense library tests, and five analysis tests pass. The
combined control requires byte-identical documents, lower producer inversions, 508 table additions, and
zero replay inversions. A synthetic capped-candidate control preserves other admitted comparisons and the
transition. Independent agent-47 review cleared the combined wiring and analyzer before the ladder.

Full replay totals are 47,578 closed relations, 67,234 skipped-and-accounted partials, 258,358 extra
terms, 96 targets, and 48,768 = 96 × 508 actual width-8 table additions. No replay inversion occurs.
Independent full-panel audit found no scoped blocker and freshly replayed every primary document, with
complete returned outcomes and independent work matching the reports and zero mismatches.

## Evidence and interpretation

Raw run: `research/combined_batched_wide_20261226/data/ladder-v1-20261226T084630Z`.
Remote archive: `gs://clyde-frog/artifacts/combined-batched-wide-20261226/v1/`.
The manifest binds 390 raw objects totaling 185,823,678 bytes. Full remote readback passed for all
391 objects (390 raw objects plus the manifest), with no size or hash failures.

- Results SHA-256: `c4b4d775f46f2a0fc3da6e4140648d908d5d8e7b3c6fa8c1d10d4906e34e804b`.
- Raw rows SHA-256: `041103c303bb84161ce9a5cf5e741171215b777f4bbe17e1c851e914f63dfd53`.
- Artifact manifest SHA-256: `fbd045996ee3c8be310e1a4183a53b7387bd5cf77c897778eb433fa7c7398141`.

This is a uniform toy constant-factor reduction against the stronger width-8 incumbent. It is not a novel
relation collector, an asymptotic improvement, a wall-time result, or a sub-rho algorithm. The extra
admitted P8BX cell is reported only as a cap transition and receives no paired-ratio credit. Further
progress must reduce relation formation, graph work, or independent relation yield rather than attribute
this arithmetic saving to a new complexity result.
