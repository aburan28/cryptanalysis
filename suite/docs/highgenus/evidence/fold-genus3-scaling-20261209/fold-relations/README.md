# Folded relation targets: measured Picard plane-quartic speedup

Study `picard-fold-relations-20261210`; draft PR #2576. Claim record
PCC-20261210-fed39b is standing unverified. All results are
`[pcc:unverified]`. Picard curves `y^3 = x^4 + a` are genus-3 plane quartics.
The baseline is the current default order-3 automorphism fold. The candidate
adds `--fold-relations`, which targets `2 * representative_columns + 24`
relations instead of `unfolded_factor_base + 24`.

## Protocol

The [frozen protocol](PREREG.md) and [seed manifest](seeds.json) were committed
before the first fresh run. The factor-two rank margin was selected only on
historical 21-bit seeds 1–3. This campaign uses a distinct SHA-256-derived
seed panel, four requested subgroup sizes (18/21/24/27 bits), three fresh
instances per size and five counterbalanced repetitions per arm. Both arms
use `--fb-cap 30000`, identical public instances and run seeds, and a
300-second timeout. The campaign ran under benchrec record
`20261210T0748Z-picard-fold-relations` from its first process.

The host is a shared cloud container. External wall surrounds the complete
CLI process; engine total is the internal end-to-end timer. Results are
within-engine measurements, not isolated-host or production-target claims.
`[pcc:unverified]`

## Per-size measured results

Ratios are BASELINE/REDUCED; values above 1 favor the candidate.

| requested bits | N geomean | external-wall ratio | engine-total ratio | relation-row ratio | IC group-op ratio | LA mulmod ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 18 | 3.35e5 | 1.0009 | 1.0002 | 1.4703 | 0.9954 | 3.3135 |
| 21 | 2.47e6 | 1.0084 | 1.0231 | 1.4885 | 0.9994 | 3.9862 |
| 24 | 7.39e7 | **1.8126** | **2.0633** | 1.4978 | 1.0033 | 4.6344 |
| 27 | 5.55e8 | **3.4835** | **3.8180** | 1.4992 | 1.0194 | 3.9849 |

Every 24-bit seed improves external wall by 1.793–1.832x; every 27-bit seed
improves by 2.930–3.825x. The 18/21-bit aggregate is near the noise floor.
Baseline A/A even/odd repetition ratios range from 0.9806 to 1.0115.
`[pcc:unverified]`

All 120 runs exited 0 and recovered the planted logarithm with both engine
verification and planted-answer equality. The candidate uses fewer rows in
all 12 cells and exactly one LA round in all 60 candidate runs. Relation rows
fall by about 1.5x while the recovered logarithm remains identical.
`[pcc:unverified]`

## Fitted scaling

OLS fits use the four size-level geometric means frozen in the protocol.
Leave-one-seed-out ranges are sensitivity checks, not confidence intervals.

| metric | reduced slope | baseline slope | C−B difference | reduced leave-one-seed-out | baseline leave-one-seed-out |
|---|---:|---:|---:|---:|---:|
| external wall | **0.28917** | **0.45944** | **−0.17028** | [0.28588, 0.29158] | [0.45217, 0.46856] |
| engine total | **0.33134** | **0.51773** | **−0.18639** | [0.32542, 0.33563] | [0.50873, 0.52721] |
| relation rows | 0.49438 | 0.49687 | −0.00249 | [0.49244, 0.49823] | [0.49495, 0.50073] |
| IC group ops | 0.06080 | 0.06369 | −0.00289 | [0.05914, 0.06189] | [0.06282, 0.06534] |
| LA mulmods | 1.30912 | 1.33716 | −0.02804 | [1.30000, 1.31536] | [1.33088, 1.34638] |

This is a **measured end-to-end speedup with lower fitted toy-regime slopes**
for plane-quartic index calculus. The leave-one-seed-out wall and engine
ranges do not overlap. It is not a proof of a new asymptotic exponent: four
small sizes, one curve family and a shared host limit the inference.
`[pcc:unverified]`

## Frozen gates

- **R1 passes:** one candidate LA round and fewer rows in every cell.
- **R2 passes:** all 120 logarithms verify; deterministic counts and semantic
  replays match.
- **R3 passes:** aggregate external and engine ratios exceed 1 at 21/24/27
  bits, and every seed improves both at 24 and 27 bits. `[pcc:unverified]`
- **R4:** the fitted end-to-end slopes decrease on this panel; no asymptotic
  theorem is claimed.

All gate statements are `[pcc:unverified]`.

## Replay and evidence

`replay.json` records semantic baseline/candidate replays at 21 and 27 bits,
replicate r0. All four match after excluding pre-declared timing and
observational checkout metadata. `VALIDATION.json` independently checks the
120 unique raw rows, exact pair identities, deterministic counts, fold
witnesses, reduced rows, one-round rule and replay pins; every check passes.
This is producer structural validation, not independent PCC verification.
`[pcc:unverified]`

Files:

- `runs.jsonl`: all 120 full raw reports and commands.
- `environment.json`: source, binary, seed, lock, toolchain and host pins.
- `summary.json`, `tables.md`: per-cell ratios and frozen fits.
- `replay.json`, `VALIDATION.json`: replay and structural evidence.
- `report.pdf`: rendered summary.

Reproduce with `run_campaign.py`, `analyze.py`, `replay.py`, `validate.py` and
`make_report.py`. The raw JSONL exceeds the repository's 64 KiB data-file
threshold. The artifact-store upload failed with `NoCredentials`, so the PR
uses the documented `large-file-ok` override and retains the raw bytes in Git.
