# Picard plane-quartic automorphism-fold scaling

Study `picard-fold-scaling-20261209`; draft PR #2576. Claim record
PCC-20261210-099149 is standing unverified. All results are
`[pcc:unverified]`. Picard curves `y^3 = x^4 + a` are genus-3 plane quartics
`Y^3 Z = X^4 + a Z^4`. The compared arms are the existing order-3 cover
automorphism fold and the matched `--no-fold` pipeline.

## Protocol and amendments

The frozen [protocol](PREREG.md) and [seed manifest](seeds.json) preceded all
measurements. Four requested subgroup sizes (18/21/24/27 bits), three fresh
public curve/instance seeds per size, and five counterbalanced repetitions
per arm give 120 selected runs. The arms share each planted instance and run
seed. External process wall, engine total, deterministic IC group operations
and LA mulmods are retained. The host is a shared cloud container, so wall
results are within-engine observations, not isolated benchmark claims.

All 30 original 27-bit attempts were refused before relation collection by
the default 12,000-place admission cap. [Amendment 1](PREREG-AMENDMENT-1.md),
registered before any amended run, reran only those exact cells with
`--fb-cap 30000`. The refusal reports remain in `runs.jsonl`; the amended
stream is `amendment1/runs.jsonl`. `analysis-runs.jsonl` and its selection
receipt disclose the exact original-plus-amendment selection. The original
four-size primary answer is therefore incomplete; the tables below are the
amended descriptive analysis.

The campaign was paused after 72 rows when the missing benchmark wrapper was
noticed. It resumed without repeating a completed row under benchrec record
`20261210T0727Z-picard-fold-scaling`; the amendment and four replay processes
use the same record. The early rows are retained with full reports and
environment pins. A historical top-level `fold` JSON field is absent at the
measured source, so the analyzer derives the fold witness from LA input
columns versus factor-base size. This derivation is checked in every cell.

## Results

Ratios are NOFOLD/FOLD; values above 1 favor folding.

| requested bits | N geomean | external-wall ratio | engine-total ratio | IC group-op ratio | LA mulmod ratio | column ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 18 | 4.31e5 | 0.9700 | 0.9521 | 0.9777 | 2.1022 | 3.0000 |
| 21 | 2.47e6 | 1.0435 | 1.0552 | 0.9814 | 2.5114 | 3.0000 |
| 24 | 7.39e7 | 0.6890 | 0.6481 | 0.9774 | 4.2526 | 3.0011 |
| 27 | 5.46e8 | 0.5749 | 0.5592 | 0.9729 | 2.3436 | 3.0012 |

Every selected run exited 0, recovered the planted logarithm and passed the
engine's scalar-multiplication check. Columns shrink by approximately three.
The deterministic LA-mulmod reduction holds at every size, but the total-wall
ratio exceeds 1 only at 21 bits and is below 1 at 18, 24 and 27 bits. Thus
this study does **not** reproduce an end-to-end wall speedup at the larger
sizes. `[pcc:unverified]`

## Fitted toy-regime slopes

Ordinary least squares on four size-level geometric means, as frozen.
Leave-one-seed-out ranges are sensitivity checks, not confidence intervals.

| metric | fold slope | no-fold slope | difference | fold leave-one-seed-out range | no-fold leave-one-seed-out range |
|---|---:|---:|---:|---:|---:|
| external wall | 0.50429 | 0.42155 | +0.08275 | [0.48613, 0.51516] | [0.41310, 0.42733] |
| engine total | 0.56513 | 0.47744 | +0.08769 | [0.54804, 0.57441] | [0.47331, 0.48075] |
| IC group ops | 0.06292 | 0.06212 | +0.00080 | [0.06199, 0.06425] | [0.06120, 0.06322] |
| LA mulmods | **1.33314** | **1.37257** | **−0.03943** | [1.31746, 1.34973] | [1.36183, 1.39044] |

The measured LA-mulmod slope is lower in the folded arm, with non-overlapping
leave-one-seed-out ranges. This is a measured phase-level scaling improvement
on the toy panel, not a proved asymptotic exponent theorem. Total wall scales
worse under folding, so no end-to-end asymptotic speedup is claimed.
`[pcc:unverified]`

## Frozen predictions

- **P1 passes:** the fold applies, columns shrink about threefold, and every
  selected logarithm verifies. `[pcc:unverified]`
- **P2 passes:** LA mulmods decrease at every size. `[pcc:unverified]`
- **P3 fails:** external and engine ratios are not above 1 at every size.
  `[pcc:unverified]`
- **P4:** the fits reject a growing end-to-end gain on this panel; the LA
  phase has a small measured slope reduction. `[pcc:unverified]`

Phase diagnostics explain the next lever: at 24 bits both arms collect 8,628
relations although folding leaves 2,866 columns versus 8,604 unfolded. The
current target is initialized from the unfolded factor base. A separate
fresh-seed study must test any relation-target change; this campaign does not
modify the solver. `[pcc:unverified]`

That follow-up is now in [`fold-relations/`](fold-relations/). Against the
current default fold, `--fold-relations` gives external-wall BASELINE/REDUCED
ratios 1.0009, 1.0084, 1.8126 and 3.4835 at 18/21/24/27 bits, with fitted
wall slopes 0.28917 reduced versus 0.45944 baseline. All 120 fresh runs verify
and four semantic replays match. This is a measured toy-regime end-to-end
speedup, not an asymptotic proof. `[pcc:unverified]`

## Replay and files

`replay.json` records semantic replays of the 21-bit original and 27-bit
amended F/N pairs: all four recovered reports match after excluding frozen
timing and source-checkout metadata. `VALIDATION.json` checks all 120 selected
reports, exact pair identities, deterministic counts, fold witnesses and
replay hashes; all checks pass. This is producer structural validation, not
independent PCC verification. `[pcc:unverified]`

- `runs.jsonl`: 120 original attempts, including all 30 admission refusals.
- `amendment1/runs.jsonl`: 30 amended 27-bit runs.
- `analysis-runs.jsonl` plus `analysis-runs.selection.json`: disclosed selected stream.
- `summary.json`, `tables.md`: frozen per-cell and fitted analysis.
- `environment.json`, `amendment1/environment.json`: source, binary, host and lock pins.
- `replay.json`, `VALIDATION.json`: replay and structural checks.

Reproduce with `run_campaign.py`, `combine_amendment.py`, `analyze.py`,
`replay.py` and `validate.py` in this directory. No challenge or production
target is involved.
