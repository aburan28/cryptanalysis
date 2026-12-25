# Picard fold scaling tables

All entries are `[pcc:unverified]`. Ratios are NOFOLD/FOLD; values above 1 favor folding.

| requested bits | N geomean | external-wall ratio | engine-total ratio | IC group-op ratio | LA mulmod ratio | column ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 18 | 4.31e+05 | 0.9700 | 0.9521 | 0.9777 | 2.1022 | 3.0000 |
| 21 | 2.47e+06 | 1.0435 | 1.0552 | 0.9814 | 2.5114 | 3.0000 |
| 24 | 7.39e+07 | 0.6890 | 0.6481 | 0.9774 | 4.2526 | 3.0011 |
| 27 | 5.46e+08 | 0.5749 | 0.5592 | 0.9729 | 2.3436 | 3.0012 |

| metric | fold slope | no-fold slope | difference | fold leave-one-seed-out range | no-fold leave-one-seed-out range |
|---|---:|---:|---:|---:|---:|
| external_wall_seconds | 0.50429 | 0.42155 | 0.08275 | [0.4861313820435664, 0.5151581591553663] | [0.41309576776420315, 0.42733004799940744] |
| engine_seconds_total | 0.56513 | 0.47744 | 0.08769 | [0.5480424458267706, 0.57441117567703] | [0.4733092988825121, 0.48074520899396767] |
| ic_group_ops | 0.06292 | 0.06212 | 0.00080 | [0.061986575664129004, 0.064248768966452] | [0.06119986607410475, 0.06321789918183113] |
| la_mulmods | 1.33314 | 1.37257 | -0.03943 | [1.3174582777298485, 1.3497297000931332] | [1.3618349134293832, 1.390435803890452] |

Correctness gate: **True** (120/120 runs).
