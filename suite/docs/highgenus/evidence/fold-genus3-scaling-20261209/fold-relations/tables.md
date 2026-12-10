# Picard folded-relation target tables

All entries are `[pcc:unverified]`. Ratios are BASELINE/REDUCED; values above 1 favor folding.

| requested bits | N geomean | external-wall ratio | engine-total ratio | relation-row ratio | IC group-op ratio | LA mulmod ratio | column ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 18 | 3.35e+05 | 1.0009 | 1.0002 | 1.4703 | 0.9954 | 3.3135 | 1.0149 |
| 21 | 2.47e+06 | 1.0084 | 1.0231 | 1.4885 | 0.9994 | 3.9862 | 1.0186 |
| 24 | 6.74e+07 | 1.8126 | 2.0633 | 1.4978 | 1.0033 | 4.6344 | 1.0165 |
| 27 | 5.55e+08 | 3.4835 | 3.8180 | 1.4992 | 1.0194 | 3.9849 | 1.0198 |

| metric | reduced slope | baseline slope | difference | reduced leave-one-seed-out range | baseline leave-one-seed-out range |
|---|---:|---:|---:|---:|---:|
| external_wall_seconds | 0.28917 | 0.45944 | -0.17028 | [0.2858797620844649, 0.29158077851375974] | [0.4521669726761166, 0.46855534582044506] |
| engine_seconds_total | 0.33134 | 0.51773 | -0.18639 | [0.3254175802135379, 0.33563242014675543] | [0.5087280675233246, 0.5272110539156332] |
| relation_rows | 0.49438 | 0.49687 | -0.00249 | [0.49243729271670755, 0.49822963580965574] | [0.4949484387371646, 0.5007301979089953] |
| ic_group_ops | 0.06080 | 0.06369 | -0.00289 | [0.05914448032028473, 0.06189083260600652] | [0.06282194319493564, 0.06533560475918855] |
| la_mulmods | 1.30912 | 1.33716 | -0.02804 | [1.2999968991299782, 1.3153621909699542] | [1.3308796050828409, 1.3463769989370615] |

Correctness gate: **True** (120/120 runs).
