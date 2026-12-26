## hec-restart-20261207: comb window 8, seeds in use {'40': [1481574727, 3853519789, 2939532753], '44': [1481574727, 3853519789, 2939532753], '48': [1481574727, 3853519789, 2939532753], '52': [1481574727, 3853519789, 2939532753]}, E0 holds in every pair: True
E0 failed: none; E0 missing: none; run-gate failures: none; dropped no-instance pairs: none

### H1: comb on / comb off, same family (ratios of medians; per-seed total and wall ratios beside)
| nb | family | total on/off | wall on/off | per-seed total | per-seed wall | S8 | S32 | seeds both lower | improves | robust | E0 | claim |
|---:|:--|---:|---:|:--|:--|---:|---:|---:|:--|:--|:--|:--|
| 40 | f14 | 0.742 | 0.654 | 0.732, 0.742, 0.736 | 0.652, 0.678, 0.661 | 0.848 | 0.897 | 3/3 | True | True | True | True |
| 40 | f2 | 0.611 | 0.686 | 0.605, 0.611, 0.590 | 0.611, 0.705, 0.620 | 0.645 | 0.676 | 3/3 | True | True | True | True |
| 40 | walk | 0.979 | 0.907 | 0.979, 0.978, 0.979 | 0.931, 0.960, 0.870 | 0.972 | 0.957 | 3/3 | True | True | True | True |
| 44 | f14 | 0.679 | 0.613 | 0.679, 0.675, 0.672 | 0.622, 0.613, 0.711 | 0.805 | 0.867 | 3/3 | True | True | True | True |
| 44 | f2 | 0.618 | 0.746 | 0.623, 0.619, 0.618 | 0.714, 0.746, 0.752 | 0.635 | 0.652 | 3/3 | True | True | True | True |
| 44 | walk | 0.997 | 1.032 | 0.997, 0.997, 0.997 | 1.156, 1.050, 0.926 | 0.996 | 0.992 | 1/3 | False | False | True | False |
| 48 | f14 | 0.644 | 0.556 | 0.659, 0.644, 0.643 | 0.559, 0.544, 0.595 | 0.778 | 0.847 | 3/3 | True | True | True | True |
| 48 | f2 | 0.738 | 0.644 | 0.742, 0.738, 0.736 | 0.644, 0.648, 0.625 | 0.718 | 0.690 | 3/3 | True | True | True | True |
| 52 | f14 | 0.601 | 0.552 | 0.584, 0.601, 0.613 | 0.543, 0.530, 0.569 | 0.720 | 0.793 | 3/3 | True | True | True | True |
| 52 | f2 | 0.767 | 0.661 | 0.765, 0.767, 0.770 | 0.648, 0.661, 0.659 | 0.735 | 0.684 | 3/3 | True | True | True | True |

### H5: where the saving comes from (median of per-seed on/off ratios; shares of the comb-off arm)
| nb | family | rel group ops | rel products | rel inversions | rel seconds | setup ops | wall | total | group-op share of relation wall | relation share of wall |
|---:|:--|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 40 | f14 | 0.583 | 0.683 | 0.651 | 0.648 | 1.786 | 0.661 | 0.736 | 0.577 | 0.978 |
| 40 | f2 | 0.389 | 0.569 | 0.527 | 0.545 | 1.785 | 0.620 | 0.605 | 0.589 | 0.852 |
| 40 | walk | 0.384 | 0.562 | 0.520 | 0.568 | 1.768 | 0.931 | 0.979 | 0.555 | 0.135 |
| 44 | f14 | 0.433 | 0.602 | 0.547 | 0.612 | 1.717 | 0.622 | 0.675 | 0.558 | 0.972 |
| 44 | f2 | 0.341 | 0.550 | 0.489 | 0.542 | 1.719 | 0.746 | 0.619 | 1.175 | 0.627 |
| 44 | walk | 0.348 | 0.548 | 0.488 | 0.581 | 1.699 | 1.050 | 0.997 | 0.822 | 0.013 |
| 48 | f14 | 0.361 | 0.568 | 0.492 | 0.544 | 1.768 | 0.559 | 0.644 | 0.584 | 0.949 |
| 48 | f2 | 0.318 | 0.544 | 0.465 | 0.523 | 1.770 | 0.644 | 0.738 | 1.985 | 0.751 |
| 52 | f14 | 0.317 | 0.531 | 0.456 | 0.491 | 1.710 | 0.543 | 0.601 | 0.845 | 0.898 |
| 52 | f2 | 0.298 | 0.518 | 0.444 | 0.493 | 1.710 | 0.659 | 0.767 | 3.577 | 0.673 |

### H2: order-14 fold with the comb against the walk (nb <= 44)
| nb | comparison | total ratio | wall ratio | seeds both lower | improves | robust |
|---:|:--|---:|---:|---:|:--|:--|
| 40 | vs_walk_w0 | 0.030 | 0.063 | 3/3 | True | True |
| 40 | vs_walk_wW | 0.031 | 0.069 | 3/3 | True | True |
| 40 | f14_w0_vs_walk_w0 | 0.041 | 0.096 | 3/3 | True | True |
| 44 | vs_walk_w0 | 0.005 | 0.007 | 3/3 | True | True |
| 44 | vs_walk_wW | 0.005 | 0.006 | 3/3 | True | True |
| 44 | f14_w0_vs_walk_w0 | 0.007 | 0.011 | 3/3 | True | True |

### H3: distance to the matched rho models (ratios of medians; per-seed beside)
| nb | arm | model | total/model | wall/model | outcome | robust | per-seed total | per-seed wall |
|---:|:--|:--|---:|---:|:--|:--|:--|:--|
| 40 | f14_w0 | rhop | 0.134 | 0.129 | both lower | True | 0.149, 0.144, 0.133 | 0.129, 0.127, 0.129 |
| 40 | f14_w0 | rhopa | 0.355 | 0.202 | both lower | True | 0.395, 0.380, 0.353 | 0.187, 0.196, 0.202 |
| 40 | f14_w8 | rhop | 0.100 | 0.084 | both lower | True | 0.109, 0.107, 0.098 | 0.084, 0.086, 0.085 |
| 40 | f14_w8 | rhopa | 0.263 | 0.132 | both lower | True | 0.289, 0.282, 0.260 | 0.122, 0.133, 0.133 |
| 40 | f2_w0 | rhop | 0.746 | 0.849 | both lower | True | 0.813, 0.799, 0.739 | 0.952, 0.932, 0.849 |
| 40 | f2_w0 | rhopa | 1.973 | 1.330 | neither | False | 2.150, 2.113, 1.956 | 1.377, 1.436, 1.330 |
| 40 | f2_w8 | rhop | 0.456 | 0.582 | both lower | True | 0.492, 0.488, 0.436 | 0.582, 0.657, 0.526 |
| 40 | f2_w8 | rhopa | 1.206 | 0.911 | mixed (wall only) | False | 1.301, 1.291, 1.153 | 0.841, 1.012, 0.824 |
| 44 | f14_w0 | rhop | 0.108 | 0.098 | both lower | True | 0.108, 0.112, 0.105 | 0.095, 0.101, 0.103 |
| 44 | f14_w0 | rhopa | 0.285 | 0.143 | both lower | True | 0.285, 0.297, 0.278 | 0.147, 0.143, 0.111 |
| 44 | f14_w8 | rhop | 0.073 | 0.060 | both lower | True | 0.073, 0.076, 0.070 | 0.059, 0.062, 0.074 |
| 44 | f14_w8 | rhopa | 0.194 | 0.088 | both lower | True | 0.194, 0.201, 0.186 | 0.091, 0.088, 0.079 |
| 44 | f2_w0 | rhop | 0.678 | 0.987 | both lower | True | 0.669, 0.696, 0.675 | 0.900, 1.012, 1.001 |
| 44 | f2_w0 | rhopa | 1.794 | 1.441 | neither | False | 1.770, 1.841, 1.787 | 1.397, 1.441, 1.069 |
| 44 | f2_w8 | rhop | 0.419 | 0.736 | both lower | True | 0.417, 0.431, 0.417 | 0.643, 0.754, 0.753 |
| 44 | f2_w8 | rhopa | 1.108 | 1.075 | neither | False | 1.103, 1.139, 1.104 | 0.998, 1.075, 0.804 |
| 48 | f14_w0 | rhop | 0.082 | 0.075 | both lower | True | 0.088, 0.082, 0.083 | 0.075, 0.070, 0.073 |
| 48 | f14_w0 | rhopa | 0.218 | 0.112 | both lower | True | 0.232, 0.218, 0.218 | 0.119, 0.112, 0.096 |
| 48 | f14_w8 | rhop | 0.053 | 0.042 | both lower | True | 0.058, 0.053, 0.053 | 0.042, 0.038, 0.043 |
| 48 | f14_w8 | rhopa | 0.140 | 0.062 | both lower | True | 0.153, 0.140, 0.140 | 0.067, 0.061, 0.057 |
| 48 | f2_w0 | rhop | 0.812 | 0.637 | both lower | True | 0.820, 0.811, 0.810 | 0.651, 0.591, 0.660 |
| 48 | f2_w0 | rhopa | 2.147 | 0.948 | mixed (wall only) | False | 2.169, 2.147, 2.143 | 1.032, 0.942, 0.868 |
| 48 | f2_w8 | rhop | 0.599 | 0.410 | both lower | True | 0.608, 0.599, 0.596 | 0.419, 0.383, 0.413 |
| 48 | f2_w8 | rhopa | 1.585 | 0.610 | mixed (wall only) | False | 1.610, 1.585, 1.577 | 0.664, 0.610, 0.543 |
| 52 | f14_w0 | rhop | 0.061 | 0.059 | both lower | True | 0.059, 0.061, 0.063 | 0.061, 0.061, 0.056 |
| 52 | f14_w0 | rhopa | 0.162 | 0.096 | both lower | True | 0.157, 0.162, 0.167 | 0.094, 0.109, 0.096 |
| 52 | f14_w8 | rhop | 0.037 | 0.032 | both lower | True | 0.035, 0.037, 0.039 | 0.033, 0.032, 0.032 |
| 52 | f14_w8 | rhopa | 0.098 | 0.053 | both lower | True | 0.092, 0.098, 0.102 | 0.051, 0.058, 0.055 |
| 52 | f2_w0 | rhop | 0.749 | 0.534 | both lower | True | 0.740, 0.749, 0.755 | 0.560, 0.534, 0.521 |
| 52 | f2_w0 | rhopa | 1.981 | 0.880 | mixed (wall only) | False | 1.958, 1.980, 1.998 | 0.868, 0.951, 0.889 |
| 52 | f2_w8 | rhop | 0.574 | 0.353 | both lower | True | 0.566, 0.574, 0.581 | 0.363, 0.353, 0.343 |
| 52 | f2_w8 | rhopa | 1.519 | 0.582 | mixed (wall only) | False | 1.498, 1.519, 1.538 | 0.563, 0.629, 0.586 |

### H4: log-log slopes against log q (95 % seed-bootstrap interval)
| arm | metric | slope | low | high | points |
|:--|:--|---:|---:|---:|---:|
| f14_w0 | total | 1.192 | 1.171 | 1.213 | 12 |
| f14_w0 | wall | 1.239 | 1.225 | 1.253 | 12 |
| f14_w8 | total | 1.119 | 1.094 | 1.144 | 12 |
| f14_w8 | wall | 1.160 | 1.144 | 1.175 | 12 |
| f2_w0 | total | 1.501 | 1.487 | 1.521 | 12 |
| f2_w0 | wall | 1.306 | 1.286 | 1.326 | 12 |
| f2_w8 | total | 1.600 | 1.583 | 1.627 | 12 |
| f2_w8 | wall | 1.296 | 1.269 | 1.328 | 12 |
| rhop | total | 1.496 | 1.495 | 1.498 | 12 |
| rhop | wall | 1.527 | 1.512 | 1.540 | 12 |
| rhopa | total | 1.496 | 1.495 | 1.498 | 12 |
| rhopa | wall | 1.481 | 1.446 | 1.511 | 12 |

### Predictions (not blind; reported, none is a decision rule)
| prediction | value | registered | holds |
|:--|---:|:--|:--|
| P1_relops_ratio_nb52 | 0.317 | [0.3, 0.45] | True |
| P2_relmul_ratio_nb52 | 0.531 | [0.55, 0.75] | False |
| P3_wall_ratio_nb52 | 0.543 | [0.55, 0.8] | False |
| P4_total_over_rhopa_change_nb52 | 0.601 | <= 0.85 | True |
| P5_every_pair_passes_E0 | True | all pairs | True |
