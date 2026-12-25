Regression `jacobi-g2-off-curve` (`run --genus 2 --d1 1,1:5 --d2 1,1:5`): exit 2, message `usage: invalid divisor: u does not divide v² + hv − f`.

| curve | source | field | N bits | planted k | solve | recovered | exit | s | verify k | verify k+1 |
|:--|:--|:--|--:|--:|:--|--:|--:|--:|:--|:--|
| `jacobi-hec-g2` | jacobi | F_641 | 19 | 292765 | run | 292765 | 0 | 0.2 | holds (exit 0) | fails (exit 1) |
| `jacobi-hec-g3` | jacobi | F_281 | 17 | 68650 | run | 68650 | 0 | 0.3 | holds (exit 0) | fails (exit 1) |
| `jacobi-hec-g6` | jacobi | F_53 | 18 | 71165 | run | 71165 | 0 | 0.3 | holds (exit 0) | fails (exit 1) |
| `jacobi-picard` | jacobi | F_313 | 17 | 103986 | run | 103986 | 0 | 0.8 | holds (exit 0) | fails (exit 1) |
| `jacobi-three-point` | jacobi | F_2676997 | 17 | 68650 | rho | 68650 | 0 | 4.6 | holds (exit 0) | fails (exit 1) |
| `jacobi-picard-p128` | jacobi | F_1809206053262137825543 | 21 | 407266 | rho | 407266 | 0 | 33.5 | holds (exit 0) | fails (exit 1) |
| `supersingular-hec-g3-p128` | supersingular | F_2446801671252801817133 | 22 | 1457396 | rho | 1457396 | 0 | 8.7 | holds (exit 0) | fails (exit 1) |
| `subfield-hec-f3e61` | subfield | F_3^61 | 21 | 1125386 | rho | 1125386 | 0 | 4.6 | holds (exit 0) | fails (exit 1) |
| `subfield-pq-f5e29` | subfield | F_5^29 | 19 | 216414 | rho | 216414 | 0 | 18.4 | holds (exit 0) | fails (exit 1) |
| `custom-pq-f103` | custom | F_103 | 17 | 98267 | run | 98267 | 0 | 0.6 | holds (exit 0) | fails (exit 1) |
| `lattice-g2` | custom | F_211 | 8 | 3 | run (planted) | 3 | 0 | 0.2 | holds (exit 0) | fails (exit 1) |
