# Report: ODD-CHAR-SMITH-QUARTIC-20261222

## Executive Summary
We investigated `LEAD-TRF-odd-char-descent-smith-quartic` using three smooth non-hyperelliptic genus-3 plane quartic families over odd primes $q \ge 5$: Family A (split Ciani $V_4$-quartic over $\mathbb{F}_q$), Family B ($C_3$-twisted Ciani $\mathbb{F}_{q^3}$-descent plane quartic over $\mathbb{F}_q$), and Family C ($S_3$-symmetric subfield slice) [pcc:unverified].
- **Exact `L`-polynomial decomposition (`0` violations):** Family A satisfies Kani–Rosen $L_{Q_A}(T) = L_{E_1}(T) L_{E_2}(T) L_{E_3}(T)$ on **`45 / 45` (`100.0%`)** checked smooth curves across $q \in \{5, 7, 11\}$ [pcc:unverified]. Family B satisfies Galois descent $L_{Q_B}(T) = 1 - t_{E_1} T^3 + q^3 T^6$ on **`15 / 15` (`100.0%`)** checked smooth curves across $q \in \{5, 7, 11\}$ [pcc:unverified].
- **Falsifier F1 (Ordinary non-subfield coverage) — `PASS`:** Family B realizes **`4 / 28` (`14.29%`)** at $q=5$, **`12 / 58` (`20.69%`)** at $q=7$, and **`26 / 120` (`21.67%`)** at $q=11$ distinct ordinary non-subfield $\mathrm{Res}_{\mathbb{F}_{q^3}/\mathbb{F}_q}(E)$ traces (all with $4 \mid \#E_1(\mathbb{F}_{q^3})$), whereas Family A realizes **`0 / 206` (`0.00%`)** and Family C realizes **`0 / 206` (`0.00%`)** [pcc:unverified].
- **Falsifier F2 (Cold blind DLP speedup at $q=19$) — `FALSIFIED`:** Across `40 / 40` (`100.0%`) verified blind `[x]G == Q` solves on Stream A + Stream A' and `4 / 4` planted controls (`q ∈ {11, 13, 17, 19}`), cold total `plane_quartic_ic` cost (including `2` Pollard-rho anchor solves charged to `linalg_ops`) is **`2.3969x`** (Stream A) and **`2.3429x`** (Stream A') of `cyclefree_pollard_rho` at $q=19$, failing the `< 1.0x` cold total-ops falsifier [pcc:unverified]. Once built, amortized blind target descent drops to **`53` ops (`0.1021x` of rho)** on Stream A and **`32` ops (`0.0613x` of rho)** on Stream A', with amortized wall-clock **`95,321 ns` vs `104,488 ns` (`0.91x`)** and **`91,275 ns` vs `109,395 ns` (`0.83x`)** at $q=19$ [pcc:unverified].
- **Lean 4 formalization:** [lean/SmithQuarticDescent.lean](lean/SmithQuarticDescent.lean) proves `9` theorems (`0 sorry`, standard axioms `[propext, Quot.sound]` only; see [lean/axioms.txt](lean/axioms.txt)) covering Riemann–Hurwitz ramification (`4` points), the Ciani completing-the-square quotient identity, the split vs Weil-restriction $L$-polynomial formulas, the subfield trace identity $s^3 - 3qs$, and $V_4$ involution structure [pcc:unverified].

## Coverage & `L`-Polynomial Results

| `q` | Ordinary Non-Subfield Total | Family A Smooth | Family A `L`-Poly OK | Family A Hits | Family B Smooth | Family B `L`-Poly OK | Family B Hits (`%`) | Family B `4 \| #E_1` | Family C Hits |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 28 | 750 | 15 / 15 | 0 (0.00%) | 3,124 | 5 / 5 | 4 (14.29%) | 3,124 / 3,124 | 0 (0.00%) |
| 7 | 58 | 1,067 | 15 / 15 | 0 (0.00%) | 3,386 | 5 / 5 | 12 (20.69%) | 3,386 / 3,386 | 0 (0.00%) |
| 11 | 120 | 1,369 | 15 / 15 | 0 (0.00%) | 3,648 | 5 / 5 | 26 (21.67%) | 3,648 / 3,648 | 0 (0.00%) |

Every empirical entry in the table above is `[pcc:unverified]`.

## Cold Blind DLP Recovery (Family B, Stream A + Stream A')

| `q` | `r` | `FB` Solved / Size | Rank | Lines Split | Anchor+Linalg Ops | Stream A IC Total / Rho | Stream A Descent / Rho | Stream A' IC Total / Rho | Stream A' Descent / Rho | Planted Control |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| 11 | 173 | 12 / 12 | 12 | 9 | 1,214 | 1,304 / 299 (4.36x) | 14 / 299 (0.05x) | 1,308 / 313 (4.18x) | 18 / 313 (0.06x) | PASS |
| 13 | 563 | 14 / 14 | 14 | 14 | 858 | 974 / 392 (2.48x) | 20 / 392 (0.05x) | 1,029 / 407 (2.53x) | 75 / 407 (0.18x) | PASS |
| 17 | 1,213 | 18 / 18 | 18 | 18 | 996 | 1,144 / 467 (2.45x) | 23 / 467 (0.05x) | 1,161 / 486 (2.39x) | 40 / 486 (0.08x) | PASS |
| 19 | 1,699 | 20 / 20 | 20 | 22 | 1,041 | 1,244 / 519 (2.40x) | 53 / 519 (0.10x) | 1,223 / 522 (2.34x) | 32 / 522 (0.06x) | PASS |

All `40 / 40` blind targets verified `[x]G == Q` (`5/5` per stream per prime) [pcc:unverified]. Total runtime was `1,726 ms` [pcc:unverified]. Every empirical entry above is `[pcc:unverified]`.

### Wall-Clock Comparison (`ns/solve`, Amortized Build + Solve)

| `q` | Stream A IC `ns` | Stream A Rho `ns` | Stream A Neg-Rho `ns` | Stream A' IC `ns` | Stream A' Rho `ns` | Stream A' Neg-Rho `ns` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 11 | 78,282 | 59,400 | 122,605 | 79,124 | 62,194 | 61,994 |
| 13 | 59,618 | 77,968 | 152,851 | 70,684 | 80,772 | 77,717 |
| 17 | 84,257 | 99,040 | 179,792 | 87,793 | 99,069 | 179,622 |
| 19 | 95,321 | 104,488 | 187,594 | 91,275 | 109,395 | 194,053 |

Every empirical entry above is `[pcc:unverified]`.

## Key Findings & Comparison to Prior Work
1. **Contrast with `TRIGONAL-RES-N3-PARITY-20261222`:** Cyclic $C_3$ Picard curves realized `0 / 1,172` (`0.00%`) ordinary non-subfield $\mathrm{Res}_{\mathbb{F}_{q^3}/\mathbb{F}_q}(E)$ traces [pcc:unverified]. By contrast, $C_3$-twisted Ciani smooth plane quartics (Family B) realize `14.29%–21.67%` of all ordinary non-subfield traces across $q \in \{5, 7, 11\}$, with `0` supersingular hits and `100%` satisfying $4 \mid \#E_1(\mathbb{F}_{q^3})$ (`10,158 / 10,158` smooth curves) [pcc:unverified].
2. **Exact algebraic obstruction for split Ciani (Family A) and $S_3$-symmetric slice (Family C):** Family A always decomposes over $\mathbb{F}_q$ as $\mathrm{Jac}(Q_A) \sim E_1 \times E_2 \times E_3$, so $L_{Q_A}(T) = \prod_{i=1}^3 (1 - t_i T + q T^2)$ cannot match a non-split Weil-restriction $L$-polynomial (`0 / 206` hits) [pcc:unverified]. Family C ($\alpha, \beta \in \mathbb{F}_q$) restricts $E_1$ to $\mathbb{F}_q$, yielding strictly subfield traces $t = s^3 - 3qs$ (`0 / 206` hits) [pcc:unverified].
3. **Why cold total ops loses to `cyclefree_pollard_rho` at $q=19$:** The fully-split $\mathbb{F}_q$-rational lines on $Q_B(\mathbb{F}_q)$ achieve full rank (`20 / 20` at $q=19$, `18 / 18` at $q=17$, `14 / 14` at $q=13$), but solving the free affine scale / hyperplane constant $D_0$ uses `2` Pollard-rho anchor calls (`1,041` ops at $q=19$), which exceeds a single target's rho cost (`519–522` ops) [pcc:unverified]. Replacing the anchor rho solves with a direct divisor-map / pure line-relation basis or amortizing across multiple targets drops per-target cost to `32–53` ops (`0.06x–0.10x` of rho) [pcc:unverified].
4. **Protocol note:** During implementation we caught and corrected two exact polynomial coefficient formulas: $a_3 = -(t_1 t_2 t_3 + 2q(t_1+t_2+t_3))$ for $\prod_{i=1}^3(1 - t_i T + q T^2)$ (previously missing the factor of `2`) and $N_3 = q^3 + 1 - 3 t_E$ for the $q=11$ check [pcc:unverified]. Frozen files (`PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`) were left untouched after Commit 1.

## Artifacts
- Protocol: [PROTOCOL.md](PROTOCOL.md) | Predictions: [PREDICTIONS.md](PREDICTIONS.md) | Seeds: [SEEDS.json](SEEDS.json)
- Raw measurements: [results/measurements.json](results/measurements.json)
- Rust crate: [native/src/main.rs](native/src/main.rs) (`#![forbid(unsafe_code)]`, zero external deps, `3/3` tests passing, `0` clippy warnings)
- Lean 4 proof: [lean/SmithQuarticDescent.lean](lean/SmithQuarticDescent.lean) (`9` theorems, `0 sorry`, axioms `[propext, Quot.sound]`; [lean/axioms.txt](lean/axioms.txt))
- Benchmark record: `benchmarks/records/`
- Otto lab: [otto_lab/ledger.jsonl](otto_lab/ledger.jsonl)
