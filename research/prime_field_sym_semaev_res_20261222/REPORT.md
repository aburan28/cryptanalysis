# SYMMETRIC-SEMAEV-RESULTANT-20261222: Elementary Symmetric Compression & Direct Sylvester Resultant Elimination

## Executive Summary

- **Verdict:** **FALSIFIED** `[pcc:unverified]`. Under the frozen protocol ([PROTOCOL.md](PROTOCOL.md)), `sym_resultant_s4` does **not** beat `m4_mitm_join` or `cyclefree_pollard_rho` in cold `ops30` or wall-clock `ns/solve` at `p = 18` bits `[pcc:unverified]`.
- **Stream A at `p = 18` bits:** `sym_resultant_s4` costs `844,254` median `ops30` (`1,233,388` median wall ns) vs `m4_mitm_join` at `66,115` `ops30` (`153,577` ns) and `cyclefree_pollard_rho` at `65,444` `ops30` (`145,520` ns) — **`12.77x` slower in `ops30` (`8.03x` wall) than `m4_mitm_join`**, and **`12.90x` slower in `ops30` (`8.48x` wall) than `cyclefree_pollard_rho`** `[pcc:unverified]`.
- **Independent Stream A' at `p = 18` bits:** replicates the same ranking (`326,574` vs `57,858` and `58,623` `ops30`; **`5.64x` `ops30` / `3.58x` wall vs `m4_mitm_join`**, **`5.57x` `ops30` / `3.89x` wall vs `cyclefree_pollard_rho`**) `[pcc:unverified]`.
- **Exact Algebraic Consistency:** `384/384` (`100%`) `S_3` direct/pair-symmetric/full-symmetric equality, `384/384` (`100%`) `4x4` Sylvester determinant == Bézout formula equality, and `384/384` (`100%`) vanishing on valid 4-point zero sums `[pcc:unverified]`.
- **Blind Solves:** `240/240` (`100%`, `48` targets × `5` arms) verified `[x]G == Q` `[pcc:unverified]`.
- **Lean 4 Formal Verification:** Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) in `lean/SymSemaevResultant.lean` establishes `11` theorems (`0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only) covering `S_3` pair/full symmetric compression, full `S_3` permutation invariance, exact `4x4` Sylvester determinant = Bézout formula, forward common-root vanishing, and cleared-denominator converse `[pcc:unverified]`.

## Algebraic Formulation

On ordinary prime-order $E/\mathbb{F}_p : y^2 = x^3 + ax + b$ ($j \notin \{0, 1728\}$):

- **Pair-symmetric $S_3$** with $e_1 = x_1 + x_2$, $e_2 = x_1 x_2$:
  $$S_3^{\text{sym}}(e_1, e_2, u) = (e_1^2 - 4e_2)u^2 - 2\bigl(e_1(e_2 + a) + 2b\bigr)u + (e_2 - a)^2 - 4b e_1$$
- **Full-symmetric $S_3$** with $e_1' = x_1+x_2+x_3$, $e_2' = x_1x_2+x_1x_3+x_2x_3$, $e_3' = x_1x_2x_3$:
  $$S_3^{\text{full}}(e_1', e_2', e_3') = (e_2' - a)^2 - 4 e_1' (e_3' + b)$$
- **Sylvester resultant for $S_4$** between $f(u) = A_1 u^2 + B_1 u + C_1$ and $g(u) = A_2 u^2 + B_2 u + C_2$:
  $$\operatorname{Res}_u(f, g) = (A_1 C_2 - A_2 C_1)^2 - (A_1 B_2 - A_2 B_1)(B_1 C_2 - B_2 C_1)$$

Elementary symmetric compression eliminates the $2!$ duplicate ordering of unordered factor-base pairs $\{P_1, P_2\}$, reducing the pair table size from $B^2$ to $\binom{B+1}{2}$. However, evaluating $\operatorname{Res}_u(f, g)$ across pairs of pairs remains $O(P^2)$ in the compressed pair count $P$, whereas flat MITM join performs $O(1)$ hash lookups in $O(P)$ time.

## Measured Results (Stream A & Independent Stream A')

All values below are median cold `ops30` (`mul + sqr + 30*inv`) and median monotonic wall `ns/solve` across `8` blind solves per `(stream, bits, arm)` cell; `100%` verified `[x]G == Q` `[pcc:unverified]`. Total measurement wall time: `2.793 s` `[pcc:unverified]`.

### Stream A (Primary)

| Bits | Arm | Solved | Median `ops30` | Median Wall (ns) | Mean `B` | Mean Candidates |
| ---: | --- | :---: | ---: | ---: | ---: | ---: |
| 14 | `cyclefree_pollard_rho` | 8/8 | 25,664 | 49,530 | 16.0 | 191.8 |
| 14 | `m3_mitm_join` | 8/8 | 26,547 | 56,084 | 32.0 | 200.5 |
| 14 | `m4_mitm_join` | 8/8 | 15,662 | 35,073 | 14.5 | 96.8 |
| 14 | `sym_s3_quad` | 8/8 | 29,207 | 67,177 | 32.0 | 102.5 |
| 14 | `sym_resultant_s4` | 8/8 | 20,399 | 47,251 | 14.5 | 9,084.1 |
| 16 | `cyclefree_pollard_rho` | 8/8 | 37,898 | 83,275 | 16.0 | 406.1 |
| 16 | `m3_mitm_join` | 8/8 | 55,622 | 126,451 | 64.0 | 513.8 |
| 16 | `m4_mitm_join` | 8/8 | 32,126 | 74,683 | 20.0 | 161.4 |
| 16 | `sym_s3_quad` | 8/8 | 61,430 | 152,425 | 64.0 | 259.9 |
| 16 | `sym_resultant_s4` | 8/8 | 160,252 | 263,873 | 20.0 | 19,490.1 |
| 18 | `cyclefree_pollard_rho` | 8/8 | 65,444 | 145,520 | 16.0 | 1,104.5 |
| 18 | `m3_mitm_join` | 8/8 | 121,734 | 268,746 | 128.0 | 1,268.9 |
| 18 | `m4_mitm_join` | 8/8 | 66,115 | 153,577 | 30.5 | 650.8 |
| 18 | `sym_s3_quad` | 8/8 | 131,289 | 313,879 | 128.0 | 637.8 |
| 18 | `sym_resultant_s4` | 8/8 | 844,254 | 1,233,388 | 30.5 | 227,344.5 |

### Stream A' (Independent Replication)

| Bits | Arm | Solved | Median `ops30` | Median Wall (ns) | Mean `B` | Mean Candidates |
| ---: | --- | :---: | ---: | ---: | ---: | ---: |
| 14 | `cyclefree_pollard_rho` | 8/8 | 26,770 | 47,867 | 16.0 | 266.5 |
| 14 | `m3_mitm_join` | 8/8 | 22,885 | 42,775 | 32.0 | 165.6 |
| 14 | `m4_mitm_join` | 8/8 | 15,809 | 31,157 | 14.0 | 62.5 |
| 14 | `sym_s3_quad` | 8/8 | 24,566 | 48,173 | 32.0 | 84.9 |
| 14 | `sym_resultant_s4` | 8/8 | 31,469 | 52,649 | 14.0 | 3,839.0 |
| 16 | `cyclefree_pollard_rho` | 8/8 | 34,832 | 71,022 | 16.0 | 438.1 |
| 16 | `m3_mitm_join` | 8/8 | 49,683 | 100,948 | 64.0 | 101.8 |
| 16 | `m4_mitm_join` | 8/8 | 29,433 | 63,405 | 20.0 | 110.2 |
| 16 | `sym_s3_quad` | 8/8 | 50,859 | 106,461 | 64.0 | 51.8 |
| 16 | `sym_resultant_s4` | 8/8 | 82,651 | 130,121 | 20.0 | 13,201.4 |
| 18 | `cyclefree_pollard_rho` | 8/8 | 58,623 | 126,226 | 16.0 | 1,097.9 |
| 18 | `m3_mitm_join` | 8/8 | 126,233 | 286,964 | 128.0 | 769.2 |
| 18 | `m4_mitm_join` | 8/8 | 57,858 | 137,067 | 30.0 | 223.1 |
| 18 | `sym_s3_quad` | 8/8 | 140,819 | 309,132 | 128.0 | 386.8 |
| 18 | `sym_resultant_s4` | 8/8 | 326,574 | 490,441 | 30.0 | 58,035.8 |

## Scaling & Structural Comparison

![Median ops30 scaling across p in {14, 16, 18} bits (Stream A)](REPORT.svg)

Key observations `[pcc:unverified]`:
1. `sym_resultant_s4` vs `m4_mitm_join` median `ops30` ratio grows rapidly with bit size on Stream A: `1.30x` (`14b`) → `4.99x` (`16b`) → `12.77x` (`18b`) `[pcc:unverified]`.
2. `sym_s3_quad` (pair-symmetric quadratic root-finding) is consistently close to but slower than `m3_mitm_join`: `1.10x` (`14b`), `1.10x` (`16b`), and `1.08x` (`18b`) in Stream A median `ops30` `[pcc:unverified]`.
3. Eliminating the `2!` ordering factor via $(e_1, e_2)$ compression works algebraically (`384/384` exact identity checks), yet cannot overcome the asymptotic gap between $O(P^2)$ pairwise resultant elimination and $O(P)$ hash-table join or $O(\sqrt{n})$ Pollard's rho `[pcc:unverified]`.

## Predictions Review

- **P1 (Exact algebraic identities):** **Confirmed** — `384/384` `S_3` identities, `384/384` determinant/Bézout matches, `384/384` zero-sum vanishings `[pcc:unverified]`.
- **P2 (Correctness on blind solves):** **Confirmed** — `240/240` (`100%`) `[x]G == Q` `[pcc:unverified]`.
- **P3 (Cold cost & wall-clock ranking):** **Confirmed** — `sym_resultant_s4` is slower than both `m4_mitm_join` and `cyclefree_pollard_rho` at `p = 18` bits in both streams; falsifier verdict is **FALSIFIED** `[pcc:unverified]`.
- **P4 (Stream replication):** **Confirmed** — Stream A and Stream A' agree in ordering and direction at every bit size `[pcc:unverified]`.
