# RES-JAC-SCALE-N3-N5-20261222 — Frozen Protocol

## Scientific Question

Independent replication and scaling follow-up to PR `#3286` (which reported
`Res_{F_{q^3}/F_q}(E)` `L`-polynomial matches among smooth genus-3 curves at
`q = 2: 75.0%`, `q = 3: 80.0%`, `q = 5: 89.3%`, `q = 7: 96.6%` `[pcc:unverified]`,
and observed odd-`q` hyperelliptic matches hitting only even `t_E` while smooth
plane quartics hit both parities `[pcc:unverified]`).

### Part A — Independent `n = 3` Replication & Scaling (`q = 5, 7, 11, 13`)

Using fresh independent deterministic seeds (`SEEDS.json`, SplitMix64):

1. Replicate `q = 5` and `q = 7`, and scale to `q = 11` and `q = 13`, for BOTH
   curve families of genus 3:
   - **Odd-`q` hyperelliptic genus 3**: smooth `y^2 = f(x)` with squarefree `f`
     over `F_q` of degree `7` or `8` (monic, sampled uniformly from random
     coefficients; smoothness checked via `gcd(f, f') = 1` in `F_q[x]`).
   - **Smooth plane quartic (non-hyperelliptic genus 3)**: smooth homogeneous
     quartic `F(X, Y, Z) = 0` in `P^2(F_q)` (15 monomials; smoothness checked
     exhaustively over `P^2(F_q)`? No — **algebraic smoothness** over
     `F_q`-bar is required! We check no singular point in `P^2(F_q)` AND no
     singular point in `P^2(F_{q^2})` / `P^2(F_{q^3})` for a fast necessary
     screen, OR exact projective smoothness via Jacobian criterion. For the
     exact census we declare our smoothness check explicitly in `native/` and
     measure `P(F_q)`, `P(F_{q^2})`, `P(F_{q^3})` directly on curves passing the
     Jacobian non-singularity check over `F_q`, `F_{q^2}`, `F_{q^3}` — note that
     for a quartic, singular points can exist over extensions up to deg 9, so
     we also verify `a_1, a_2, a_3` satisfy the Weil bounds `|a_1| <= 6*sqrt(q)`,
     `|a_2| <= 15*q`, `|a_3| <= 20*q^(3/2)` and the Riemann hypothesis / real
     roots of the Weil polynomial in `[-2*sqrt(q), 2*sqrt(q)]` for every
     matched curve!).
2. For each curve, compute exact point counts `N_1 = #C(F_q)`, `N_2 = #C(F_{q^2})`,
   `N_3 = #C(F_{q^3})`, derive `(a_1, a_2, a_3)` by Newton's identities:
   - `a_1 = N_1 - (q + 1)`
   - `a_2 = (N_2 - (q^2 + 1) + a_1^2) / 2`
   - `a_3 = (N_3 - (q^3 + 1) + a_1 (N_2 - (q^2 + 1)) + a_2 a_1) / 3`
3. Record:
   - **Slice density**: fraction of smooth sampled curves with `(a_1, a_2) = (0, 0)`.
   - **Weil restriction match**: `(a_1, a_2) = (0, 0)` with `a_3 = -t_E` where
     `t_E = -a_3` is in the Hasse interval `|t_E| <= 2*sqrt(q^3)`, ordinary
     (`p ∤ t_E`), and non-subfield (`t_E != t_0^3 - 3 q t_0` for all
     `|t_0| <= 2*sqrt(q)`).
   - **Parity split**: counts of even `t_E` vs odd `t_E` ordinary non-subfield
     targets hit by hyperelliptic vs plane quartic curves.
   - **Target coverage**: fraction of all ordinary non-subfield `t_E` values in
     `[-floor(2*sqrt(q^3)), floor(2*sqrt(q^3))]` hit at least once.

### Part B — `n = 5` Genus-5 Sparsity Check (`q = 2, 3`)

The Weil restriction `Res_{F_{q^5}/F_q}(E)` has `L`-polynomial
`L_Res(T) = 1 - t_E T^5 + q^5 T^{10}` (`P_Res(T) = T^{10} - t_E T^5 + q^5`),
requiring `a_1 = a_2 = a_3 = a_4 = 0` and `a_5 = -t_E`.

Sample smooth genus-5 curves and compute exact `(a_1, a_2, a_3, a_4, a_5)` via
Newton's identities from `N_1, ..., N_5`:
- **`q = 3`**: smooth genus-5 hyperelliptic curves `y^2 = f(x)` over `F_3` with
  monic squarefree `f` of degree `11` or `12`.
- **`q = 2`**: smooth genus-5 Artin-Schreier curves `y^2 + y = f(x)` over `F_2`
  with `deg(f) = 11` (genus `g = (deg(f) - 1) / 2 = 5`, smooth for every odd-degree
  polynomial `f` over `F_2` because `d/dy(y^2 + y + f(x)) = 1 != 0` everywhere on
  the affine patch and there is a single smooth branch at infinity).

Measure the `(a_1, a_2, a_3, a_4) = (0, 0, 0, 0)` slice density and compare to
the `q^{-4}` scaling heuristic (`2^{-4} = 6.25%` `[pcc:unverified]`,
`3^{-4} = 1.23%` `[pcc:unverified]`).

## Pre-registered Sample Budgets

### Part A (`n = 3`)
| `q` | Hyperelliptic samples | Plane quartic samples |
|-----|----------------------:|----------------------:|
| 5   | 200,000               | 200,000               |
| 7   | 200,000               | 200,000               |
| 11  | 250,000               | 150,000               |
| 13  | 250,000               | 100,000               |

Note: For plane quartics, exact `(N_1, N_2, N_3)` uses projective point
enumeration over `P^2(F_{q^k})`. At `q = 13`, `#P^2(F_{13^3}) = 4,829,007`, so
we only evaluate `N_2` when `a_1 = 0` and only evaluate `N_3` when
`(a_1, a_2) = (0, 0)`! (This is mathematically exact because we only need `a_2`
on the `a_1 = 0` slice and `a_3` on the `(a_1, a_2) = (0, 0)` slice.)
Wait: for Part A slice density and exact `t_E` hit census, early-exit filtering
on `a_1 = 0` then `a_2 = 0` is 100% lossless and makes `q = 11, 13` blazingly
fast in zero-dep Rust!

### Part B (`n = 5`)
| `q` | Family          | Samples |
|-----|-----------------|--------:|
| 2   | Artin-Schreier  | 100,000 |
| 3   | Hyperelliptic   | 100,000 |

## Pre-registered Falsifier

At `n = 3` (`q = 11, 13`), the hypothesis fails if **EITHER**:
1. **Parity falsifier:** The odd-`q` hyperelliptic even-`t_E` parity law breaks `[pcc:unverified]`
   (an ordinary non-subfield **odd** `t_E` hit occurs on a smooth genus-3
   hyperelliptic curve at `q = 11` or `q = 13`) `[pcc:unverified]`.
2. **Density falsifier:** The `(a_1 = 0, a_2 = 0)` smooth plane-quartic slice
   density stays `> 1%` (`> 0.01`) at `q = 13` (violating `O(q^{-2})` scaling,
   since `13^{-2} ≈ 0.00592` `[pcc:unverified]`).

## Formal & Engineering Gates

1. Zero-dependency `#![forbid(unsafe_code)]` Rust crate in `native/` passing
   `cargo test --release` and `cargo clippy --all-targets -- -D warnings`.
2. Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) proof in
   `lean/WeilResParity.lean` with `0 sorry` and standard axioms only, proving:
   - Odd-`q` hyperelliptic point-count parity (`#C(F_q) mod 2 = W_1 mod 2`),
   - `a_1 mod 2 = W_1 mod 2` (since `q + 1` is even),
   - Genus-3 Weil-restriction congruence `L_C(1) mod 2 = t_E mod 2` and
     `t_E mod 2 = N_3 mod 2` on the `(a_1 = 0, a_2 = 0)` slice.
3. Closed `measured` bench record via `tools/benchrec.py` with `commit_dirty: false`.
4. `otto_lab/` passing `/home/adamburan/work/otto/bin/otto audit --reverify` exit `0`.
5. `REPORT.{md,svg,pdf}` all `< 64 KiB`, `otto lint-prose` exit `0`.
6. Every empirical number/claim in `.md` files and PR body tagged `[pcc:unverified]`.
   Zero `PCC-*` IDs minted.
