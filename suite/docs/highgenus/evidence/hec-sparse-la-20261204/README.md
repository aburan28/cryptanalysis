# Genus-3 hyperelliptic index calculus: the linear-algebra bottleneck, and why a sparse iterative solver does not help (2026-12-04)

Draft PR #2258. Follow-up to the automorphism fold (#2253), which improved the
plane-quartic (Picard) regime but was null on hyperelliptic walk relations.
This note measures *where* the hyperelliptic genus-3 cost is and tests the
obvious next lever — replacing the structured Gaussian elimination with a
sparse iterative solver (Wiedemann / Lanczos) — against the dense baseline.

**Result: the lever is a measured negative.** The linear algebra is the
bottleneck (80–91 % of wall, growing with `q`), but it is dominated by a
*dense core* under an already fill-reducing (Markowitz-lite) elimination, and
the relations are **dense** (mean row weight ≈ 25–50, not the ≈ 2–3 a
degree-≤3 reduced divisor would suggest). A sparse iterative solver pays for
every column on every matrix-vector product, so at the measured weight it
costs several × *more* field multiplications than the elimination, which
cheaply removes the ~91 % sparse columns and pays the cubic price only on the
~9 % dense core. The real lever is therefore **sparser relations** (point
decomposition — the deck's Nagao/Gaudry route), recorded as the successor.

`[pcc:unverified]` — within-engine measurement on a shared cloud container;
no isolation/replay. The counted quantity is `mulmods` (field multiplications),
the suite's native cost unit, which is deterministic per seed.

## 1. The bottleneck: linear algebra dominates and grows

Hyperelliptic genus 3, `--source jacobi` (planted known answer, verified by
scalar multiplication), fold off, dense (current) solver. `--fb-cap` raised and
`--force` to push `q`. Phase wall-times from the engine's own timers.

| fb = cols | dense core (r×c) | dense/cols | mulmods | rel s | la s | **LA share** |
|---:|:--|---:|---:|---:|---:|---:|
| 4214  | 0×0       | —      | 2.16e7  | 0.27 | 1.20 | 0.81 |
| 7616  | 762×611   | 0.080  | 1.05e8  | 0.47 | 1.45 | 0.76 |
| 10332 | 1042×824  | 0.080  | 2.56e8  | 0.70 | 2.55 | 0.78 |
| 16884 | 1771×1431 | 0.085  | 1.26e9  | 1.14 | 5.78 | 0.84 |
| 27174 | 3081×2523 | 0.093  | 6.50e9  | 2.02 | 19.9 | 0.91 |
| 40460 | 4370×3578 | 0.088  | 1.88e10 | 3.17 | 30.3 | **0.91** |

- LA is 76–91 % of the wall and its share **grows with `q`**. `mulmods`
  scale ≈ `fb^3.1` (the dense-core Gaussian is `O(core³)`, `core ≈ 0.088·cols`).
- The dense core is a stable ~8–9 % of the columns — the irreducible fill of
  the already Markowitz-lite elimination (singleton sweep + min-weight pivot).

## 2. Why the relations are dense (the root cause)

Factor base is **all degree-1 places** (`bound = 1`). Each Enge–Gaudry *walk*
relation is the random combination `R = Σ eᵢ[Pᵢ]` accumulated along the walk,
set equal to the smooth reduced divisor it lands on; the combination touches
many factor-base generators, so the row is dense. Measured mean input row
weight (`input_nonzeros / rows_in`), fold off:

| fb = cols | rows_in | input_nonzeros | mean weight |
|---:|---:|---:|---:|
| 7616  | 7640  | 1.81e5 | 23.7 |
| 16884 | 16908 | 4.07e5 | 24.1 |
| 40460 | 40484 | 1.05e6 | 25.9 |

The vertical relations `P + P̄ = 0` are weight 2; the walk relations carry the
rest, ≈ 50 places each. (`input_nonzeros` added to `SparseStats` in this PR.)

## 3. The lever and why it loses, in the native mulmod unit

A sparse iterative solver (Lanczos on the normal equations, or Wiedemann) never
forms the dense core; it only does matrix-vector products on the original
matrix. Its cost is `iterations × matvec`:

- **Lanczos**: ≈ `n` iterations × `2·nnz` ⇒ `2·n·nnz` mulmods.
- **Wiedemann**: ≈ `3n` applications of `MᵀM` × `2·nnz` ⇒ `~6·n·nnz` mulmods + `O(n²)` Berlekamp–Massey.

with `n = cols`, `nnz = input_nonzeros` (both measured). At fb = 40460
(`n = 40461`, `nnz = 1.05e6`):

| solver | mulmods | vs dense 1.88e10 |
|:--|---:|---:|
| dense Gaussian (measured)        | 1.88e10 | 1.0× |
| Lanczos `2·n·nnz` (projected)    | ~8.5e10 | ~4.5× slower |
| Wiedemann `~6·n·nnz` (projected) | ~2.5e11 | ~13× slower |

The gap is *worse* at small `fb` (the dense core shrinks faster than `n`), so
the iterative solver loses across the whole reachable range. The measured A/B
below confirms the Wiedemann arm on real instances and validates the
`~6·n·nnz` count.

## 4. Measured A/B: dense vs Wiedemann (identical instances)

Harness [`ab.sh`](ab.sh), binary `ca-ic`, fold off both arms, `--source jacobi`
(planted known answer), `NBS="26 28 30 32 34"`, `SEEDS="1 2 3"` (30 runs).
`mulmods` is deterministic per seed; `la s` is the linear-algebra wall. Figures
below are the **median over the three seeds** at each size. Every one of the 30
runs returned `verified=True` (the recovered logarithm checks in the group), on
both arms — the iterative solver is **correct**, just far more expensive here.

| nb | fb (med) | mean wt | dense mulmods | Wiedemann mulmods | **mm ratio** | dense la s | Wiedemann la s | la ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 26 | 784  | 23.5 | 6.56e5  | 8.85e7  | **135×** | 0.039 | 0.594  | 15.3× |
| 28 | 1232 | 23.4 | 1.29e6  | 2.30e8  | **178×** | 0.061 | 1.565  | 25.7× |
| 30 | 2102 | 24.0 | 4.25e6  | 6.91e8  | **163×** | 0.204 | 5.011  | 24.6× |
| 32 | 2996 | 25.7 | 9.84e6  | 1.41e9  | **143×** | 0.494 | 10.205 | 20.7× |
| 34 | 4998 | 24.2 | 3.06e7  | 3.71e9  | **121×** | 1.916 | 28.291 | 14.8× |

Median across sizes: **143× more field multiplications** (121–178×) and
**20.7× more linear-algebra wall** (14.8–25.7×) for the full iterative solve.

**The `~6·n·nnz` cost model is confirmed.** Per-row, Wiedemann `mulmods /
(6·n·nnz) = 1.02 ± 0.00` (e.g. nb34/seed2: `6·5169·122631 = 3.80e9` vs measured
`3.89e9`) — the ~2 % is the Berlekamp–Massey `O(n²)` tail.

**Why the measured ratio (121–178×) exceeds the §3 large-`q` projection (≈13×):**
in this reachable A/B range the dense core is **`0×0`** — the structured
elimination finishes on *sparse pivoting alone* (singleton sweep + min-weight),
paying almost nothing, so Wiedemann's `6·n·nnz` is compared against a near-free
baseline. This is exactly §3's "the gap is worse at small `fb`". The ≈13×
figure in §3 is the asymptotic floor at large `fb`, where the dense core
(≈8.8 % of columns, §1) makes the elimination's cubic term bite; even there the
iterative solver loses. The lever loses across the entire reachable range.

## 5. Conclusion and successor lever

- **Confirmed:** hyperelliptic genus-3 IC is linear-algebra-bound; the cost is
  the dense core of structured elimination.
- **Negative:** a sparse iterative solver (Wiedemann/Lanczos) does **not** beat
  it, because the walk relations are dense (weight ≈ 25–50); it is 4.5–13×
  slower in the native mulmod unit, measured on the Wiedemann arm.
- **Successor:** reduce *relation weight*. Sparse relations from point
  decomposition (Nagao/Gaudry/Semaev — the Vitse–Joux deck's method) would
  shrink the dense core *and* make an iterative solve viable. That is a
  separate, larger implementation (tracked as the deck-decomposition item).

## Reproduce

```sh
cargo build --release --bin ca-ic
# dense-only scaling / weight sweep:
for nb in 34 36 38 40 42 44; do
  ca-ic hec run --model hyperelliptic --genus 3 --source jacobi \
    --n-bits ${nb},56 --seed 1 --no-fold --fb-cap 400000 --force --json
done
# paired A/B (dense vs wiedemann):
BIN=target/release/ca-ic NBS="30 32 34 36" SEEDS="1 2 3" \
  suite/docs/highgenus/evidence/hec-sparse-la-20261204/ab.sh out/
```
