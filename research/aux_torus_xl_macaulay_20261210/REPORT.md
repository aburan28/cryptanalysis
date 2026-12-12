# Auxiliary-torus quadratic towers do not yield early XL certificates

- **Date:** 2026-12-10
- **Status:** negative toy-scale evidence; independent replay required
- **Scope:** public toy parameters only; no production-key or third-party target
- **Related problem record:** `problems/ecdlp-semaev-encoding-floor.md`

## Question

Can the norm-one torus membership encoding avoid the high-degree membership
floor by replacing

```text
H(u) = rad(T_N(u) - 1) = 0
```
with the quadratic Chebyshev tower

```text
y_{j+1} = 2*y_j^2 - 1,     y_s = 1,     N = 2^s,
```
inside an XL/F4/Macaulay solver?

The tower lowers every membership generator to degree two, but adds `s`
auxiliary variables per unknown coordinate. The question is whether that
tradeoff produces an early-degree inconsistency certificate for unsuccessful
targets, or any pre-certificate separation from a solvable control.

All rank profiles and multiplication counts below are imported toy-session
measurements and are marked `[pcc:unverified]`. They are not a verified PCC
claim, not a benchmark record, and not a general asymptotic theorem.

## Systems

For `m = 2`, solve

```text
S3(x1, x2, xR) = 0
```
with an independent quadratic tower for each of `x1` and `x2`. For `N = 2^s`
there are `n = 2 + 2s` variables.

For the corrected `m = 3` low-degree split, solve

```text
S3(x1, x2, w) = 0,
S3(w, x3, xR) = 0,
```
with quadratic towers on `x1`, `x2`, and `x3`. For `N = 2^s` there are
`n = 4 + 3s` variables. This correction matters: an earlier draft constrained
`S3(x1, x2, 0)` and was not a valid three-summand split.

Rows are all monomial multiples of the input polynomials at each total degree.
The reported rank is exact dense modular elimination over `F_p`; deficit means
`columns - rank`.

## `m = 2` rank profiles

### `N = 4`, `p = 191`, `n = 6`

An unsuccessful target (chosen outside the curve) gave:

| Macaulay degree | rank | columns | deficit |
|---:|---:|---:|---:|
| 2 | 17 | 28 | 11 |
| 3 | 69 | 84 | 15 |
| 4 | 195 | 210 | 15 |
| 5 | 451 | 462 | 11 |
| 6 | 919 | 924 | 5 |
| 7 | 1715 | 1716 | 1 |
| 8 | 3003 | 3003 | 0 |

The first full-row-rank inconsistency certificate is therefore at degree 8.
A solvable torus-grid control had the same profile through degree 7 and
`3002/3003` at degree 8. XL did not distinguish failure from success before
the full certificate degree in this control.

### `N = 8`, `p = 191`, `n = 8`

An unsuccessful target gave:

| Macaulay degree | rank | columns | deficit |
|---:|---:|---:|---:|
| 2 | 23 | 45 | 22 |
| 3 | 123 | 165 | 42 |
| 4 | 439 | 495 | 56 |
| 5 | 1231 | 1287 | 56 |
| 6 | 2961 | 3003 | 42 |
| 7 | 6413 | 6435 | 22 |
| 8 | 12863 | 12870 | 7 |

No certificate occurred through degree 8. Dense elimination at degree 8 used
about `1.45e10` counted modular multiplications.

### Larger towers

| `N` | `p` | `n` | degrees computed | terminal deficit | certificate found? |
|---:|---:|---:|---|---:|---|
| 16 | 191 | 10 | 2..6 | 210 | no |
| 32 | 191 | 12 | 2..5 | 627 | no |

The degree-by-degree deficits for `N = 16` were `37, 93, 162, 210, 210`; for
`N = 32` they were `56, 176, 385, 627`.

## Laurent-tower comparison (2026-12-12)

The Laurent coordinates are

```text
u_i = (z_i + z_i^-1)/2.
```

For `N = 2^s`, each root-of-unity variable is represented by a backward
squaring tower

```text
y_0 = 1,     y_{j-1} = y_j^2  (j = 1..s),     z = y_s.
```

For `m = 2`, the cleared Semaev equation is

```text
F = 16*z1^2*z2^2*S3((z1+z1^-1)/2, (z2+z2^-1)/2, xR).
```

It has bidegree `(4,4)`, total degree 8, and 25 terms for a generic target.
The tower has the same variable count as the Chebyshev-`u` tower,
`n = 2(s+1)`, but the membership quotient has dimension `N^2`, not
`h^2` with `h ~ N/2`.

An unsuccessful target (`xR = 1` on `y^2 = x^3 + 3*x + 7` over `F_191`, with
`11` a nonsquare) gave the following profiles:

| `N` | degree | rank | columns | deficit |
|---:|---:|---:|---:|---:|
| 4 | 2 | 17 | 28 | 11 |
| 4 | 3 | 69 | 84 | 15 |
| 4 | 4 | 194 | 210 | 16 |
| 4 | 5 | 446 | 462 | 16 |
| 4 | 6 | 908 | 924 | 16 |
| 4 | 7 | 1700 | 1716 | 16 |
| 4 | 8 | 2988 | 3003 | 15 |
| 8 | 2 | 23 | 45 | 22 |
| 8 | 3 | 123 | 165 | 42 |
| 8 | 4 | 438 | 495 | 57 |
| 8 | 5 | 1224 | 1287 | 63 |
| 8 | 6 | 2939 | 3003 | 64 |
| 8 | 7 | 6371 | 6435 | 64 |
| 16 | 2 | 29 | 66 | 37 |
| 16 | 3 | 193 | 286 | 93 |
| 16 | 4 | 838 | 1001 | 163 |
| 16 | 5 | 2784 | 3003 | 219 |
| 16 | 6 | 7761 | 8008 | 247 |

The terminal dense-elimination counts were about `3.36e7`, `1.29e8`, and
`1.39e8` modular multiplications for `N = 4` degree 8, `N = 8` degree 7, and
`N = 16` degree 6, respectively.

This profile has a simple structural explanation. Because `F` has total degree
8, no target-dependent row exists below Macaulay degree 8. Up to that point the
matrix sees only the two independent squaring towers, whose quotient dimension
is `N^2`. The deficits indeed saturate at `16 = 4^2` for `N = 4` and at
`64 = 8^2` for `N = 8`; at degree 8 only the single unmultiplied relation row
can enter, explaining the observed drop from deficit 16 to 15 at `N = 4`. The
`N = 16` profile is still approaching the corresponding `256`-state plateau at
degree 6.

Thus Laurent clearing makes the XL position worse in two independent ways:
it doubles the main relation's total degree from 4 to 8, and it replaces the
`h^2` Chebyshev-coordinate membership grid by an `N^2` Laurent grid. No early
certificate appears, and the degree-8 entry point rules out an early
inconsistency certificate in this encoding. This closes the ordinary
Laurent-tower XL encoding as an accelerator; it does not rule out a weighted,
non-clearing, or otherwise structured solver.

## Corrected `m = 3` split

For `N = 4`, `p = 191`, `n = 10`, and 11 input equations, the corrected
`S3(x1,x2,w)` / `S3(w,x3,xR)` system gave:

| Macaulay degree | rank | columns | deficit |
|---:|---:|---:|---:|
| 2 | 36 | 66 | 30 |
| 3 | 214 | 286 | 72 |
| 4 | 874 | 1001 | 127 |
| 5 | 2827 | 3003 | 176 |
| 6 | 7812 | 8008 | 196 |

No early certificate appeared. Dense elimination at degree 6 used about
`1.92e9` counted modular multiplications.

## Interpretation

The quadratic tower changes the location of the cost rather than removing it:

1. membership generators become quadratic;
2. each coordinate gains `O(log N)` auxiliary variables;
3. the Macaulay matrix dimension is combinatorial in the enlarged variable
   count;
4. unsuccessful targets do not receive a low-degree certificate in the tested
   regime;
5. Laurent clearing adds a further degree shift, so the target-dependent
   relation enters only after a target-independent membership-tower matrix has
   already reached product-grid size.

This is direct evidence against the specific hope that tower degree reduction
alone gives XL/F4 a polylogarithmic-in-`N` solving degree. It is consistent
with the earlier product-dimension and high-solving-degree barriers. It is not
an impossibility proof for a different solver, a different low-degree encoding,
or a structured algorithm that does not materialize Macaulay rows.

For single-target accounting, unsuccessful systems are the dominant case. A
cube-root route would need target filtering or relation-existence solving at
cost `B^gamma*polylog(r)` with `gamma <= m - 5`; these tower profiles do not
supply such a solver. Dense row elimination also makes memory and field-work
growth visible already at toy sizes.

## What this closes and what it does not

Closed as cube-root mechanisms by this probe:

- quadratic Chebyshev-tower XL/F4 as a low-degree certificate generator;
- ordinary Laurent-tower XL/F4 with the cleared `z1^2*z2^2` Semaev equation;
- the corrected low-degree `S3/S3` torus splitting as an early-XL accelerator.

Not established:

- a single-target `O(r^(1/3))` ECDLP algorithm;
- a full impossibility proof for auxiliary-torus index calculus;
- any practical attack on P-256, Curve25519, or deployed keys;
- a verified performance claim or benchmark improvement.

## Next discriminating work

1. Reimplement the rank-profile generator as a checked Rust or otherwise
   repository-native artifact and replay these rows independently before any
   PCC claim is minted.
2. Formulate a degree-shifted grid lower bound: clearing denominators in a
   Laurent relation increases total degree, so target-dependent rows enter only
   after the membership quotient has already produced its product-dimension
   Hilbert profile. Prove the corresponding lower bound for all monomial
   clearings of the sparse Laurent Semaev system, or exhibit a non-clearing
   solver that avoids it.
3. Formulate a structured straight-line/evaluation lower bound for the special
   Semaev torus norm. The model must distinguish:
   - black-box grid-value access, where `h^(m-1)` queries are forced; from
   - straight-line programs that may exploit the known Semaev/Chebyshev
     coefficients.
4. If such a lower bound fails, the counterexample should expose a concrete
   algebraic identity or evaluation schedule beating product-dimension work.

## Repository sources checked

- `AGENTS.md`
- `problems/ecdlp-semaev-encoding-floor.md`
- `research/prime_ecdlp_cuberoot_ic_20261209/REPORT.md`
- `research/p256_cuberoot_refutation_cone_20261209/REPORT.md`
- `research/cube_root_interval_ecdlp_20261209/REPORT.md`

The report intentionally adds no raw data files, benchmark record, Lean proof,
or PCC ledger entry.
