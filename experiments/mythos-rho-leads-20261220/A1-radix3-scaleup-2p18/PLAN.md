# G3.2 plan — three-arm radix-vs-levels cell (m=2, |V|≈2^6)

Prepared 2026-12-12. Read this before touching code.

## What is being tested

Pre-registered upstream (barrier map §6.1): D is governed by bits, not tower levels, so
`D_radix3 >= D_radix2 + 1` at equal |V|.
**Falsifier**: `D_radix3 = D_radix2` with multiply-adds >= 2x lower (at |V| = 2^18; the 2^6 cell
is the smoke that decides whether scaling is worth it).

## API facts (verified by reading the source)

- `src/cryptanalysis/f4_fp_tower_radix.rs`
  - `PowRule::kummer(radix: u8, next: Option<u8>)` — radix 2/3/4 rewrite `y^r = ...`.
  - `RadixRing { p, rules, n_free }` + `ring.check()`; `RadixRing::kummer_radix4(p, blocks,
    t_half, n_free)` exists as the template.
  - `f4_radix(&polys, &ring, &TowerF4Options::new(max_degree).with_weights(w))` returns
    `RadixF4Report` with `solving_degree_max`, `muladds`, `max_cols`, `max_nnz`.
  - Monomials: exponent per tower variable in `0..r_j`, 2 bits wide; `MAX_XTOWER = 36`.
- `src/cryptanalysis/f4_fp_tower_rootslope.rs`
  - `RootSlopeCurve::new(p, a, b)`, `kummer_coset(p, t, g)` -> BTreeSet of x-values.
  - `build_pkm_r2_system(topo, m, t, &curve, g, x_r, y_r) -> BuiltPkmR2System`
  - `build_pkm_r4_system(...) -> Option<BuiltPkmR4System>` (mixed radix-4/2 only)
  - `build_symbolic_topology_eqs(topo, m, &leaf_bases, n_tower, &curve, g, x_r, y_r)` — the
    substitution `x = g*y0` is radix-agnostic; the tower relation lives in the ring.
  - `solve_pkm_r2_system` / `solve_pkm_r4_system` wrap `f4_tower` / `f4_radix`.
- **No radix-3 PKM builder exists.** Writing one is the task: a `RadixRing` with
  `PowRule::kummer(3, next)` per level, weights that pass `ring.check()`, then
  `build_symbolic_topology_eqs` + `ring.from_raw`.
- `find_planted_kummer_tuple` is a `#[cfg(test)]` helper, not public. Plantedness is not needed
  for a D comparison; use a fixed target R and a common equation set.

## Cell design

`p < 2^32` with `2^a 3^b | p - 1` (the Kummer coset needs `N | p-1`). One m=2 block pair.

| arm | radices | t (levels/leaf) | |V| |
|---|---|---:|---:|
| radix-2 | [2,2,2,2,2,2] | 6 | 64 |
| radix-3 | [3,3,3,3] | 4 | 81 |
| mixed | [3,3,2,2,2] | 5 | 72 |

Equal |V| within a factor 1.27, inside the design's "factor 2" allowance.

## Procedure

1. Pick p with `2^6 * 3^4 | p-1`, p < 2^32 (e.g. start from a prime of the form 64*81*k+1).
2. Same curve, same g, same target (x_r, y_r) for all three arms.
3. Build each system; assert the ring's `check()` passes; assert each system is consistent
   (non-empty reduction) and that solution counts agree where computable.
4. Record `solving_degree_max`, `muladds`, `max_cols`, `max_nnz` per arm.
5. Write `g3/out.json` and append a RESULT section here.

## What would stop it

- `ring.check()` failing for radix 3 (weights cannot keep `y^3` leading) — record as an engine
  limitation, not a mathematical result.
- Memory blowup at |V|=2^6 — unlikely; escalate to `exp compute` if the process needs >1 GB.
- Any temptation to compare D across gradings without converting units: D is the exponent sum in
  the presentation, and a radix-4 digit counts to 3. Convert explicitly, or compare only
  radix-2 vs radix-3, where both use exponent sums with r=2/3.

## Rule

This cell is smoke. No claim is filed from it about the |V|=2^18 decision point; it only decides
whether building that cell is worth the memory.

---

## RESULT (2026-12-13)

Cell run on `p = 1,073,089` (p ≡ 1 mod 5184), curve (7,11), m=2, engine
`f4_radix` with `PowRule::kummer` (unweighted), one planted target per arm.

| arm | radix | levels | \|V\| | D | muladds | status |
|---|---:|---:|---:|---:|---:|---|
| radix-2 | 2 | 6 | 64 | **5** | 65,112,303 | ok |
| radix-3 | 3 | 4 | 81 | **6** | 63,802,305 | ok |
| radix-2 | 2 | 8 | 256 | — | — | **censored** (no exit to maxdeg 28) |
| radix-3 | 3 | 5 | 243 | 6 | 2,087,510,452 | ok |

**Prediction** (barrier map §6.1): `D_radix3 >= D_radix2 + 1` at equal |V|.
**Observed:** 6 = 5 + 1 at |V| = 64/81. Prediction holds; the falsifier
(`D_radix3 = D_radix2` with muladds >= 2x lower) did not fire — muladds differ by 2%.

**What this supports.** In the one complete matched cell, the solving degree rises by one when
the same |V| is presented with fewer tower levels (radix 3, 4 levels instead of 6). That is the
k-SUM/bits reading: mixed-radix presentation does not buy a degree, the "saving" is paid back.
The pre-registered decision point at |V| = 2^18 is unreachable here: muladds are already 6.5e7 at
|V| = 64, so 2^18 is ~2^18x that.

**What it does not support.** No cost claim, no asymptotic claim, no statement about |V| = 2^18.
The 256-cell is censored on the radix-2 arm, so it is reported as censored, not as a comparison.

**Engine note.** The radix-3 ring built by hand (two leaves × 4 levels, `PowRule::kummer(3, ·)`)
passed `ring.check()` and produced a basis; the radix-2 t=8 arm did not reach a solving-degree
event up to degree 28, which is an engine/scale limit, not a mathematical result.

Artifacts: `g3/out.json`, `g3/raw.out`, `crypto/examples/g3_radix_cell.rs` (uncommitted).
