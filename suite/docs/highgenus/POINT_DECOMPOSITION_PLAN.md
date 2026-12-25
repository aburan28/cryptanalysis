# Genus-3 hyperelliptic true point decomposition — implementation plan

Tracking: PR #2266, branch `claude/hec-point-decomposition-g3`. Successor to
the two sparse-relation negatives (#2259/#2260 iterative-solver, #2264
weight-cap). This note is the code-level plan; it is not a result. Everything
below is `[pcc:unverified]` until a `bench.record/v1` says otherwise.

## The idea (Nagao / Gaudry / Semaev; Vitse–Joux deck)

Index calculus on a genus-`g` hyperelliptic Jacobian with the factor base =
the **degree-1 places only**. A relation is a *single* reduced divisor class
that happens to split entirely into degree-1 places:

    draw random a, b in [0, N);  R = a·D₁ + b·D₂   (reduced, Mumford form)
    decompose R over degree-1 places:  R = Σ_{i≤g} Pᵢ      (the 1-smoothness test)
    record the relation:  Σ Pᵢ − a·D₁ − b·D₂ = 0           (g+2 nonzeros)

No walk, no accumulation. Each successful trial is one sparse row. For genus 3
a random reduced divisor is 1-smooth with probability ≈ 1/g! = 1/6 (times the
fraction of degree-1 effective divisors), so collection is ~#FB / prob trials.

Why this is a *different regime* from the two negatives (not a repeat):
- both negatives kept the **large** degree-≤B factor base and **structured
  Gaussian elimination**, so sparser rows only enlarged the dense core;
- here the factor base is **small** (degree-1 only, ~q places) and the matrix
  is **square-ish and sparse** (g+2 per row) → solved by the **iterative**
  Wiedemann solver, which is never densely eliminated. This is the setting
  where iterative LA wins.

> **CORRECTION (2026-12-04, supersedes the sentence this replaces).** The first
> version of this note said this plain degree-1 regime is where Õ(q^{4/3}) lives.
> That is wrong. A ~q-place factor base is the *Gaudry-original* Õ(q²) regime,
> which at genus 3 does not beat rho (q^{3/2}); it can at best beat the in-engine
> walk. The sub-rho exponents need a *reduced* factor base plus large primes.
> Exponents at g = 3, read from the authors' papers/slides by a verification
> pass (full table, quotes and URLs in the PR that carries this note; items the
> pass could not pull from a primary PDF are listed there as unverified):
>
> | method | cost | at g=3 | vs rho q^{1.5} |
> |---|---|---|---|
> | Gaudry 2000, FB = degree-1 places (~q) | Õ(q²) | 2.000 | worse |
> | Thériault 2003, single large prime | Õ(q^{2−2/(2g+1)}) | 1.714 | worse |
> | Thériault 2003, reduced FB + large prime | Õ(q^{2−4/(2g+1)}) | 1.429 | better |
> | Gaudry–Thériault–Thomé–Diem, double large prime, FB ~ q^{1−1/g} | Õ(q^{2−2/g}) | 1.333 | better |
> | Diem, smooth plane quartics (non-hyperelliptic) | Õ(q) | 1.000 | better |
>
> So the arm that can reach sub-rho is the **reduced-factor-base, large-prime
> arm** (stage 2 below is the headline, stage 1 is the correctness base and a
> baseline). The plane-quartic engine's ceiling is Diem's Õ(q), not q^{4/3}.
> Another correction: the engine's `linear_algebra.stats.mulmods` counts linear
> algebra only; relation collection is reported separately, so a total needs
> both.

## Building blocks that already exist

- `IndexCalculusCurve::decompose(&self, e, bound, rng) -> Option<Vec<(PlaceKey,u32)>>`
  — `suite/src/highgenus/ic.rs:78`. With `bound = 1` this is exactly the
  1-smoothness oracle: `Some(parts)` iff `e` splits into degree-1 places
  (the hyperelliptic/ideal impl factors the norm and rejects any prime of
  residue degree > 1, `ic.rs:195`).
- `build_factor_base(bound=1, …)` — `ic.rs:254` → the degree-1 base.
- `solve_log_wiedemann(&rows, ncols, &N)` — iterative sparse solver (added in
  #2259, `suite/src/highgenus/sparse.rs`); counts mulmods.
- Relation row type and the LP/registry bookkeeping used by
  `collect_relations_lp` — `ic.rs:442`.

## Code changes

1. `pipeline.rs:202` `enum RelationSource`: add `Decomposition`.
   - `name()` (`:211`): `"decomposition"`; `parse()` (`:219`):
     `"decomposition" | "decomp" => Ok(RelationSource::Decomposition)`.
2. New collector in `ic.rs`, e.g.
   `collect_relations_decomp<C: IndexCalculusCurve>(curve, fb /*bound=1*/,
   d1, d2, n, target_rows, rng, counters) -> Relations`:
   - loop: sample `a,b`; `R = curve.add(scalar_mul(d1,a), scalar_mul(d2,b))`
     (reuse the group ops the walk uses); `match curve.decompose(&R, 1, rng)`;
     on `Some(parts)` push a row `{ parts: +1 each, d1: −a, d2: −b }`;
   - stop at `target_rows = fb.len() + slack`; kill-on-OOM and a trial cap as
     in the protocol. Count mulmods through the same counter the walk uses.
3. `pipeline.rs` dispatch (~2870–3320): when
   `params.relations == RelationSource::Decomposition`, force `bound = 1`
   (skip `plan_bounds`/`chosen_bound`, or add a `decomp` branch that pins the
   degree-1 base), call the new collector, and select `solve_log_wiedemann`
   for the solve (the matrix is sparse by construction — do **not** run the
   structured-elimination dense-core path). `solver_name` → a decomposition
   label.
4. CLI `hec.rs`: `--relations decomposition` already routes through
   `RelationSource::parse`; no new flag needed (optionally `--decomp-slack`).

## Tests (unit, Rust-first, clippy clean)

- genus-3 toy over a small `F_q` (`--source jacobi`), plant `k`, `D₂ = k·D₁`:
  assert every recorded row holds in the group (`Σ Pᵢ = a·D₁ + b·D₂`) and that
  the solve recovers `k`. Mirror `weight_cap_bounds_row_weight_and_relations_hold`.
- assert mean row weight ≈ g+2 (≪ the walk's ≈ 24) and that the solver used is
  the iterative one (no dense core).

## Measurement (before marking #2266 ready)

Paired A/B vs the Enge–Gaudry **walk** baseline on pinned genus-3 fields,
`--source jacobi`, fold off, known-answer, every relation and log verified:
report mean row weight, relation-collection mulmods, LA mulmods, total
mulmods, wall, and the **gap to matched rho**. Evidence note +
`bench.record/v1` + run report, all in #2266.

- **Improvement** ⇔ total mulmods drop below the current IC (walk) baseline at
  matched instances (report the rho gap as distance remaining).
- **Measured negative** otherwise, with the obstruction named (e.g.
  decomposition-trial cost dominates at reachable `q`, or the degree-1 base is
  too small to give a full-rank system before the trial budget).

## Risks / open questions

- Decomposition yield at small `q`: the degree-1 base has ~q places; need
  ~q relations, each ~6 trials, each a norm factorisation. The crossover where
  this beats the walk may be above the sizes reachable on this container —
  record it rather than forcing a win.
- Large primes / double-large-prime variant (deck) can raise yield; add only
  after the plain decomposition A/B is measured.
