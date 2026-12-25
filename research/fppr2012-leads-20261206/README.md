# Leads from the FPPR Eurocrypt 2012 slide deck

**Source.** Faugère, Perret, Petit, Renault, *Improving the complexity of
index calculus algorithms in elliptic curves over binary fields*, Eurocrypt
2012; the IACR slide deck (19 slides, `guenael.renault@lip6.fr`, dated
2012/04/16). Slides 10, 13–15, 18–19 were read on 2026-12-06. Slide numbers
below refer to that deck.

**What this is.** A leads assessment written against the deck and against what
this repository has already measured. It makes no claim: every number quoted
from the deck is the deck's own, every number quoted from this repository is
cited by path, and nothing here was run. Standing of every statement below is
`[pcc:unverified]`. The next step for each lead is a frozen protocol and a Rust
instrument under `suite/src/cryptanalysis/` (AGENTS.md, "Rust first").

**Knowledge base.** `research-kb` MCP is not connected in this session and
`scripts/research-kb` has no backend here; the prior-art check was done
against this repository's own records (listed in §1) and the published
literature from memory. Blocker recorded; a KB pass is step 0 of every
protocol below.

## 1. What the deck claims, and what this repository already knows

The deck's chain of reasoning:

1. (Slide 10) PDP with factor base `F = {(x, y) : x ∈ V}` reduces to finding
   `(x_1, …, x_m) ∈ V^m` with `S_{m+1}(x_1, …, x_m, x_R) = 0`, where
   `deg_{x_i} S_m = 2^{m−2}`.
2. (Slides 13–14) Weil descent of `S` to `F_2` gives `n` equations in `m·n'`
   Boolean unknowns `t_{i,j}`. Because of the field equations `t² = t`, every
   descended equation is **block affine multilinear**: of degree at most
   `max HW(e_i + e'_i)` in each block `X_i = {t_{i,1}, …, t_{i,n'}}`. Hence the
   Macaulay matrix at degree `d` can be built over `MonLinB(d)`, the monomials
   that are multilinear and of degree ≤ `d` *in each block*, instead of all
   monomials of total degree `d·m`.
3. (Slide 14–15) With `M(d) = (Σ_{d'≤d} C(n', d'))^m` columns and
   `E(d) = 2^{tm} (Σ_{d'=t}^{d} C(n'−t, d'−t))^m` multiplier monomials per
   equation, `n·E(d) ≥ M(d)` as soon as `d ≈ n'/2`, and **under an assumption
   of linear independence of the rows** the linearization costs
   `O(2^{ω n/2})`.
4. (Slide 15) In the ECDLP application the sieving (relation-collection) step
   dominates, not the linear algebra.
5. (Slides 18–19) Self-assessment: "pitfall of linear dependency", "too small
   experiments for interpolating a better complexity", "Semaev summation
   polynomials contain many more structures — using these structures is the
   only way to progress", open problem: a theoretical degree of regularity.

What this repository has already established on adjacent questions:

- `experiments/pdp-degree-heuristics/README.md`, findings 1, 4, 5: for `m = 2`
  the closure solving degree is 2–4 and set by the linearization excess
  `e = n − dim V − dim V^(2)`; the homogeneous degree of regularity is exactly
  `l + 1` because the top parts are bilinear across blocks, and it is the
  *wrong proxy*; in the symmetric (`e_k ∈ V^(k)`) formulation at `m = 3`
  geometric-progression bases are 15–40× cheaper per query. That experiment
  measures the direct and symmetric formulations, not the deck's
  block-multilinear `MonLinB(d)` basis.
- `research/sat-pdp-leads-20261118/r4d_macaulay/RESULT.md`: on the bilinear
  `m = 2` leaf system the Macaulay rank at bidegrees up to (2,2) equals a
  random bilinear system's rank or is one less, and certifies one linear
  relation. So at `m = 2` there is *no* structural rank deficiency to find.
  The deck's independence assumption is untested here at `m = 3, 4`, which is
  where its complexity claim lives.
- Rust already in the suite: `symmetrized_semaev.rs` (FGHR symmetrisation),
  `binary_semaev_s4.rs` (symmetrised `S_4` and its Weil descent),
  `koblitz_groebner.rs` (Weil restriction to Boolean systems, solving-degree
  profile), `sparse_macaulay.rs` (structured sparse `F_2` elimination for
  Macaulay matrices), `pq_xl.rs` (Boolean XL), `weil_charts.rs`,
  `f4_gf2.rs` / `groebner_f4.rs`.
- ECC2K-130 relation-collection work (`experiments/ecc2k130-*`,
  `experiments/n83-*`, `ecc2k130/`) already prices PDP queries in the deck's
  own regime (`n = 131`, `m = 3, 4`); see §3 lead L4.

## 2. Leads

Each lead states the objective, the falsifiable prediction, the kill
condition, and what exists to build on. Ordered by expected value.

### L1. Rank of the block-multilinear Macaulay matrix at `m = 3, 4` (the deck's assumption, tested)

**Objective.** Measure `rank` versus the deck's count `min(n·E(d), M(d))` for
the Weil-descended `S_4` (m = 3) and `S_5` (m = 4) systems in the
`MonLinB(d)` basis, for `n' = 6…16`, `d = 1…⌈n'/2⌉`, on the ECC2K-130 family
`y² + xy = x³ + 1` over `F_{2^n}` with `n` prime and `V` the geometric
progression base (the cheapest base per finding 2 of `pdp-degree-heuristics`).

**Prediction (frozen before the run).** The deficiency
`δ(d) = min(n·E(d), M(d)) − rank` is zero or `O(1)` at `d` below the solving
degree and grows at least linearly in `C(m, 2)·n'` at the crossing
`d ≈ n'/2`, because the descended equations of a symmetric polynomial carry
block-permutation syzygies that the deck's count ignores (see L2). If instead
`δ ≤ 1` at every `d` up to the crossing, as it is at `m = 2`
(`r4d_macaulay`), the deck's assumption is empirically sound at these sizes
and L1 closes as a negative.

**Kill condition.** `δ(d) ≤ 1` for every cell at `m = 3`, three seeds, three
fields.

**Why it matters.** This is a rank statement about exactly the matrix the
last-fall-degree bound for `S_3`/`S_4` Weil-descended systems reasons about.
A structural kernel is a theorem where the deck had a heuristic; an empty
kernel is a clean confirmation worth recording.

**Build on.** `koblitz_groebner.rs` (descent), `sparse_macaulay.rs` (rank over
`F_2` at these sizes without the dense wall), `pq_xl.rs` (monomial
enumeration; needs a `MonLinB(d)` column filter, which does not exist yet).

### L2. Quotient by the block symmetry first, then count

**Objective.** Explain any `δ(d) > 0` from L1 structurally. `S_{m+1}` is
`S_m`-invariant in `x_1…x_m`; after Weil descent the group acts by permuting
the blocks `X_i`, and rows of the Macaulay matrix that are images of one
another under a block permutation composed with a multiplier permutation are
linearly dependent in the naive count. Compute the rank of the
`S_m`-isotypic components separately (trivial component first) and compare
`Σ_components rank` with L1's rank.

**Prediction.** `δ(d)` from L1 equals the number of orbit-collapsed row
duplicates up to an `O(1)` remainder; the trivial component alone decides the
crossing degree. If the deficiency is *not* explained by the symmetry, the
remainder is the interesting object (Frobenius-induced or 2-torsion
syzygies next).

**Relation to existing work.** FGHR symmetrisation (`symmetrized_semaev.rs`,
`binary_semaev_s4.rs`) changes variables to `e_k` *before* descent and so
shrinks the unknown count (`pdp-degree-heuristics` finding 5 measures that).
L2 is the complementary question: what the symmetry does to the *row space*
of the deck's un-symmetrised descended system. Both formulations should give
the same solving degree; the one with fewer dependent rows is the one to
build the solver on.

**Build on.** `symmetrized_semaev.rs` for the invariant-theory bookkeeping;
the orbit enumeration is a small addition to `pq_xl.rs`'s monomial table.

### L3. Verify the deck's `E(d)` / `M(d)` crossing empirically

**Objective.** The deck's formulas are closed-form and checkable in a few
lines. Tabulate `M(d)`, `n·E(d)` and the crossing `d*` for `m = 2, 3, 4` and
`n' = 4…44` (so that `n = m·n'` covers 83, 131, 163); then overlay L1's
measured rank crossing.

**Prediction.** The count crossing is at `d* = ⌈n'/2⌉ − O(1)` as the deck
says; the rank crossing sits one or two degrees higher at `m = 3` because of
L2's dependencies. The gap `d*_rank − d*_count` is the deck's "pitfall"
quantified.

**Why it is worth a protocol.** It is the one cheap, reproducible table every
later binary-field PDP write-up in this repository can cite, and it makes the
deck's `O(2^{ω n/2})` a statement about a specific matrix rather than a
slogan. Owner's last-fall-degree paper can carry it as a lemma.

**Build on.** Pure combinatorics; a Rust unit test plus a table emitted into
this directory. No Sage, no Python (AGENTS.md, Rust first).

### L4. The deck says sieving dominates: price it on ECC2K-130 and record the datum either way

**Objective.** The deck (slide 15) observes that relation collection, not
linear algebra, dominates in the ECDLP application. For ECC2K-130 (`n = 131`)
with `m = 3` (`n' ≈ 44`) and `m = 4` (`n' ≈ 33`), produce a single measured
number: mean cost per *relation* (query cost ÷ decomposition probability) in
the calibrated unit of `experiments/ic-bench`, against the matched rho step
cost from `docs/RHO-WALK-COST.md`, on the largest `n` the solver completes,
and extrapolate only with the deck's own exponent and a stated model.

**Prediction.** No crossover below `n ≈ 2000` (Petit–Quisquater, Asiacrypt
2012, under the same independence assumption). The datum is the per-relation
cost curve for `n = 23…41` at `m = 3`, which this repository partly has
(`experiments/pdp-degree-heuristics` sections 6–8, `experiments/n83-*`) but
not in one table, in one unit, with the rho gap reported as distance
remaining (CLAUDE.md success criterion).

**Kill condition.** None — this is a measurement. It is recorded as an
improvement only if the per-relation cost drops below the current
index-calculus baseline row at a matched instance.

**Build on.** `experiments/ic-bench`, `experiments/pdp-degree-heuristics/monitor.py`
(reference only; the instrument goes to Rust), `koblitz_groebner.rs`.

### L5. A lower bound on the degree of regularity from the rank deficiency

**Objective.** The deck's open problem (slide 19) is a theoretical degree of
regularity for these systems. `pdp-degree-heuristics` finding 4 shows that at
`m = 2` the homogeneous `D_reg = l + 1` is set by block structure and is not
the solving degree. The usable target is different: if L1/L2 exhibit a
structural kernel of dimension `κ(d)` in the `MonLinB(d)` matrix, then
linearization cannot succeed before the degree `d` at which
`n·E(d) − κ(d) ≥ M(d) − (#solutions − 1)`. State and prove that inequality
for the symmetry-induced kernel of L2 as a lower bound on the linearization
degree; compare with the measured solving degree.

**Prediction.** The bound is tight to within one degree at `m = 3`,
`n' ≤ 12`, and strictly above the deck's `d ≈ n'/2`, which would mean the
`2^{ω n/2}` figure is not reachable by linearization alone and quantifies
by how much.

**Kill condition.** L1 closes negative (`δ ≤ 1` everywhere); then there is no
kernel and no bound beyond the deck's.

**Build on.** Paper work on top of L1–L3's tables; no new code.

### L6. Sharpen the per-block degree bound `HW(e_i + e'_i)` (small, for the paper)

**Objective.** Slide 14 bounds the degree of each descended equation in block
`X_i` by `max_{0 ≤ e'_i ≤ 2^k} HW(e_i + e'_i)`. For `S_4` the exponents of
`x_i` are `≤ 4`, so the bound gives 3; tabulate the *attained* per-block
degree for `S_3, S_4, S_5` on three `F_{2^n}` bases (polynomial, normal,
geometric-progression `V`) and state the exact value as a lemma.

**Prediction.** The attained degree is the bound for a polynomial basis and
one less on the geometric-progression base for `S_4` at `n' ≥ 6`, because the
progression keeps `dim V^(2) = 2l − 1` minimal (`pdp-degree-heuristics`
finding 2) and the degree-3 monomials cancel under the field equations.

**Build on.** `koblitz_groebner.rs` already produces the descended system;
the per-block degree is one pass over its monomials.

## 3. Objectives and order of work

| # | Objective | Deliverable | Depends on |
|---|-----------|-------------|------------|
| 0 | KB pass (`research-kb`) on FPPR 2012, PQ 2012, FGHR 2014, Huang–Kosters–Yeo 2015, Kosters–Yeo, Solovyev Oct 2026 preprint | `source_id` list in `PROTOCOL.md`; a sub-agent skim of Solovyev reporting only whether it touches L1/L2 (owner chose not to read it) | KB connected |
| 1 | L3 table | `counts.md` + Rust unit test | — |
| 2 | L1 rank sweep, frozen protocol, three seeds × three fields | `PROTOCOL.md`, `rows.jsonl`, `RESULT.md`, bench record | `MonLinB(d)` column filter in `pq_xl.rs` or a new `monlinb_macaulay.rs` |
| 3 | L2 isotypic rank split | `RESULT.md` §L2 | 2 |
| 4 | L6 per-block degree table | `degrees.md` | — |
| 5 | L4 per-relation cost table at `m = 3` in the ic-bench unit, rho gap as distance | bench record, `benchmarks/progress/` regeneration | existing `ic-bench` |
| 6 | L5 write-up | section draft for the last-fall-degree paper | 2, 3 |

Objectives 1, 4 are an afternoon each and need no cloud. Objective 2 is the
load-bearing one; its dense fallback at `m = 3`, `n' = 12`, `d = 6` is about
`M(6) = (Σ_{d'≤6} C(12,d')) ^ 3 ≈ 1.6 × 10^10` columns, which is out of reach,
so the sweep must stop where `sparse_macaulay.rs` can still certify rank
(roughly `n' ≤ 9` at `m = 3`), and the *extrapolation* of `δ(d)` is the
measured object, not the `n' = 44` cell. State that limit in the protocol
before the run.

## 4. What would count as a result

- An **improvement** (CLAUDE.md success criterion) only out of L4, and only as
  a measured per-relation cost below the current baseline row at a matched
  instance, with the rho gap reported as distance remaining.
- A **frontier finding** out of L1/L2 either way: a structural kernel with its
  dimension formula, or a clean confirmation that the deck's independence
  assumption holds at `m = 3` for `n' ≤ 9`.
- **Lemmas** out of L3 and L6 for the last-fall-degree paper.
- Nothing here is a claim until a protocol is frozen, the run replays, and a
  pcc entry stands behind it.

## 5. Record

- Written 2026-12-06 from the deck's slides 10, 13–15, 18–19 and the
  repository records cited above. No code run, no numbers produced.
- `research-kb` unavailable this session (blocker). ecdb not queried (no curve
  fact needed for a leads note).
- Branch `claude/fppr2012-leads-20261206`, PR #2331, ACTIVE line added first.
