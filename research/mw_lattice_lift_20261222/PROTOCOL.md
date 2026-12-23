# Explicit Mordell–Weil lattice lifts of SA-23 — frozen protocol

Status: original protocol, frozen before the initial solver outcomes. Its cold
slope is UNDECIDED for the reasons in `AMENDMENT-20261222.md`; that amendment
governs the corrected record prospectively. Study ID
`mw-lattice-lift-20261222`. This is the registered solver reopening of
`LEAD-ICP-xedni-function-field-sections` and
`LEAD-TRF-function-field-xedni-lift`, not a rerun of the SA-23 msolve campaign
and not a revisit of the separate p^-3 section family.

## Question and mathematical scope

On the archived SA-23 surfaces

`E_d: Y^2 = X^3 + t^d + 1` over `F_p(t)`, `chi=d/6`,

an integral section has `deg X <= 2 chi`, `deg Y <= 3 chi` and height exactly
`2 chi`. Given a good finite fibre `t0` and an affine target `R`, find every
integral section through `R`. The candidate solver must use the lattice of the
actual archived sections: exact Shioda height pairing, a saturated basis of
their rational span, exact sphere enumeration at squared height `2 chi`, and
independent polynomial/fibre certificates. Generic reduction of another
system is inadmissible.

The three public synthetic cells are `(p,d,t0)=(11,6,2)`, `(47,12,2)`, and
`(17,18,2)`. Their polynomial-system unknown counts are `U=5 chi+2 = 7,12,17`;
their archived signed section counts and ranks are `(S,r)=(8,4),(34,7),(240,16)`.
The sign-representative inputs are committed under `inputs/` and hashed in
`inputs/manifest.json`. Each archived line is high-to-low X coefficients, `|`,
then high-to-low Y coefficients; the Rust parser reverses them to little-endian
and adds both Y signs. There are no private targets or challenge scalars.

The actual archived greedy basis saturates to the lattice used at d=18 (the
audit reports greedy determinant 170459136 and lattice determinant 18939904),
so using the greedy sublattice without saturation is a correctness failure.
A valid setup must express every archived section by integral coordinates in
the saturated basis, reproduce its exact height pairing, and certify every
enumerated height-`2 chi` vector against the archived section set. An
unrepresented vector or missing archived vector blocks all scaling claims.

## Prescribed-fibre exponent, derived before outcomes

For fixed d, the audited SA-23 cells have S bounded in p. Since a section has
one value at t0 and the archived/pullback sections give
`1 <= |sp_aff(S)| <= S`, for a uniform affine fibre point

`Pr[liftable] = |sp_aff(S)|/#E_aff`, with `#E_aff = p + O(1)`, hence
`Pr[liftable] = Theta(p^-1)`.

The fixed-surface prescribed-fibre exponent is therefore **alpha=1**, already
above the atlas's 1/2 relevance threshold. This is distinct from the older
family's exact p^-3 result and does not reuse that family.

For the growing-d covering regime, the audited disjoint-cap bound is
`S < C sqrt(r) 2^r`, `r <= 2d-4`. Requiring `S >= p/2` gives

`d >= (1/2) log2 p + O(log log p)`, hence
`U = 5d/6+2 >= (5/12) log2 p + O(log log p)`.

If total cold cost grows as `2^(u U)`, its p-exponent is at least `(5/12)u`.
Consequently total exponent `<1/2` requires **u < 6/5 = 1.2 bits/unknown**.
The atlas reopening condition used here is that strict inequality with complete
setup charged, or a family outside the caps bound with a mathematical proof.
No new surface family is proposed. [pcc:unverified]

## Frozen arms and controls

Arms run on identical materialized targets, in the order A/A, structured,
structured replay; the generic reference follows the same target order where
fresh execution is admitted.

1. **Structured full enumeration.** Enumerate the complete exact height sphere
   for every target, without early exit. Return every matching section, its
   integral lattice coordinates, and exact certificates. Also return a
   complete-absence certificate when no section matches.
2. **A/A replay.** Repeat the structured arm with identical inputs. Canonical
   section coordinates, node/leaf/candidate counts, and all correctness outputs
   must be identical; wall time may differ and is not a noise estimate.
3. **Matched generic reference.** Fresh msolve 0.10.x single-thread calls are
   allowed only at U=7 and U=12 on the same targets after the checkpoint gate.
   The U=17 reference is the existing SA-23 audit (328–796 s on its planted
   cells; other U=17 cells censored), explicitly historical rather than
   same-target. No broad msolve sweep is repeated.
4. **Planted.** Select one archived section using the frozen child stream,
   specialize it at t0, and require recovery of that exact section among all
   certified solutions.
5. **Honest.** Enumerate the fibre's affine points, select one by the frozen
   child stream independent of liftability, and record all certified lifts or
   certified absence. Honest recovery is not relabelled as a negative control.
6. **Negative.** Choose the first affine fibre point outside the archived
   specialization image. Require zero solutions and a complete enumeration
   certificate. If no such point exists, the cell is marked inapplicable.
7. **Mutated section.** For each cell, find the first one-coefficient +1
   mutation (cyclic input order) that leaves the surface. The certificate must
   reject it before any solver call.
8. **Invalid target.** Change an honest target's y coordinate by +1 mod p and
   check off-curve status before solving; if it remains on curve, continue to
   subsequent affine points. The input validator must reject the selected
   off-curve target.
9. **Growing unknowns.** Run all applicable controls at U=7,12,17, including
   saturated d=18 setup. U=22,27 are not admitted because no explicit archived
   section lattice is committed for those cells; this is an input blocker, not
   a solver timeout or impossibility result.

Replicates `r0,r1,r2` are independent target draws; `r0` is the development
control and all three are required for a frozen performance statement. A
repeated target within a cell is retained and identified as a repeatability
check, not an independent sample.

## Seed and input stream freeze

`seeds.json` is the authoritative manifest. Master seed, labels, BLAKE3
child-stream derivation, SplitMix64 version, selection algorithms, replicate
IDs, and ordering are fixed before outcomes. Each label is hashed independently
with the master seed; worker count and scheduling cannot alter a draw. Planted
and honest streams are independent. A/A arms reuse the identical materialized
target files. The negative, mutated, and invalid controls are deterministic
and use no PRNG. No random algebra, randomized lattice reduction, or parallel
reduction is permitted in the correctness panel.

## Correctness, success, and kill gates

All of the following are required before interpreting cost:

- every input section satisfies the polynomial surface identity and degree
  bounds, and both signs are present exactly once;
- the exact Gram matrix is symmetric, positive definite on the saturated basis,
  has diagonal `2 chi` on archived minimal sections, and matches the archived
  rank/determinant metadata;
- exact LDL/sphere recursion never uses floating point to include or exclude a
  vector. Floating point may propose an initial integer interval only; exact
  rational predicates must expand it to the complete interval;
- enumerated and archived minimal-vector coordinate sets are equal;
- every returned section satisfies the function-field identity and specializes
  to the input target; planted recovery contains the planted section;
- negative, mutated, and invalid controls behave as specified;
- replay has identical mathematical outputs and counters.

**Reopening success:** all correctness gates pass at U=7,12,17 for all three
replicates, and the ordinary-least-squares slope of `log2(T_cold)` against U
is strictly below 1.2 with a 95% bootstrap interval over the three independent
replicate slopes also below 1.2. Report the three-point fit as fragile and do
not extrapolate to U=22,27. A slope computed from planted early exits, with
section discovery omitted, or from operation counts alone does not meet this
gate. Any ECDLP statement additionally requires full charged growing-size
recovery; none is authorized by a stage slope alone.

**Kill for this mechanism:** any lattice/certificate mismatch; no non-liftable
negative control can be constructed; complete cold slope is >=1.2; or the
saturated explicit lattice cannot be established at d=18. A resource-censored
cell is inconclusive, not a proof of impossibility.

**Infrastructure block:** a failed required checkpoint upload blocks every
frozen experiment and timing statement. Development unit tests and deterministic
correctness controls may run, labelled development only. Missing U=22/27
lattices block those sizes only.

## Complete cost model

The primary measured quantity is cold wall time per target:

`T_cold = T_discovery + T_input + T_certify_inputs + T_gram + T_basis +
T_saturation + T_LDL + T_enumeration + T_certify_outputs`.

`T_discovery` is the archived exhaustive section-enumeration time reported for
the exact input cell (11.92 s at U=12 and 38.67 s at U=17; U=7 is reported as
0.00 s at two-decimal resolution and is treated as unresolved small cost, not
zero). It is shown separately and included in every cold total. Input loading
and every setup phase are never silently amortized. Per-target repeated setup
is reported separately only as a supplementary warm quantity.

The structured implementation retains deterministic counters for parsed
sections, polynomial multiplications/gcd steps, Gram entries, exact integer
row operations, rational operations, HNF operations, LDL operations, recursion
nodes, exact quadratic-form evaluations, leaves, minimal vectors, target
comparisons, fibre group operations, and output certificate operations. These
counts diagnose scaling and must all be reported; they are not converted to
seconds and cannot meet the wall-time reopening gate alone.

Fresh generic calls use one msolve thread, the same target and cold interval,
and include system generation, process launch, parsing, and every returned
section certificate. Both arms use one CPU, a 15 GiB memory cap, and a 3600 s
per-target timeout; censored rows are retained. Historical audit timings keep
their original, different accounting and are never pooled with fresh paired
wall times.

The recorded generic slope is approximately 2.4–2.7 bits/unknown between U=12
and U=17. The required 1.2 threshold is half the lower recorded value and is
also the caps-derived ECDLP relevance threshold. No sub-rho claim can be made
without a separate end-to-end, same-target, growing-size rho comparison.

## Evidence and reporting

Rust implementation and unit controls live in
`suite/src/cryptanalysis/mw_lattice_lift.rs`. Raw run output is not committed
as a large data file. Every run record names the source commit, executable and
input hashes, checkpoint receipt, tool versions, hardware, timeout, counters,
wall intervals, and all failures. Reports and this session's empirical prose
carry `[pcc:unverified]`; no `PCC-*` claim is minted. The final report includes
a source-linked explanatory figure and PDF, including blocked and negative
outcomes.

## Sources checked

- `crypto-autoresearcher:knowledge/leads/ecdlp/ic-prime/LEAD-ICP-xedni-function-field-sections.yaml`, SHA-256 `e1f277006e2c03cbfa6bb1c6ee49de2d4b277ba09e4a7470e4af7a6e25a86e28`.
- `crypto-autoresearcher:knowledge/leads/ecdlp/transfer/LEAD-TRF-function-field-xedni-lift.yaml`, SHA-256 `ce37c7d3a0ed83583cb7fd59e9c6ff61833b6d8bafdb3a36f2a8f0f38a0ea0f6`.
- `crypto-autoresearcher:experiments/semaev-alternatives-20261105/prereg/round5/SA-23.md`, `results/SA-23/REPORT.md`, `results/SA-23/audit/AUDIT.md`, `ERRATA.md` 8–9, and native `src/{enum.c,lift.py,cell.py}` plus `audit/lift2.py`, at source revision `651b0619302d9b3dea9f2fdc56d189609b0a126a`.
- `cryptanalysis:suite/src/cryptanalysis/ic_framework/mw_sections.rs` for the existing exact function-field arithmetic; it explicitly lacks the canonical-height implementation needed here.

KB fallback was unavailable as recorded in `docs/session-logs/2026-12-22.md`.
No novelty or absence conclusion is drawn from that failure.
