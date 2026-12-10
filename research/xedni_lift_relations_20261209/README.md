# Extending Xedni point lifts into verified elliptic-curve relations

Date: 2026-12-09. Tracking PR: isogeny-labs/cryptanalysis#2559.

Status: implementation and deterministic controls; no independent PCC verdict,
natural-yield measurement, or speedup claim. [pcc:unverified]

## Question and existing boundary

Can the existing plane-cubic lifting path be used as a reusable relation
source, rather than only as a one-shot ECDLP solver? The new interface accepts
one or more direct Weierstrass-embedded plane-cubic lifts, finds exact rational
relations with the existing multi-prime modular-kernel/LLL extractor, reduces
them to source-group equations, and retains the resulting rows across lifts.
[pcc:unverified]

This does not reopen the classical Xedni yield question. The earlier fixed
small-abscissa, two-point Weierstrass harvest found only line relations and no
non-collinear relation at bit sizes at least 16. Theorem X′ also says that
bounded lifts decode short relations already present in the source group; they
do not manufacture new factor-base relations. Those are prior producer-side
results, not independently verified claims. [pcc:unverified]

## Implemented extension

`suite/src/cryptanalysis/xedni_solver.rs` adds:

- `XedniRelationConfig` and `XedniRelationLiftInput`, with arbitrary-precision
  decimal-string coefficients and coordinates;
- `collect_xedni_weierstrass_relations`, which processes a batch of supplied
  lifts with the existing `find_relations_modular_kernel_lll` extractor;
- `XedniSourceRelation`, containing the lifted relation coefficients,
  fixed-flex coefficients, chord-origin indices, source row, duplicate status, and
  one-unknown independence status; and
- per-lift auxiliary-prime and relation counts, aggregate work counters, and a
  coordinate-checked optional target recovery.

The CLI exposes the same path as:

```sh
suite/target/release/ca-icx xedni-relations \
  --input suite/tests/fixtures/xedni_relations_p67.json --json
```

Only direct Weierstrass embeddings are accepted. A JKSST-transformed cubic must
be mapped back explicitly; omitting that map is rejected rather than treated as
a valid source reduction. [pcc:unverified]

## Verification chain

For every supplied lift, the implementation checks:

1. the ten cubic coefficients reduce to the declared source curve;
2. every projective lift lies on the nonsingular global cubic;
3. every lift reduces to its declared affine source point;
4. each source point equals its declared form `u_i G + v_i Q`, using only the
   coordinates of `G` and `Q`;
5. the exact chord origin reduces to `-(P_a + P_b)` on the source curve; and
6. every emitted candidate has passed the existing exact rational group-law
  certificate, not merely auxiliary-prime screens.

A relation with lifted coefficients `n_i` and source forms `(u_i,v_i)` uses the
chord-origin identity `m_O = -(m_a+m_b)` to emit

```text
g = sum_i n_i (u_i - u_O) mod ord(G)
q = sum_i n_i (v_i - v_O) mod ord(G)
q x = -g mod ord(G),  where Q = x G.
```

The subgroup order is required to pass the existing Baillie--PSW test (exact
below `2^64`, probable above it). Together with a nonidentity generator and
`[n]G=O`, primality proves `ord(G)=n`, rather than merely proving that `n`
annihilates `G`. Every nonzero target coefficient is therefore invertible.
The recovered candidate is accepted only after checking `[x]G = Q`, which also
proves target membership in `<G>`. A target-free row is checked directly in the
source group. [pcc:unverified]

## Deterministic control

The fixture uses the global curve `y^2 = x^3 + 3x + 5`, its reduction modulo
67, `G=(1,3)` of prime order 53, and the coordinate-only target
`Q=3G=(4,58)`. The three lifted points are `G=(1,3)`, `2G=(-1,-1)`, and
`3G=(4,-9)`; the chord origin through the first two is `-3G`. The exact lifted
relation `(1,-2,1)` gives

```text
(1+3) - 2(2+3) + (x+3) = x - 3 = 0 mod 53.
```

The fixture repeats the lift with nonprimitive but equivalent projective
representatives to check canonicalization and that duplicate rows are retained
and labelled without increasing the one-unknown relation rank. Negative
controls cover a false source linear form, wrong cubic coefficient, zero
modulus, a proper multiple of the generator order, an invalid origin pair, a
wrong chord origin with distinct valid indices, unexpected infinity, and a
malformed projective point at infinity. [pcc:unverified]

## Checks and observed control output

On the branch build, `cargo test --release --lib xedni_solver` passed all eleven
focused tests, and `cargo test --release --test icx` passed all 19 integration
tests. `cargo build --release --bin ca-icx` succeeded. The CLI control processed
both copies of the lift, certified eight exact relations (four per lift),
retained eight source rows, reported one-independent-target-column rank, and
recovered `x=3` with `verified=true`. These are producer-side correctness
controls, not independent verification or performance measurements.
[pcc:unverified]

The required command `cargo clippy --release --lib --bin ca-icx --test icx --
-D warnings` was also run. It failed on 31 pre-existing diagnostics in unrelated
modules (for example `characteristic_search.rs`, `highgenus/binfast.rs`,
`ic_fp2.rs`, and `isogeny/attack.rs`); no changed Xedni file appeared in the
diagnostics. The strict Clippy gate therefore remains red rather than being
claimed as passing. [pcc:unverified]

## Scope, proof map, and next obstruction

This is an engineering extension and a set of executable controls, not a new
mathematical theorem. The source-shift and recovery algebra remains mapped to
`research/xedni_plane_group_20261117/formal/ChordOrigin.lean`; the concrete
geometric good-reduction bridge identified there remains open. No new Lean
claim is introduced by this interface change. [pcc:unverified]

The next discriminating scientific step is still the fixed-factor-base harvest
on forced-rank-at-least-three plane-cubic lifts, with line/conic classification
and a fresh frozen panel. This change supplies exact relation-row plumbing for
that work but does not perform the panel or classify general conic aliases.
The existing obstruction record is
`problems/lifts-only-decode-existing-short-relations.md`. [pcc:unverified]

## Sources checked

- `source:cfc079bfd886765321ee323d1216aea7`,
  `cryptanalysis:research/xedni_plane_group_20261117/README.md` (published
  internal analysis; producer evidence, not independent verification).
- `source:78cddd50055ccd70f8e0628a227dfb4a`,
  `cryptanalysis:research/xedni_plane_group_20261117/PROTOCOL.md` (frozen
  historical protocol; not rerun here).
- `source:f6b8e72e8d4e14a41f112b8904ef47ec`,
  `crypto-autoresearcher-live:knowledge/leads/ecdlp/ic-prime/LEAD-ICP-char0-lifting-xedni-smoothness.yaml`
  (lead-atlas disposition and revisit conditions).
- `cryptanalysis:research/relation_leads_20261202/PROTOCOL.md` and
  `cryptanalysis:problems/lifts-only-decode-existing-short-relations.md`
  (primary local records for the fixed-factor-base relation harvest).
- Lead atlas command: `python3 tools/lead_atlas.py --match "xedni lifting
  fixed factor base relations across many lifts"` in
  `/Volumes/SSD990-2/crypto-autoresearcher`.

## Visual and PDF

The editable data/certificate flow is [`pipeline.dot`](pipeline.dot), rendered
as [`pipeline.svg`](pipeline.svg). The combined report and visual are in
[`xedni_lift_relations_20261209.pdf`](xedni_lift_relations_20261209.pdf).
