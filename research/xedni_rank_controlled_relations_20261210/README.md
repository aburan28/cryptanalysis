# Do higher-rank curves make Xedni lifting easier?

Date: 2026-12-10. Tracking: draft PR isogeny-labs/cryptanalysis#2573.
PRs #2559 and #2565 merged the supplied-lift interface and initial rank panel;
PR #2567 merged its tracking-only commit before this content.

Status: deterministic mathematical controls, not a natural-frequency panel,
independence proof, or performance claim. [pcc:unverified]

## Question

Higher Mordell--Weil rank could make rational points easier to find. Xedni,
however, needs a dependence among the selected lifted points. Increasing rank
also increases the number of independent generators and can therefore reduce
relation yield. This control separates those two effects. [pcc:unverified]

## Rank-controlled inputs

The local LMFDB `ec_q` index was queried before selecting the examples. Its
source is `postgresql://devmirror.lmfdb.xyz:5432/lmfdb/public.ec_curvedata`,
with extraction end `2026-10-19T16:41:00.621850+00:00` and 3,824,372 rows.
The LMFDB curve pages supplied the displayed generators. [pcc:unverified]

| Control | LMFDB label | Rank / analytic rank | Global equation | Selected points |
|---|---|---:|---|---|
| Rank 0 | `32.a3` | 0 / 0 | `y^2 = x^3 - x` | order-two torsion generators `(0,0)`, `(1,0)` |
| Rank 1 | `92.a1` | 1 / 1 | `y^2 = x^3 - x + 1` | `(0,1)`, `2G=(2,-7,8)` projectively, and `3G=(56,419)` projectively |
| Rank 2 | `389.a1` | 2 / 2 | `y^2 + y = x^3 + x^2 - 2x` | displayed generators `(0,0)`, `(1,0)` |
| Rank 3 | `5077.a1` | 3 / 3 | `y^2 + y = x^3 - 7x + 6` | displayed generators `(1,0)`, `(2,0)`, `(0,2)` |

The rank-1 point `(0,1)` is a nonidentity point on the LMFDB curve, not the
generator displayed by LMFDB. The selected rank-1 points are its first three
multiples. All equations are converted explicitly to the ten-term homogeneous
plane-cubic coefficient order used by the Rust implementation. The rank-0 curve
has torsion `Z/2 x Z/2`; its selected points have order two and supply a
torsion-only boundary, not a free Mordell--Weil relation source.
[pcc:unverified]

## Method and controls

`ca-icx xedni-rank-control --input
suite/tests/fixtures/xedni_rank_control.json` performs two independent
measurements on each global cubic:

1. **Availability:** count affine integral points in the box `|x|,|y| <= 3`.
   This is a descriptive box count, not a height-normalized density.
2. **Relations:** run the existing multi-prime modular-kernel intersection,
   LLL candidate generation, auxiliary-prime screens, and exact rational
   plane-cubic group-law certification on the selected points and chord origin.

The rank-1 multiples provide a positive free-group relation control. The rank-0
order-two points are checked directly by scalar multiplication, with prime
orders and nonidentity required so annihilation proves exact order. Wrong-order
and composite-order mutations are rejected. The rank-2 and rank-3 sets are the
LMFDB-displayed generators. A zero relation count describes only
the candidates produced by this bounded extractor; it is not a new proof of
independence. An off-curve mutation must be rejected. [pcc:unverified]

## Outcome

The box counts are 3, 6, 8, and 11 for ranks 0, 1, 2, and 3. The rank-0
order-two points pass direct `[2]P=O` certificates; the bounded relation search
returns zero rows for that control. Exact relation certification finds four
relations on the rank-1 selected multiples; the bounded searches return zero
relations for the rank-2 and rank-3 generator sets. Thus more small points in
these examples do not translate into more certified free-group relations. Four
selected examples establish no asymptotic rate. [pcc:unverified]

These controls illustrate why high rank is not by itself a Xedni advantage.
They do not isolate a causal rank effect: the rank-1 row uses dependent
multiples, while the higher-rank rows use displayed independent generators, and
the box counts use different integral models rather than source-curve lifts.
They establish neither improved nor reduced natural Xedni yield. A useful
high-rank construction would need a separate, checkable mechanism that forces
selected-point dependence without consuming the added degrees of freedom.
[pcc:unverified]

Rank 0 is not a free-group shortcut: every rational point is torsion, so its
relations are finite-order identities. They can be useful as correctness
controls but do not supply the varying free relations sought by Xedni.
[pcc:unverified]

## Could an auxiliary curve yield more relations?

Yes, but only with an explicit verified transport of the auxiliary points and
relations back to the source DLP. A relation on an unrelated auxiliary curve
has no source meaning. Moreover, isogeny preserves Mordell--Weil rank, so an
isogenous auxiliary curve cannot supply a higher-rank shortcut. The selection
metric must be certified useful-relation yield per charged cost, not rank or
point count alone. [pcc:unverified]

The existing M5 isogeny-neighbor lead therefore remains a map-and-cost question:
retain the explicit isogeny and dual, transport every selected point, verify the
source relation, and charge enumeration and transport. No auxiliary curve is
promoted by this rank panel. [pcc:unverified]

## Implementation and limits

`suite/src/cryptanalysis/xedni_solver.rs` adds `run_xedni_rank_control`, typed
inputs, optional rational-torsion metadata, direct selected-point order checks,
per-curve counts, exact relation certificates, and work accounting.
`suite/src/cli/tools/icx.rs` exposes the control as `xedni-rank-control`.
Unit and CLI integration controls cover the counts, the exact non-collinear
rank-1 certificate `(1,-2,1)`, a non-origin off-curve reject, and a separate
origin-point rejection. [pcc:unverified]

Not included: a natural lift sampler, a finite-field target map, a saturated
Mordell--Weil basis computation, a new independence theorem, or a cost claim.
The existing chord-origin/source-shift algebra remains mapped to
`research/xedni_plane_group_20261117/formal/ChordOrigin.lean`; no new
mathematical theorem is introduced. [pcc:unverified]

The next discriminating step is a fixed-factor-base panel on forced-rank >= 3
lifts with line/conic alias classification, or a public low-rank/useful-lift
selector with held-out controls. High-rank selection alone is not promoted.
[pcc:unverified]

## Validation

On the final branch build, the release `ca-icx`
build passed, all 12 Xedni solver tests passed, and all 20 `icx` integration
tests passed. The research and artifact gates passed, and report/session-log
prose lint was clean. Strict Clippy remained red on 31 pre-existing diagnostics
in unrelated modules; no changed Xedni file was named. [pcc:unverified]

## Sources checked

- LMFDB local `ec_q` index and curve pages:
  `https://www.lmfdb.org/EllipticCurve/Q/32/a/3`,
  `https://www.lmfdb.org/EllipticCurve/Q/92/a/1`,
  `https://www.lmfdb.org/EllipticCurve/Q/389/a/1`, and
  `https://www.lmfdb.org/EllipticCurve/Q/5077/a/1` (rank, analytic rank,
  equations, and displayed generators; accessed 2026-12-10).
- `source:3b80f3b241d5c0df7128bc0622acfd38`,
  `crypto-autoresearcher:knowledge/literature/KN-LIT-020.md`: Xedni's
  low-rank/dependence mechanism and novelty boundary.
- `source:7894c68b049bbadcd8b182a8254381a9`,
  `crypto-autoresearcher-live:knowledge/leads/ecdlp/transfer/LEAD-TRF-global-lift-small-height.yaml`:
  prior small-height/dependence disposition.
- `source:f6b8e72e8d4e14a41f112b8904ef47ec`,
  `crypto-autoresearcher-live:knowledge/leads/ecdlp/ic-prime/LEAD-ICP-char0-lifting-xedni-smoothness.yaml`:
  revisit conditions and relation-coefficient obstruction.
- `cryptanalysis:research/xedni_rank_decay_20261118/LEADS.md`: existing M6
  low-rank predictor and required held-out controls.
- Lead atlas command: `python3 tools/lead_atlas.py --match "high Mordell Weil
  rank curves easier Xedni lift relation yield"`.

## Visual and PDF

[`pipeline.dot`](pipeline.dot) is the editable availability-versus-dependence
flow, rendered as [`pipeline.svg`](pipeline.svg) and `pipeline.png`. The report
and visual are combined in
[`xedni_rank_controlled_relations_20261210.pdf`](xedni_rank_controlled_relations_20261210.pdf).
