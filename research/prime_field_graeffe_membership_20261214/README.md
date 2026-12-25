# Graeffe membership identity for tower factor bases — exact numeric test cost and symbolic degree growth (cost question of LEAD-ICP-shared-coefficient-membership)

Status: **measured; decision `negative-for-this-protocol`** ([REPORT.md](REPORT.md), every number `[pcc:unverified]`). The draft PR
([#2884](https://github.com/isogeny-labs/cryptanalysis/pull/2884)) was opened as the task's first step
(owner rule, 2026-11-16). Conductor task `T-788`.

## Question
Is membership of all roots of a monic polynomial in a Kummer or Dickson tower base testable by t Graeffe
steps in O(t m^2) field ops with exact agreement with root-finding and quotient-ring tests, and does the
symbolic system share the quotient-ring tower degree growth?

## Mechanism
`V = {x in F_p : M_t(x) = c_top}` with `M_t(x) = x^(2^t)` (Kummer) or `M_t = D_(2^t)` (Dickson,
`M_{k+1} = M_k^2 - 2`). The candidate decides "all roots of monic `C`, `deg C = m`, lie in `V`" by `t`
Graeffe steps on `C` — `G(C)(x^2) = (-1)^m C(x) C(-x)`, followed by a Taylor shift `x -> x + 2` in the
Dickson case — accepting iff the result is `(x - c_top)^m`. The baselines are the adjacent lead's
quotient-ring tower (`R^(k+1) = (R^(k))^2 (-2) mod C`, accept iff `R^(t) = c_top`) and explicit
root-finding. The frozen protocol is [PROTOCOL.md](PROTOCOL.md); [SEEDS.json](SEEDS.json) freezes every
seed before any outcome.

## Layout
- [PROTOCOL.md](PROTOCOL.md) — hypothesis, mechanism, instances, panel, reference arms, registered
  predictions P1–P5, falsifiers F1–F4, success/stop conditions, cost-accounting boundary.
- [SEEDS.json](SEEDS.json) — `experiment-seeds/v1`, splitmix64 v1, root and child-stream derivation.
- `native/graeffe-membership/` — the standalone zero-dependency Rust crate (all arms, all counters,
  the symbolic towers, the report and figure emitters; `tests/independent_replay.rs` replays every
  published row with a re-implementation that shares no code with the crate's arithmetic).
- `lean/` — core Lean 4 (`leanprover/lean4:v4.35.0`, no Mathlib) proof of the Graeffe step identity,
  the root-squaring property, the Dickson shift and the repeated-root discriminator.
- `REPORT.md`, `report.svg`, `report.pdf`, `data/tables.md` — the report, the figure and the tables the binary renders.
- `results-summary.json`, `data/rows.jsonl`, `data/replay/rows.jsonl`, `data/replay/rho.jsonl` — in the artifacts store (`isogeny-labs/artifacts`, study `20261216-prime-field-graeffe-membership`, PR `isogeny-labs/artifacts#8`), tracked here as `.artifacts.json` pointers; hydrate with `ARTIFACTS_REMOTE=file://<store clone>/store python3 tools/artifacts/artifacts.py pull research/prime_field_graeffe_membership_20261214`.

## Standing
Public synthetic toy instances only. Every number in this directory is an unverified assertion tagged
`[pcc:unverified]` until a signed verdict exists. No `PCC-*` id is minted (this lead builds no
coordinate-input evaluator, so it is entitled to zero). No sub-rho, ECDLP-breakthrough or NIST-size
claim is made or implied; the membership test is one inner step of relation collection.

## Related work (cited, not re-implemented)
- `research/prime_field_qrs_tower_split_20261213/` — the quotient-ring tower test and the `c_top`
  selection rule reused here as the baseline.
- `isogeny-labs/crypto#8125` (`research/prime-ic-novel-leads-20261213`, Conductor `T-13997`) —
  adjacent, not duplicate: Riemann–Roch rational-graph bases via Miller-divisor trees, the `m=2`
  all-4 bijection, the same-sign `m=3` parabola quotient-Horner, the `S_7` 3|3 bond rank and the
  Miller-cocycle closure. None of its leads is re-implemented here.
