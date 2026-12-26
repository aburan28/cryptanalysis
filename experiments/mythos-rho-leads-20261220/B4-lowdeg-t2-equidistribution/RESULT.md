# B4 result — desk attempt verified complete (negative resolution); vault caveat stale: LOWDEG-RANK instrument recovered

**Experiment**: `B4-lowdeg-t2-equidistribution` (batch `mythos-rho-leads-20261220`)
**Check date**: 2026-12-21
**Record**: `LEAD-EXO-low-degree-query-lower-bound` (heatmap verdict `open`)

## The desk attempt is already complete

`crypto:research/b4_low_degree_query_bound_20261213/README.md` (PR crypto#8098,
conductor T-677) is a finished desk currency-analysis over the recovered atlas
record, with its own verdict section (§4):

- **Observation 1** [derived]: H1′'s per-test charge is a loose a priori pole
  bound — the pullback `x∘[b]` has exactly ≤ 2 zeros against charge `2b²`;
  the tight per-test quantity (the actual zero count) is test-dependent and no
  a priori currency sees it. Description-length charging is **false at c=1**
  (test `x₁···xₛ`: up to 2s zeros vs charge s+1) and **trivial at the correct
  c ≈ N** (each linear factor pulls back to ≤ 3b_max² zeros).
- **Observation 2** [derived]: the full-rank attack (O(log N) queries, ≈ N^ω
  construction work per round) is trivial in every query/DL-charged bound
  (Σᵢ Δᵢ ≥ N forces H1′ ≈ 1; Lᵢ ≈ 2N per round forces DL ≈ 2 log N). Only
  **work-charging** captures it — and that requires showing each adaptive round
  needs a fresh high-degree interpolant, i.e. equidistribution-resistance of
  adaptively chosen tuples `((aᵢ + bᵢk)P)` with **t ≥ 2**, which
  Kohel-Shparlinski (ANTS-IV, LNCS 1838, 2000) does not cover (t = 1 only).
- **Verdict** (§4): "B4 desk attempt: complete, negative resolution." The lead
  stays `open_next_step` with the gap named: t ≥ 2 character sums, or a
  local-work model.

## State change since 2026-12-13: the vault caveat is stale

The note's closing caveat: "the LOWDEG-RANK instrument is vault ciphertext
(KEY unavailable, G4.2); it must be recovered from the vault or re-stated as
a fresh preregistered protocol before that test runs."

**Checked 2026-12-21**: the instrument is now plaintext and complete at
`crypto-autoresearcher:docs/reports/lowdeg-rank-20261104/` — README, frozen
`protocol.json` (pre-data, sha256-pinned), `lowdeg_rank.py`, `modrank.py`,
`analyze_lowdeg.py`, `rows.jsonl.xz`, `verdict.json`, `run.log`. The frozen
verdict is **HOLDS**: full-rank fraction 1.00 for the rand arm at ratio ≥ 1.5
at p = 251, 509, 1021, 2039 (D ∈ {2,3}), null control full rank, shift control
within 3Dt+1. The G4.2 atlas unlock (this batch, 2026-12-21) and this report
together mean the KEY blocker no longer applies. [pcc:unverified]

## What the recovered instrument does and does not settle

The report's own open question: "the attack beats √N/D only for D ≥ 3 and N
roughly 2^28 (D = 5) to 2^48 (D = 3), and never for D = 2. That rests on full
rank persisting at t ~ N^(1/D), **which was not tested**." The frozen protocol
covers p = 251..2039 only; the larger-N test is a **fresh preregistration**
(the note's own wording), constrained by the N^ω construction work — feasible
sizes are modest (N ~ 2^16-2^18 on this box: a 10^5-row × 10^5-column rank
instance), well below the 2^28-2^48 crossover region, so it would extend the
rank premise, not confirm it at the crossover.

## Verdict

**B4 stays open with the gap named; the desk attempt is verified complete; the
optional rank test is unblocked (instrument recovered) and needs a fresh
preregistration.** [pcc:unverified]

- The core gap is unchanged and mathematical: t ≥ 2 joint equidistribution of
  adaptively chosen tuples `((aᵢ + bᵢk)P)` — character-sum bounds beyond
  Kohel-Shparlinski's t = 1, or a local-work complexity model. No desk work in
  this batch changes that.
- The in-scope payoff (the note §3): if H1′ extends to t ≥ 2, the
  coordinate-statistic census null results become theorems; until then they
  stay empirical. The program's main IC negatives are out of the model's scope
  regardless.

## Next action (named)

Fresh preregistration of the LOWDEG-RANK exact-rank test at larger N
(t ~ N^(1/D), D ≥ 3, feasible sizes 2^16-2^18 on this box), reusing the
recovered frozen scripts (`lowdeg_rank.py`, `modrank.py`) as the pinned
instrument; acceptance: full-rank fraction ≥ 0.9 at the new sizes with the
same null/shift controls. Until then the lead's next step remains the
t ≥ 2 character-sum / local-work question, which is a proof obligation, not a
run.

## Scope limits

- This is a status verification, not a new measurement: no rank computation was
  run on 2026-12-21.
- The LOWDEG-RANK verdict (HOLDS) is quoted from the frozen report, not
  re-derived; its protocol hash pin was not re-verified against the current
  checkout (the report's own `data.sha256` covers its data, not this session).
- The b4 note's H1′ bound and observations are `[pcc:unverified]` paper claims;
  this experiment does not promote them.