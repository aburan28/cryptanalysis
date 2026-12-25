# C1 result — lifting/xedni height gap: desk analysis; obstruction named, next experiment identified

**Experiment**: `C1-lifting-height-gap` (batch `mythos-rho-leads-20261220`)
**Desk date**: 2026-12-21
**Records covered**: `LEAD-TRF-global-lift-small-height`, `CL-A8`,
`LEAD-EXO-global-lift-height` (the Tier C group of LEADS.md).

## The question

Close (or name the obstruction to) the gap between the height theorem's vacuous
range and the naive-lift cost, for growing-rank lifting (xedni / global-lift
relations mod p).

## What is proved (and its exact scope)

1. **Theorem X** (`crypto:research/prime_leads_chase_20261113/L4-lifting/PROOF.md`,
   paper-only, not machine-checked, `[pcc:unverified]`; adversarial checker
   `L4-check/CHECK.md`: "sound with gaps"): under the fresh-mask model (FM), H1
   (torsion coprime to q) and `(gamma_s * rho_0)^(s/2) < q`, the per-trial success
   probability of a useful relation is `<= |M|/q` with
   `|M| = sum_s C(k,s+1) * ((2*floor((gamma_s*rho_0)^(s/2))+1)^(s+1) - 1)/2`,
   where `rho_0 = max_i hat(P_i) / lambda(<P_1..P_k>)` and `S` bounds the rank.
   The bound is independent of lift construction, number-field degree and height
   normalisation.
2. **Iwasawa R2** closes the Q case **conditional on Lang's height conjecture**.
3. **2026-11-12 finish note** (`crypto:research/prime_field_ic_closure_20261112/`):
   unconditional asymptotic bound for classic xedni over Q and number fields of
   polylog degree (Theorems 1-2, paper, not machine-checked); collinear-lift rate
   slope -0.851 vs p, rate*p/ln p ~ 1.7..2.0 over 8..20 bits.

## What is vacuous, exactly

- Theorem X excludes rho-beating rates only at rank `~ sqrt(log p / log log p)`
  (xedni) or `~ log p / log rho` (fixed-lift, Silverman-Suzuki) — at 256 bits
  these do not exclude any rho-beating rate at realistic ranks.
- The recorded exclusion thresholds grow with the rank: the heatmap record text
  reads "b >= 265,842,1773,3134,5015 bits for r >= 2..6" (punctuation ambiguous —
  five thresholds for five ranks, or 265,842 plus three more; quoted verbatim,
  not re-derived here) — vacuous at real sizes either way.
- The naive-lift cost: box-height Q-lift counts grow with slope 1.77 in B, and
  B50 grows ~ p^1.7 for p = 7..23 (toy fits, `LEAD-EXO-global-lift-height`), so
  naive bounded-height lifts need height far above sqrt(p). The theorem's
  conditional form then needs the **ratio** rho to be small; whether
  relation-carrying lifts have small rho is exactly what is unmeasured.

## The obstruction (named, from the continuation protocol)

`crypto:research/prime_leads_chase_20261113/CONTINUATION_PROTOCOL.md`:
"growing-rank lifting stays blocked until an explicit public small-height lift
selector exists" — i.e. **no known fast way to find a small-height preimage of
the reduction map**. Until that exists, every rho_0 in Theorem X is a measured
ratio of a population that does not contain the useful lifts.

## Checker gaps that keep the closure open (`L4-check/CHECK.md`)

- **F1 (high)**: the measured rho distribution comes from lifts that carry **no**
  relation — wrong population; the required tail is 2^-128 and a post-hoc
  selection filter was applied. The (ii) verdict "ranks 7-8 excluded at measured
  rho" is unsupported.
- **F2**: H1 holds for degree d only while `d < log_3 q` (~161 at 256 bits,
  Merel-Oesterle); the unconditional rho_0 step over K and Galois-conjugate lifts
  are open.
- **F3**: in the fixed-factor-base variant, the masked coefficient of the Cramer
  relation is not guaranteed as written.
- Durability: the L4 lab files live only on a session scratchpad (manifest
  38/38 verified at review time); the closure note's Prop 3 text no longer
  exists, so "closes Prop 3" is checkable only against a one-line summary.

## Verdict

**The gap does not close by desk work — the obstruction is named and the next
discriminating experiment is identified.** [pcc:unverified]

The three records agree on one picture: Theorem X is the right shape (per-trial
1/q with a height-ratio conditioning), the Q/number-field branch has conditional
and asymptotic closures, but the unconditional 256-bit statement needs (a) a
small-height lift selector that produces relation-carrying lifts with measured,
small rho, and (b) the r >= 7 heights that the Weierstrass path never measured.

## Next discriminating experiment (named by the records, with controls)

1. **Small-height lift selector** (the protocol's blocker): an explicit public
   construction of preimages of the reduction map with bounded height — acceptance:
   produces relation-carrying lifts whose rho is measured, not assumed; negative
   control: the same measurement on no-relation lifts (the F1 population) must
   show the old, larger rho.
2. **r = 7..9 selected-lift height panel** on a 24-28-bit prime-order curve
   (local CPU; named identically in both TRF and EXO records): measure heights,
   then the crossover vs sqrt(q). Control: the r <= 6 Weierstrass measurements
   must reproduce.
3. Until (1) and (2) exist: paper only (CL-A8's own wording). The function-field
   branch (atlas: "pursue both branches", IDEA-20261009-581f5d) is a separate
   open track, not started.

## Scope limits

- Desk analysis only; no measurement run. All quoted numbers are the records'
  own `[pcc:unverified]` figures, re-quoted not re-derived.
- The "b >= 265,842,..." threshold string is quoted verbatim from the heatmap
  record; its punctuation is ambiguous and was not re-derived from the closure
  ledger (available at
  `crypto:research/prime_field_ic_closure_20261112/closure-ledger.md`).
- This closes the C1 experiment as "obstruction named + next experiment
  identified"; the lead itself stays open (the records' own status).