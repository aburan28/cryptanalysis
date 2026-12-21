# L2 result — paired HornerQuad/QuotDiv report under identical conditions

**Experiment**: `L2-hornerquad-paired-report` (batch `mythos-rho-leads-20261220`)
**Run date**: 2026-12-21
**LEDGER item**: `mythos-run-rho/LEDGER.md` Open items, second bullet — "an
independently checked paired HornerQuad/QuotDiv report on the same preserved inputs
with equal projected base-field outputs and explicit exceptional-case scope
(`prime_field_evidence_status_20261211`)".

## What was run

The eight matched RR-norm cells (p = 65537, m ∈ {5,6}, t ∈ {3,4},
planted/generic), for BOTH arms — B4_Sym_RR_HornerQuad (20-var quadratic chain,
11 vars at m=5,t=3) and B4q_Sym_RR_QuotDiv (compact 15-var cubic quotient) —
under **identical conditions**, fixing the three mismatches the archived comparison
had (EVIDENCE_AUDIT.md):

1. **same thread count** for both arms (4; archived: 2 vs 4);
2. **same timeout** for both arms (150 s; archived: 75 vs 150);
3. **stale outputs deleted before every run** (the documented stale-output hazard);
   raw `.ms`/`.out`/`.err` preserved per cell with SHA-256 receipts, commands and
   wall times (`RESULT.json`, `logs/`).

Preserved inputs (SHA256SUMS.txt-verified against
isogeny-labs/workspace @ adb8637f74ec...):
`uncollapsed_rr_norm_msolve_20261205.json` (6d176b1b...),
`uncollapsed_rr_norm_followup_20261205.json` (70a96b09...).

## Results — all eight cells agree

| cell | HornerQuad | QuotDiv | agreement |
|---|---|---|---|
| m=5 t=3 planted | sat, nsol=1, qdim=1, 0.28s | sat, nsol=1, qdim=1, 0.09s | verdict+nsol+qdim; **planted witness shared-projection equal** (independent p_eval on both arms' equation lists) |
| m=5 t=3 generic | unsat, 0.14s | unsat, 0.14s | verdict |
| m=5 t=4 planted | timeout (empty), 150.9s | timeout (empty), 150.3s | verdict (both censored) |
| m=5 t=4 generic | timeout (empty), 152.2s | timeout (empty), 150.4s | verdict (both censored) |
| m=6 t=3 planted | sat, nsol=1, qdim=1, 0.08s | sat, nsol=1, qdim=1, 0.07s | verdict+nsol+qdim; **planted witness shared-projection equal** |
| m=6 t=3 generic | unsat, 0.09s | unsat, 0.09s | verdict |
| m=6 t=4 planted | timeout (empty), 156.4s | timeout (empty), 150.2s | verdict (both censored) |
| m=6 t=4 generic | timeout (empty), 158.7s | timeout (empty), 150.3s | verdict (both censored) |

Exceptional-case scope, explicit: planted cells at t=3 complete with qdim=1 on both
arms and share the same projected base-field witness; generic cells are unsat on both
arms (empty variety, matching the archived "qdim=0 for generic"); all t=4 cells
censor at the 150 s bound on both arms (the archived depth-4 timeouts reproduce under
matched conditions — they are not an arm asymmetry).

## Verdict

**The LEDGER's missing item is delivered for the eight matched cells**: same inputs,
same conditions, preserved raw evidence, independent checks, explicit exceptional-case
scope. [pcc:unverified]

- Equal projected base-field outputs: established for the planted cells by direct
  polynomial evaluation of the shared witness on both arms' systems (the witness is
  the same RR-norm witness by construction; the shared-name projection is checked
  equal). For the generic cells, both arms report the empty variety, so there is no
  solution set to compare — the paired evidence is verdict agreement.
- Complete-cost comparison: still **not** established — the t=4 cells never complete
  under either arm at 150 s, so no completion-cost ratio exists at depth 4; the t=3
  planted cells complete on both arms (wall times recorded, but with only one
  completed pair per m, no timing claim is made).

## Scope limits

- msolve 0.11.0 output for p ≥ 2^15 is a rational-parametrization encoding that was
  not reverse-engineered here; solution-set equality for generic cells would need
  that parser. The planted-witness check is independent of it.
- This report covers the eight matched cells only — the archived 60+24-case panels
  were not re-run.
- Wall times are single-host, contended-box observations (shared machine, other
  sessions active); they are recorded, not used for a speed claim.

## Next action (named)

None required by the LEDGER item — it is delivered. If a depth-4 completion-cost
comparison is ever wanted, it needs a longer timeout budget or a smaller cell
(e.g. m=4 at t=4) and a pre-registered protocol; not proposed here.