# C5 / MOON-2 result — gate check: gate closed, no run

**Experiment**: `C5-moon2-macaulay-cdcl` (batch `mythos-rho-leads-20261220`)
**Check date**: 2026-12-21

## Question

MOON-2 (Macaulay span as CDCL propagator, IPASIR-UP in the m=3 tournament) is held as a
design note with a recorded gate: run it **only if the F4 replication shows sub-generic
warm cost**. Recorded kill screen if ever run: prior 0.005; kill on `e` lower CI >= 0.7 or
>= 100x enumeration field ops per triple.

## Gate evidence

1. Heatmap record `MOON-2` (prime_ic_lead_heatmap_20261114/leads.json):
   "Held as a design note gated on F4's slope (session log 2026-11-10 20:05Z: 'A2/M3
   stays a design note gated on F4's slope'); F4 then measured alpha_FRESH about 1.9, so
   the gate did not open and no run exists."
   Cheapest next test: "Extra arm in the lead review's m=3 tournament, <=10 CPU-hours;
   only if the F4 replication shows sub-generic warm cost."
2. `crypto:docs/session-logs/2026-11-11.md` (the replication analysis): the learned-clause
   structure is "table-building, not sub-generic amortisation; the per-target warm cost
   should then grow like r" — i.e. the warm cost is NOT sub-generic.
3. Session-log sweep 2026-11-12..2026-12-21 for "MOON-2" / "Macaulay" propagator work:
   no later mention; the gate has not been reopened.

## Verdict

**Gate closed — no run.** [pcc:unverified]

F4's measured slope (alpha_FRESH ~ 1.9, super-generic) and the 2026-11-11 replication
analysis both say the warm cost is not sub-generic, so the recorded precondition for a
MOON-2 run does not hold. The lead stays a design note with its recorded kill screen.
Reopen condition (unchanged): an F4 replication showing sub-generic warm cost.

## Scope limits

- This is a gate check, not a kill-screen run. The kill screen itself (prior 0.005,
  `e` lower CI / 100x bounds) has never been exercised.
- Sources are the heatmap record and the crypto session logs; no new measurement was run.