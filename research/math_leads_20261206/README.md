# math_leads_20261206 — novel-mathematics ECDLP lead index

Generated 2026-12-07 02:09 UTC by the delphi lead-mining program, mythos-5-1 and mythos-5-2
(claude-mythos-5-1 / claude-mythos-5-2, Anthropic batch API), prompted as
computational number theory on the public synthetic benchmark
(p = 2^31 - 1, y^2 = x^3 - 3x + 21, n = 2147487637, B = 1536). No cryptanalysis
framing: the prompts ask for mathematics and its computational cost only.

## What this is

59 kept novel leads across 27 angles. Every raw lead (120 from waves 1-2 plus
wave 3) was scored by an independent novelty judge pass under the operator's
rubric — reward genuinely crazy but priced mathematics never evaluated in this
context; penalize the same old approaches (Semaev tuning, rho/BSGS variants,
plain CM transfer, standard covers, Coppersmith lattices, engineering) — and
the kept leads each got a development pass: the exact first experiment,
measurable gates with numbers, the kill threshold, and what a proof will
require (theorem-shaped obligations and which is hardest).

These are proposals. Nothing here is measured, proved or verified; treat every
statement as an unverified assertion [pcc:unverified]. No speedup claim, no
benchmark record, no leaderboard row derives from this file.

## Files

- `LEADS.md` — the kept leads, ranked by judge score, with experiments, gates
  and proof requirements.
- `leads.json` — the same data, machine-readable.
- `prior-work-digest-20261206.md` — the do-not-repeat baseline: measured
  negatives, closed no-gos, and all 643 lead titles from the 2026-12-01..06
  strategic program that these rounds were steered away from.

## Method (provenance)

1. Wave 1 (8 novel-math angles x 2 models): p-adic lifting and heights,
   additive combinatorics, character sums and walk spectra, summation-variety
   geometry, Riemann-Roch spaces and elliptic codes, the Cayley-graph word
   problem, random-matrix rank statistics, arithmetic dynamics.
2. Wave 2 (8 radical-representation angles x 2 models): quaternionic and
   higher-coefficient structures, the curve's own imaginary-quadratic order,
   generalized GHS via modular curves and covers, novel representations of the
   prime field, novel smoothness notions, RH machinery, difference algebra,
   tropical/non-archimedean geometry.
3. Wave 3 (8 further-out angles x 2 models): second passages on quaternion,
   imaginary-quadratic, smoothness and RH machinery, plus arithmetic topology,
   homological/sheaf-theoretic structure, operator algebras and index theory,
   optimal transport and information geometry.
4. Novelty judge (mythos-5-1, 10-lead chunks): KEEP/DROP with the rubric above;
   borderline rule keeps novelty>=2, same_old=0, priced, score>=2.
5. Development pass (alternating mythos-5-1/5-2, 8-lead chunks): experiment,
   gates, kill, proof requirements, proof status per kept lead.

Raw requests, batch receipts and model answers live under
`~/.delphi/strategic-ecdlp/math-leads-20261206/` (delphi home, not tracked
here).

## Sources checked (research-kb, 2026-12-06)

Queries for prior idea traffic in the adjacent families (8 queries, top hits):
quaternion/Brandt (KN-FIND-528ca0, RQ-SSI-3e3f54), ray-class-group bridges
(AUDIT, LEAD-STR-class-group-ecdlp-bridge), cyclotomic/ideal smoothness (FOLD,
RESEARCH_NIST_SOLINAS_EXPERIMENTS), arithmetic topology (p-adic class-number
limits sources), tropical scouting (scout-padic-tropical.round1, prev-1850,
ECDLP-IDEA-215 hyperfield circuit residue), Katz-Sarnac / arithmetic statistics
(scout-arithmetic-statistics.prior-run-1852, IDEA-20260806-bcbcf5),
difference algebra (ECDLP-IDEA-072 elliptic Hall coproduct, H-PFDR-8a4f44),
optimal transport (paper sources e104c43..., e9821de...). No result is
evidence of absence; adjacent ideas exist and the judge rubric is the novelty
control, not the KB.

## Next steps

The leads are ranked by judge score. The first move for any lead is its own
"Experiment" field: locally executable in at most one day. A lead dies when
its "Kill" threshold is crossed; it graduates when its gates hold and its
proof obligations (see "What a proof will require") are discharged or bounded.
