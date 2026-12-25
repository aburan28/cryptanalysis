# LEAD-ICE-gag-contraction-planner — GAG contraction-order planner

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `engineering`; recorded disposition: open_next_step)
**Tier**: adjacent (engineering) — imported live record; not curated by mythos-run-rho
**Column**: ORACLE · **Evidence strength**: desk ·
**pcc**: unverified · **worker**: W3 ·
**PR**: None (None)
**Converted**: 2026-12-20
**Status**: `engineering` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Choose chain vs tree contraction order of a Semaev/graph-of-gadgets system to lower F4 matrix size.

## Why this verdict (as recorded)

Only evidence: msolve F4 on F_{p^3}, n=m=3: monolithic S_4 used 0.110x the chained system's matrix cells, tree 1.095x, explicitly 'not an ECDLP cost claim' (survey line 43). Sweep proxy (counted Macaulay) ranks monolithic far costlier and cannot separate chain from tree (tree/chain==1 by construction), so it is an unusable planner (crypto:research/lead_sweep_20261110/LEAD-ICE-gag-contraction-planner/RESULT.md). Related LEAD-ICE-semaev-chain-cost-model is closed by cost model (t*=m*, topology-blind) in the binary model. No prime-field m=3/4 chain-vs-tree measurement exists.

## Cheapest next test (as recorded)

Prime-field m=3 (chain vs monolithic vs tree) with msolve below the 2^16 bound on a local x86 cell, paired instances, A/A control.

## Exponent delta / distance to rho (as recorded)

0 expected (contraction order changes constants; semaev-chain cost model is topology-blind) / not quantified

## Sources checked (as recorded)

- crypto:research/prime_field_lead_assessment_20261107/atlas_survey.md
- crypto:research/lead_sweep_20261110/leads.json
- crypto:research/leads_20261111/lane_B_binary_ic.md
- crypto:research/lead_sweep_20261110/LEAD-ICE-gag-contraction-planner/RESULT.md
- not available: research-kb MCP, ecdb (grep used)

## Notes (as recorded)

Recorded title empty. The F4 matrix ratio was over F_{p^3}, not E(F_p). Likely constant-factor if it ever works. research-kb MCP and ecdb not available in this container (grep only); atlas YAML vault-encrypted, so atlas text read only through the 2026-11-07 survey. Sweep RESULT.md files are single stdlib toy runs by subagents (research/lead_sweep_20261110/SWEEP_REPORT.md says weak evidence, triage only).

## Redteam (as recorded)

redteam reviewed: True; change: True; prior verdict: open; reason: Chain vs tree vs monolithic contraction changes F4 matrix size by constant factors at fixed m (0.110x, 1.095x; atlas_survey.md line 43, explicitly 'not an ECDLP cost claim'), and the sibling LEAD-ICE-semaev-chain-cost-model is topology-blind (t*=m*, atlas_survey.md line 150). The proposed prime-field m=3/4 msolve panel can only rank presentations by a constant; no outcome moves the exponent.

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
