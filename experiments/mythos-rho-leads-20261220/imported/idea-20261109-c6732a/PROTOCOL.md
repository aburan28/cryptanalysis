# IDEA-20261109-c6732a — Sherali-Adams level / MILP nodes

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `unexamined`; recorded disposition: status: proposed; class: barrier; lead LEAD-ICE-generic-oracle-arity-cost-floor; lead_delta.kind: answers_obstruction; PR OPEN)
**Tier**: live (unexamined) — imported live record; not curated by mythos-run-rho
**Column**: BARRIER · **Evidence strength**: none ·
**pcc**: unverified · **worker**: W6 ·
**PR**: 3189 (OPEN)
**Converted**: 2026-12-20
**Status**: `unexamined` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Sherali-Adams level on bit-blasted mod-p multiplication gadgets and MILP node counts on interval PDP grow with n, testing the cross-characteristic proof-degree barrier.

## Why this verdict (as recorded)

No LP/MILP solver is installed here and no earlier study computed Sherali-Adams levels (grep for 'Sherali' over the corpus returns nothing). Context only: generic decomposition oracles were priced 7.09x above rho (lead_sweep LEAD-ICE-generic-oracle-arity-cost-floor), and the measured prime-field PDP SAT/SMT attempts did not finish at 20 bits (research/prime_field_smt_20261005/RESULT.md).

## Cheapest next test (as recorded)

Generate 20 UNSAT G(n) gadget instances for n=6..14, solve SA levels 1..4 with an exact LP (HiGHS or CBC), record l*(n); then D(n) MILP node counts at n=10..20.

## Exponent delta / distance to rho (as recorded)

0 (self-declared) / not quantified

## Sources checked (as recorded)

- ideas-corpus:ledger/proposals/IDEA-20261109-c6732a.yaml
- ideas-corpus:ideas/mythos-20261109-wildcards-more.md
- crypto:research/lead_sweep_20261110/LEAD-ICE-generic-oracle-arity-cost-floor/RESULT.md
- crypto:docs/session-logs/2026-11-1{0..4}.md and research/{prime_field_ic_closure_20261112,prime_leads_chase_20261113,prime_ic_leads_20261110}: grep for IDEA-20261109-c6732a returned no hit anywhere in /home/user/crypto or /home/user/cryptanalysis
- crypto:research/prime_field_smt_20261005/RESULT.md
- research-kb MCP and ecdb not available in this container; grep over /home/user/crypto and /home/user/cryptanalysis only; crypto-autoresearcher atlas is vault-encrypted and was not read.

## Notes (as recorded)

No data. Barrier idea only; a positive slope would restate the known hardness of the arithmetic gadget. All content [pcc:unverified].

## Redteam (as recorded)

redteam: none recorded

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
