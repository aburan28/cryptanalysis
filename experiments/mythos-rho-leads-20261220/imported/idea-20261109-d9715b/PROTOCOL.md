# IDEA-20261109-d9715b — Root number of lift as bit of k

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `unexamined`; recorded disposition: status=proposed; class=representation; novelty=speculative; recommended_priority=medium; lead_delta.kind=advances_next_action; linked lead LEAD-ICP-char0-lifting-xedni-smoothness atlas disposition=open_next_step (crypto:research/lead_sweep_20261110/leads.json))
**Tier**: live (unexamined) — imported live record; not curated by mythos-run-rho
**Column**: LIFT · **Evidence strength**: none ·
**pcc**: unverified · **worker**: W5 ·
**PR**: 3191 (MERGED)
**Converted**: 2026-12-20
**Status**: `unexamined` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

The root number (2-Selmer parity) of the curve through integer lifts of P and Q is tested as a bit of k against a representative-shift control; the alternative (bias >=0.05 with shift agreement >=0.9) would give k bit by bit at about 2^111.

## Why this verdict (as recorded)

Only proposed: it needs PARI ellrootno on about 6N lifted curves, and no PARI/Sage is available in this container; no repository note or log since 2026-11-09 runs it. The lifting closure (crypto:research/prime_field_ic_closure_20261112/finish/lifting/PROOF.md) bounds success of lifted-point dependence by C/p but does not cover a curve-level invariant like the root number, and the linked lead's toy only tests the smoothness leg (R=1.002, SE 0.014). The record itself predicts the null.

## Cheapest next test (as recorded)

Three primes in [2^12,2^14] (one j=0, one random j each), PARI ellrootno on E~_{P,kP} for all k plus the representative-shift recomputation: about 6N root numbers, under an hour on a PARI host.

## Exponent delta / distance to rho (as recorded)

0 expected (null prediction); exponent-moving alternative only if per-bit bias >=0.05 appears / not quantified

## Sources checked (as recorded)

- ideas-corpus:ledger/proposals/IDEA-20261109-d9715b.yaml
- ideas-corpus:ideas/mythos2-20261109-descent.md
- ideas-corpus:idea_index.json
- ideas-corpus:pr-triage-20261110.md
- crypto:docs/session-logs/2026-11-1{0..4}.md and research/ grep for IDEA-20261109-d9715b: no hit
- note: research-kb MCP and ecdb unavailable in this container; grep only
- crypto:research/lead_sweep_20261110/LEAD-ICP-char0-lifting-xedni-smoothness/RESULT.md
- crypto:research/prime_field_ic_closure_20261112/finish/lifting/PROOF.md

## Notes (as recorded)

Left unexamined deliberately: it is the only record in this batch whose predicted-null has a live exponent-moving alternative. It is not a flagship because the root number is a parity of local data at bad primes of a degree-p^6 discriminant and the record's own null is the expected outcome.

## Redteam (as recorded)

redteam: none recorded

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
