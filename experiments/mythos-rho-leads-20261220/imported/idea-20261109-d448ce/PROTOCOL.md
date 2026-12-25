# IDEA-20261109-d448ce — Phantom points of Sha[2]

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `unexamined`; recorded disposition: status=proposed; class=measurement; novelty=adaptation; recommended_priority=low; lead_delta.kind=advances_next_action; linked lead LEAD-EXO-low-degree-query-lower-bound atlas disposition=open_next_step (crypto:research/lead_sweep_20261110/leads.json))
**Tier**: live (unexamined) — imported live record; not curated by mythos-run-rho
**Column**: BARRIER · **Evidence strength**: none ·
**pcc**: unverified · **worker**: W5 ·
**PR**: 3241 (MERGED)
**Converted**: 2026-12-20
**Status**: `unexamined` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

A nonzero Sha[2] class of a rank-zero curve (e.g. 571a1) localises to a nonzero point of E(F_p)/2 at a positive Chebotarev density of good primes, and that point has no global label.

## Why this verdict (as recorded)

Only proposed; the minimal test needs mwrank second descent and Hensel lifting of quartic points, and neither PARI, Sage nor mwrank exists in this container. The statement concerns a global rank-zero curve and its reductions over many primes, not an ECDLP instance, and the record self-declares exponent 0; the linked lead (low-degree query lower bound) is only loosely related. No repository note mentions Sha localisation since 2026-11-09.

## Cheapest next test (as recorded)

Run mwrank/PARI on 571a1, reduce the two or three everywhere-locally-soluble quartics at good primes p<10^5 with even order, and compare the nonzero-localisation proportion with the Chebotarev prediction; a Sage host class, minutes of CPU.

## Exponent delta / distance to rho (as recorded)

0 (self-declared) / not quantified

## Sources checked (as recorded)

- ideas-corpus:ledger/proposals/IDEA-20261109-d448ce.yaml
- ideas-corpus:ideas/fable2-20261109-descent.md
- ideas-corpus:idea_index.json
- ideas-corpus:pr-triage-20261110.md
- crypto:docs/session-logs/2026-11-1{0..4}.md and research/ grep for IDEA-20261109-d448ce: no hit
- note: research-kb MCP and ecdb unavailable in this container; grep only

## Notes (as recorded)

Linked lead mismatch: LEAD-EXO-low-degree-query-lower-bound is about interpolation-degree lower bounds, not Sha. Could equally be filed out-of-scope (no ECDLP instance involved); kept unexamined because the record is in the prime-field question RQ-ECDLP-f655d3.

## Redteam (as recorded)

redteam: none recorded

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
