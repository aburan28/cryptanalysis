# IDEA-20261109-42f44f — 42f44f Chained x-doubling base

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `unexamined`; recorded disposition: YAML status: proposed, approved_by: null; wave tag [adaptation] (wave lead 4); PR #3184 OPEN)
**Tier**: live (unexamined) — imported live record; not curated by mythos-run-rho
**Column**: ORACLE · **Evidence strength**: none ·
**pcc**: unverified · **worker**: W7 ·
**PR**: 3184 (OPEN)
**Converted**: 2026-12-20
**Status**: `unexamined` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Compare five presentations of the auxiliary-curve 2^k-torsion predicate (flat binomial, squaring chain, chained x-doubling, kernel polynomial, random split polynomial) at the F4 wall on S_4 for k in 3..6.

## Why this verdict (as recorded)

Nothing was run: the record needs Sage or Magma with an F4 harness and a p near 2^16 with 64 | p-1 and a prime-order curve; no output for this id exists in /home/user/crypto. Same nearby closures as b43920 (A10 presentations FAILED, L3 Theorem F, A5c Dickson torus tower is 'H_same', the same F4 computation on different numbers: crypto:docs/ic/factor-base-encyclopedia/README.md).

## Cheapest next test (as recorded)

F4 at k in {3,4,5,6} (B=2^k), 10 targets, five arms, matching memory ceiling (Sage/Magma/msolve host; minutes to hours).

## Exponent delta / distance to rho (as recorded)

0 (self-declared) / not quantified

## Sources checked (as recorded)

- ideas-corpus:ledger/proposals/IDEA-20261109-42f44f.yaml
- ideas-corpus:ideas/mythos-20261109-relations-more.md
- crypto:docs/ic/factor-base-encyclopedia/README.md
- crypto:research/prime_leads_chase_20261113/README.md

## Notes (as recorded)

Inherits the open PKM question (D(8,3)) of the Kummer tower only through presentation; self-declared delta 0. | research-kb MCP and ecdb not available in this container (grep only); crypto-autoresearcher atlas is vault-encrypted and unread

## Redteam (as recorded)

redteam: none recorded

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
