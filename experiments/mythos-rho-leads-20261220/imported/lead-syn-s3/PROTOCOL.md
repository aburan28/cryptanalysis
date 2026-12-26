# LEAD-SYN-S3 — S3 no-wrap closedness screen

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `unexamined`; recorded disposition: proposed #7; closure-free kill screen)
**Tier**: live (unexamined) — imported live record; not curated by mythos-run-rho
**Column**: BARRIER · **Evidence strength**: none ·
**pcc**: unverified · **worker**: W9 ·
**PR**: None (None)
**Converted**: 2026-12-20
**Status**: `unexamined` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Closure-free necessary criterion for bounded LFD: the no-wrap ideal space must stay non-closed, an evaluation-matrix kernel.

## Why this verdict (as recorded)

Not run (no S3 record in research/ or session logs 11-12..14). The screen would test whether the no-wrap ideal space stays non-closed at large k for six presentations at D=3,4,5; stated cost 12,951 monomials / 665 s at D=5,k=12 against a 55,455-column closure; tier 1 <=5 CPU-hours (leads_20261112 README).

## Cheapest next test (as recorded)

Tier 1: closedness depth for Kummer, coset, t=0, map image, Dickson on the existing engine at D=3,4,5 (<=5 CPU-hours, local).

## Exponent delta / distance to rho (as recorded)

none (kill screen, not a certificate) / not quantified

## Sources checked (as recorded)

- crypto:research/leads_20261112/README.md
- crypto:research/leads_chase_20261112/PROTOCOL.md

## Notes (as recorded)

research-kb MCP, ecdb and the lead atlas were not available in this container; grep over crypto repo only.

## Redteam (as recorded)

redteam: none recorded

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
