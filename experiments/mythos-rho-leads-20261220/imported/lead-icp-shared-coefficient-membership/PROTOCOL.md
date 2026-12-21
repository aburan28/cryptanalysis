# LEAD-ICP-shared-coefficient-membership — shared-coefficient membership circuit

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `unexamined`; recorded disposition: open_next_step (disposition_20261101: open_unexamined))
**Tier**: live (unexamined) — imported live record; not curated by mythos-run-rho
**Column**: ORACLE · **Evidence strength**: toy ·
**pcc**: unverified · **worker**: W1 ·
**PR**: None (None)
**Converted**: 2026-12-20
**Status**: `unexamined` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Share divisor-coefficient circuits (norm A^2-B^2 f=(X-r)U in L(6O), Graeffe tower) to test high-degree implicit factor-base membership more cheaply.

## Why this verdict (as recorded)

The only run sanity-checks a known identity: 0 chart violations, 0 Abel-sum violations in 140000 trials, split rate matches 1/720 (z=-0.53) (/home/user/crypto/research/lead_sweep_20261110/LEAD-ICP-shared-coefficient-membership/RESULT.md). It measures no circuit cost and no solver slope, so the cost question has no evidence either way. Survey: 'No measurement' (/home/user/crypto/research/prime_field_lead_assessment_20261107/atlas_survey.md, item 5).

## Cheapest next test (as recorded)

Prove chart correspondence on paper and freeze the k=3,4 census (>=5 usable distinct cells) per the next_step; local, desk plus <3 CPU-min.

## Exponent delta / distance to rho (as recorded)

unknown / not quantified

## Sources checked (as recorded)

- /home/user/crypto/research/prime_field_lead_assessment_20261107/atlas_survey.md
- /home/user/crypto/research/lead_sweep_20261110/LEAD-ICP-shared-coefficient-membership/RESULT.md
- /home/user/crypto/research/lead_sweep_20261110/LEAD-ICP-shared-coefficient-membership/PROTOCOL.md
- /home/user/crypto/research/lead_sweep_20261110/leads.json
- research-kb MCP and ecdb not available in this container; grep only

## Notes (as recorded)

Toy evidence is real but concerns correctness of the construction, not its cost, hence 'unexamined' for the lead's claim.

## Redteam (as recorded)

redteam: none recorded

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)

## Active work elsewhere (2026-12-20)

This record is being worked in another session right now: the Graeffe-membership cost
question ("is membership of all roots of C in a Kummer/Dickson tower factor base
testable in t steps?"), branch `research/prime-graeffe-membership-20261214`, draft PR
isogeny-labs/cryptanalysis#2884, worktree
`/home/adamburan/work/wt-prime-graeffe-membership-20261214`. Do not start this
experiment here without checking that thread first.
