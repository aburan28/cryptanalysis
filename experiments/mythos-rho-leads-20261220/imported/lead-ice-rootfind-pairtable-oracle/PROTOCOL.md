# LEAD-ICE-rootfind-pairtable-oracle — Root-find / pair-table oracle

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `engineering`; recorded disposition: open_blocked)
**Tier**: adjacent (engineering) — imported live record; not curated by mythos-run-rho
**Column**: ORACLE · **Evidence strength**: measured ·
**pcc**: unverified · **worker**: W3 ·
**PR**: None (None)
**Converted**: 2026-12-20
**Status**: `engineering` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Replace the Gröbner solve of a decomposition by exact root-finding plus a folded pair table.

## Why this verdict (as recorded)

The oracle is exact and 383x-46,911x faster per decomposition than F4 (survey), but it is the generic table family, bounded by S*T^2>~N, and the validated prime ladder shows the priced ratio rising from 5.47x to 13.5x (crypto:docs/ic/LEADERBOARD.md (Table B prime rows, lines 238-245: matched-rho gap 5.47x at 11.9 bits ... 13.5x at 23.4 bits)). Sweep toy (crypto:research/lead_sweep_20261110/LEAD-ICE-rootfind-pairtable-oracle/RESULT.md) saw IC/rho cross below 1 at 20 bits (0.82/0.71/0.45 at w=0/0.1/1) but with 5 replicates, DP-overhead-inflated rho and unsealed pricing; the sweep session log reads it as an artefact (crypto:docs/session-logs/2026-11-10.md line 1070), and the validated Table B at 20 bits is 8.3x. The 'blocked' pricing blocker has since been met by the band-priced Table B rows.

## Cheapest next test (as recorded)

Re-run Table B to 28-32 prime bits on an isolab-eks x86 host with the 0/0.1/1 GAE band; a ratio still rising confirms exhaustion of the pair table.

## Exponent delta / distance to rho (as recorded)

0 (generic pair table; measured table exponents 0.60-0.84 vs rho 0.50, via survey) / 5.47x (11.9 bits) to 13.5x (23.4 bits) over matched strong rho, widening (crypto:docs/ic/LEADERBOARD.md (Table B prime rows, lines 238-245: matched-rho gap 5.47x at 11.9 bits ... 13.5x at 23.4 bits))

## Sources checked (as recorded)

- crypto:research/prime_field_lead_assessment_20261107/atlas_survey.md
- crypto:research/lead_sweep_20261110/leads.json
- crypto:docs/ic/LEADERBOARD.md
- crypto:docs/session-logs/2026-11-10.md
- crypto:research/lead_sweep_20261110/LEAD-ICE-rootfind-pairtable-oracle/RESULT.md
- crypto:research/prime_field_ic_closure_20261112/chase-synthesis.md
- not available: research-kb MCP, ecdb (grep used)

## Notes (as recorded)

Disagreement: recorded open_blocked (2026-10-29) vs newer validated Table B (validated_with_caveats, pricing_ok=False). Newer wins; the sweep toy 20-bit win is an artefact reading, not evidence. research-kb MCP and ecdb not available in this container (grep only); atlas YAML vault-encrypted, so atlas text read only through the 2026-11-07 survey. Sweep RESULT.md files are single stdlib toy runs by subagents (research/lead_sweep_20261110/SWEEP_REPORT.md says weak evidence, triage only).

## Redteam (as recorded)

redteam: none recorded

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
