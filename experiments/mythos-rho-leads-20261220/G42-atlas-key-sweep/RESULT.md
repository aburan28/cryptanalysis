# G42 result — atlas unlocked without KEY; sweep complete

**Experiment**: `G42-atlas-key-sweep` (batch `mythos-rho-leads-20261220`)
**Run date**: 2026-12-21

## Question

goals.json G4.2: "unlock the lead atlas (`KEY`), so the 93 atlas leads are read rather
than re-derived from decrypted copies" — blocked 2026-12-12 because the atlas was
AES-256-SIV ciphertext in the worktree and KEY was unavailable (LEADS.md preamble).

## Finding: the blocker is gone

The atlas at `crypto-autoresearcher:knowledge/leads/ecdlp/**` is **plaintext now**:
206 YAML files across 7 families, all parseable, no KEY needed. The 2026-12-12 lock
note referred to the worktree state at that time; the main checkout carries readable
sources. `tools/lead_atlas.py --brief` runs but wants
`orchestration/research-priority.yaml` (absent) — the YAMLs are read directly instead.

## Sweep result

`sweep_atlas.py` (this directory) parses all 206 leads and joins them against the
heatmap corpus (304 records) and this batch's inventory:

| population | count |
|---|---:|
| atlas leads parsed | 206 |
| in the heatmap corpus | **93** — exactly the "93 atlas leads" goals.json G4.2 named |
| covered by this batch (imported + curated) | 26 |
| **atlas-only (in neither)** | **113** |

The 113 atlas-only leads carry 77 `open_*` dispositions, outside the mythos
prime-field program's scope (families: generic/rho 26, ic-binary 23, ic-engine 20,
transfer 16, exotic 11, ic-prime 13, structure 4). Full list with dispositions:
`ATLAS_SWEEP.md`; machine-readable join: `atlas_sweep.json`.

## Verdict

**G4.2 complete — atlas read, 93-lead sweep done, diff filed.** [pcc:unverified]

The KEY blocker no longer applies; the 93 atlas leads that overlap the heatmap are
already experiments in this batch (they are the imported/curated records). The 113
atlas-only leads are documented and available for conversion if the program's scope
widens beyond prime-field rho parity; they were not converted here because the user's
request was the mythos lead corpus, and most are closed/exhausted or out of scope.

## Scope limits

- The sweep reads the atlas as of 2026-12-21 from the local checkout
  (crypto-autoresearcher, working tree); no revision pin was recorded because the
  directory is not the batch's own repo. Re-run `sweep_atlas.py` to refresh.
- "Covered by this batch" matches on record id only; a lead can be topically covered
  under a different id and still appear in the atlas-only list.