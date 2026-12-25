# G4.2 — unlock the lead atlas (KEY) and sweep the 93 atlas leads

**Lead**: G4.2 hygiene node (`goals.json` G4.2 `open`; `CLOSURE.md` reopen item 3)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `open` (hygiene) — blocks the real 93-lead sweep

## Claim

The lead atlas (`crypto-autoresearcher:knowledge/leads/ecdlp/**`) is AES-256-SIV ciphertext
in this worktree; `KEY` is not available, so `tools/lead_atlas.py` cannot run and the 93
atlas leads were re-derived from decrypted copies instead of read.

## Cheapest discriminating test

Obtain KEY (owner), run `tools/lead_atlas.py`, diff the 93 atlas leads against this batch's
inventory; every atlas lead not covered here gets its own experiment directory.

## Pre-registered falsifier

None (hygiene): the sweep either happens or the KEY is recorded unavailable and the batch
inventory is declared complete-with-caveat.

## Cost and hardware

None beyond KEY access.

## Launch

1. Locate KEY (owner / vault); verify `tools/lead_atlas.py` runs.
2. Sweep and diff against `../INDEX.md`.

## Artifacts and evidence

- `mythos-run-rho/LEADS.md` preamble (atlas lock note); `goals.json` G4.2.
