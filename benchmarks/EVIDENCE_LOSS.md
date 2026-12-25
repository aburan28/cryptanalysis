# Evidence loss: benchmark records

Date: 2026-12-10.

Nine records referenced raw outputs and reports that are not in Git, are not in
a `.artifacts.json` manifest, and were never uploaded. This note records the
loss; it does not assert that the runs did not happen.

| record | status | missing |
| --- | --- | --- |
| `20261127T1649Z-fp-m31-five-leads` | censored | 297 raw files |
| `20261127T1623Z-fp-m31-local` | censored | 126 raw files |
| `20261127T1736Z-m31-e2e-integrated` | censored | 106 raw files |
| `20261127T1801Z-m31-e2e-m2` | invalid | 78 raw files |
| `20261124T0439Z-m31-native-local` | censored | 41 raw files and report |
| `20261121T2238Z-mitm-coset-filter-ratchet` | measured | 24 raw files, entry directory and report |
| `20261124T0449Z-m31-coordinate-priority-local` | censored | 18 raw files and report |
| `20261127T1701Z-fp-m31-degree16` | invalid | 11 raw files |
| `20261204T0003Z-pkm-rr-presentation-phase1-jobs1` | open | empty registration |

## Why the bytes are unavailable

- `git log --all` and `git rev-list --all --objects`: the scripts and some
  reports are in history; the raw files never were.
- Every referenced raw path is absent from the checkout and the run directories.
- `tools/artifacts/artifacts.py status`: 30,751 entries, 0 hydrated; the local
  cache is empty.
- `aws sts get-caller-identity` returns `NoCredentials`; the recorded `s3_uri`
  objects cannot be listed or pulled from this environment.
- The recorded hosts were ephemeral containers; this host has no Docker access
  and no copy of their filesystems.

## What this repository now does

- The missing `.artifacts.json` manifests are reconstructed from each record's
  own recorded `s3_uri`, `sha256` and `bytes`. No hash or size is invented.
- The three missing reports are replaced by clearly labelled loss-note PDFs that
  identify the record and state that the original was not preserved.
- The measured `20261121T2238Z-mitm-coset-filter-ratchet` record is pinned in
  `benchmarks/integrity-exclusions.json` and excluded from comparisons.
- The empty PKM registration was removed from the active ledger; it had no
  command, metric, raw data or report.
- `benchmarks/progress/` is regenerated.

## Boundary

The reconstructed manifests restate the store locations and digests the records
already declared. They are not a new S3 verification: `--verify-s3` was not run
because this environment has no credentials. The loss-note PDFs are not the
original reports. A future run whose raw bytes are uploaded can replace its
manifest and rerun `python3 tools/benchrec.py check --base origin/main
--verify-s3`.
