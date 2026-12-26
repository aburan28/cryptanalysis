# Adherence and coverage audit records

Procedure: [`docs/adherence-audit.md`](../../docs/adherence-audit.md). Tool:
`tools/adherence_audit.py`, byte-identical with crypto-autoresearcher (the
owner; `docs/shared-code.lock.json`). Evidence about agent runs and the
harness, **never** mathematical evidence, never cited in a ledger record,
claim or leaderboard row.

| path | what | written by |
|:--|:--|:--|
| `runs/<run-id>/run.json`, `instruction.md` | the run and the worker's verbatim instruction | `init` |
| `runs/<run-id>/spec.json` | frozen sub-requirements, written before the worker starts | spec agent, `ingest spec` |
| `runs/<run-id>/transcript.json` | transcript sources and their digests (`events.jsonl` stays local) | `transcript` |
| `runs/<run-id>/classification.<name>.json` | one taxonomy node per message and tool call | classifier (`agent`), keyword baseline (`keyword`) |
| `runs/<run-id>/judgement.<name>.json` | grades with verified evidence, claims, infeasibility | judge, `ingest judge` |
| `runs/<run-id>/report.{json,md}` | per-run metrics | `report` |
| `coverage/coverage.{json,md,svg}` | per-node assigned / worked / finished over runs; avoidance zones, tangents | `coverage` |
| `calibration/labels/<run-id>.json` | hand labels by a named person | `label-template`, then a human |
| `calibration/status.json` | judge vs hand labels: kappa, confusion, substitution recall | `calibrate` |

Records are write-once; a redo is a new run id or a new `--name`.
