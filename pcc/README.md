# pcc: proof-carrying claims

Data for `tools/pcc/pcc.py`. The contract is `docs/SABOTAGE_RESISTANCE.md`
(AGENTS.md, "Sabotage is assumed: proof-carrying claims").

- `keyring.json`: public keys that may sign verdicts, and the SHA-256 of every
  trusted execution-proof verifier. The owner edits it; producers never do:
  the gate reads the base branch's copy on a pull request and fails a change
  whose SHA-256 is not the repository variable `PCC_KEYRING_SHA256`.
- `ledger.jsonl`: the append-only, hash-chained ledger (genesis, verdicts,
  recorded checkpoint bypasses). `pcc.py ledger verify` checks the chain.
- `claims/`: one `PCC-YYYYMMDD-xxxxxx.json` per claim, created by `pcc.py claim new`.

## Owner instructions: the CI AWS keys (owner only)

Status as of 2026-12-06. This section is a record and a to-do for the repository
owner; it is `[pcc:unverified]` in the lab's sense.

Which workflow uses which credential (read from the workflow files):

| workflow, job | secrets | region | bucket |
|---|---|---|---|
| `pcc-gate.yml`, jobs `pcc-gate` and `sign`, step "Pull storage-backed PCC claim inputs" | `secrets.ARTIFACTS_AWS_ACCESS_KEY_ID`, `secrets.ARTIFACTS_AWS_SECRET_ACCESS_KEY` | `vars.ARTIFACTS_AWS_REGION`, default `us-west-2` | `s3://setec-astronomy-artifacts` (store prefix `store`, from `.artifacts/config.json`) |
| `bench-records.yml`, job `records` | `secrets.ARTIFACTS_AWS_ACCESS_KEY_ID \|\| secrets.AWS_ACCESS_KEY_ID` and `secrets.ARTIFACTS_AWS_SECRET_ACCESS_KEY \|\| secrets.AWS_SECRET_ACCESS_KEY` | `vars.ARTIFACTS_AWS_REGION`, default `us-east-2` | the same store, through `tools/benchrec.py` |

Two corrections to the shorthand "pcc-gate and artifacts.yml use the
`ARTIFACTS_*` pair, bench-records uses the `AWS_*` pair". `bench-records.yml`
uses the `ARTIFACTS_*` pair first and falls back to the `AWS_*` pair only when
the first is unset; since the `ARTIFACTS_*` pair is set (and invalid), the
fallback is never reached. `artifacts.yml` uses no AWS credential at all: its
jobs run the tool's unit tests, the store-policy check and
`wire_workflows.py --check` on a sparse checkout and never call S3, so it needs
no `PutObject`. The write access is needed only by the "Copy raw files that are
in Git into the store" step of `bench-records.yml` (`benchrec.py upload`).

Current failures, as reported from the failing runs:

- The `ARTIFACTS_*` pair returns `InvalidAccessKeyId` ("The AWS Access Key Id
  you provided does not exist in our records"): the key was deleted or rotated
  in IAM.
- The `AWS_*` pair returns "The security token included in the request is
  invalid".

Consequence: since 2026-11-25 the `pcc-gate` job has failed at the S3 pull
before any ledger or claim step could matter, and the `pcc-gate` and `records`
checks are red on every pull request. (This change set runs the canary and the
ledger check before the pull, so those steps now report even while the key is
invalid; "Verify all claims" still follows the pull and stays red until the key
works.)

Fix, in this order:

1. In IAM, create a new access key for a principal that has only these
   actions on `arn:aws:s3:::setec-astronomy-artifacts` and its objects:
   `s3:ListBucket` (bucket) and `s3:GetObject` (objects) for the pulls in
   `pcc-gate.yml` and the `--verify-s3` check in `bench-records.yml`; add
   `s3:PutObject` (objects) only if `bench-records.yml` is to keep uploading raw
   files from pull requests. Without `s3:ListBucket`, S3 answers 403 for an
   absent key (`tools/artifacts/artifacts.py` says so).
2. In repository Settings, Secrets and variables, Actions, set the repository
   secrets `ARTIFACTS_AWS_ACCESS_KEY_ID` and `ARTIFACTS_AWS_SECRET_ACCESS_KEY` to
   the new pair. Replace or delete `AWS_ACCESS_KEY_ID` and
   `AWS_SECRET_ACCESS_KEY` too (they are the fallback in `bench-records.yml`).
   Check the variable `ARTIFACTS_AWS_REGION` matches the bucket's region; the two
   workflows default to different regions.
3. Re-run the `pcc-gate` workflow on a pull request and confirm the step
   "Pull storage-backed PCC claim inputs" passes, then re-run `bench-records`.
4. Delete the old keys in IAM.

Agents cannot read or set these secrets: the GitHub API path for repository
secrets is blocked in agent sessions, so this is owner-only. Never paste a key
into a chat, a pull request or a file in the repository.
