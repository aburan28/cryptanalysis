# GCS artifact backend — 2026-12-24

- PR: #3431, Conductor T-14164.
- The existing artifact tool accepted S3, file and read-only HTTP remotes. Added a GCS backend using a zero-generation upload precondition, SHA-256 custom metadata and hash-checked downloads.
- The 2,649,054-byte `candidate-dev.json` from PR #3344 was uploaded to `gs://setec-astronomy/cryptanalysis-artifacts/store` under SHA-256 `ace01c286bd85e45e0b8b46d588b1c107ccebdf6cec51618e9a0e3ca95607782`. A fresh download matched its size and hash.
- `python3 -m unittest tools/artifacts/test_artifacts.py` passed 45 tests before the metadata-field correction; rerun after the correction is pending.
- `.artifacts/config.json` is reserved by Conductor T-8377. GitHub Actions has AWS artifact secrets but no GCS credential or workload identity configuration. Keep this PR draft until repository configuration and CI access are settled.
- Local `gcloud` resolution under this checkout found an outdated `/usr/local/bin/gcloud`; the live check used `ARTIFACTS_GCLOUD=/opt/homebrew/share/google-cloud-sdk/bin/gcloud`.

Timestamp: 2026-12-24T19:59:49Z (UTC).
