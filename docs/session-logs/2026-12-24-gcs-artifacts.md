# GCS artifact backend — 2026-12-24

- PR: #3431, Conductor T-14164.
- The existing artifact tool accepted S3, file and read-only HTTP remotes. Added a GCS backend using a zero-generation upload precondition, SHA-256 custom metadata and hash-checked downloads.
- The 2,649,054-byte `candidate-dev.json` from PR #3344 was uploaded to `gs://setec-astronomy/cryptanalysis-artifacts/store` under SHA-256 `ace01c286bd85e45e0b8b46d588b1c107ccebdf6cec51618e9a0e3ca95607782`. A fresh download matched its size and hash.
- The first 34 oversized evidence files from 18 tracked PRs were uploaded or found already present, then downloaded and SHA-256 checked. Three paths reported by older size-check logs no longer exist at their current PR heads and were skipped.
- The checked-in configuration now names GCS as a second store while leaving historical S3 entries on S3. A scratch-repository `push` then `pull` without a remote override recovered the 2,649,054-byte evidence file from its GCS-tagged manifest entry.
- Created a GitHub OIDC provider restricted to `isogeny-labs/cryptanalysis`, a dedicated `cryptanalysis-gcs-ci` service account, and a read-only bucket grant conditional on the `cryptanalysis-artifacts/store/` prefix. Repository variables contain the provider and service account names; no service-account key was copied to GitHub. The `gcs-artifacts` label starts a GCS read check. Its CI result is pending.
- Local `gcloud` resolution under this checkout found an outdated `/usr/local/bin/gcloud`; the live check used `ARTIFACTS_GCLOUD=/opt/homebrew/share/google-cloud-sdk/bin/gcloud`.

Started: 2026-12-24T19:59:49Z (UTC). Updated: 2026-12-24T20:18:00Z (UTC).
