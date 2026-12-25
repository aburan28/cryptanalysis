# Immutable GCS evidence

Each object is at `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/<first-two-hex>/<sha256>` with SHA-256 object metadata. Every upload was downloaded and byte-matched on 2026-12-24 UTC; development and final outputs also reran byte-identically. No raw data file is tracked in Git. [pcc:unverified]

| File | SHA-256 | Bytes |
|---|---|---:|
| `dev.json` | `bf8da276d4b4d24ff89be922b7860dd97404bb94d0a2a45715d986021bce8d99` | 3,946 |
| `dev.jsonl` | `95161aa30ce3af8b8fafce6a624f9c6de5e658037fb4dbc9485b7c631c527856` | 1,510,097 |
| `final.json` | `2b1eba63ca78192e2ae99123d537f659063d0beaefefde27c507260f09aeb9b9` | 658 |
| `final.jsonl` | `ccff7064460c773f6d6a164dc55c01fbc869ff00def3e9644dde55c243b3549d` | 41,013 |
| `freeze.jsonl` | `71116599b86834528d01f57133608fb101a43979a971672d6065d44ed009140b` | 4,744 |
| `audit.json` | `ed614bf6e0e7460368d29728ebadafb9c55a5e58d6775e7438d4bcd4bd015e8e` | 92 |

Independent integer and affine replay checked all 8,618 development labels, the frozen target law, 64 final targets, and 128 verified rho logs. [pcc:unverified]
