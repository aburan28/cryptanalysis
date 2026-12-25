# Immutable GCS artifacts

Seven raw files were uploaded to content-addressed GCS objects and downloaded into temporary paths for byte-equality checks on 2026-12-25 UTC. They are excluded from Git. [pcc:unverified]

| File | Bytes | SHA-256 | GCS object |
|---|---:|---|---|
| `dev.json` | 5,024 | `d361e4b7a897151eb73a42930027b0d1ea9083e5714ce98d45425961187225ae` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/d3/d361e4b7a897151eb73a42930027b0d1ea9083e5714ce98d45425961187225ae` |
| `dev.jsonl` | 244,543 | `27fab2cfeefe0a77f5cf9bda7bb4de869c51661a63d400f6993244e374ebe7d1` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/27/27fab2cfeefe0a77f5cf9bda7bb4de869c51661a63d400f6993244e374ebe7d1` |
| `freeze.json` | 4,895 | `458fbdb0dd759c768a013d6ebd89606c659ecb921d69d32bd45b7dd1ac892375` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/45/458fbdb0dd759c768a013d6ebd89606c659ecb921d69d32bd45b7dd1ac892375` |
| `freeze.jsonl` | 30,732 | `8ffdc4b074290d567f2e9218bf0f2546a648079f3f6d20d579c565214c04e26f` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/8f/8ffdc4b074290d567f2e9218bf0f2546a648079f3f6d20d579c565214c04e26f` |
| `final.json` | 245 | `aa2bd9f77f33cb893cce85cc0c7a54904b15cbed28a33ae1cc636a96c667be54` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/aa/aa2bd9f77f33cb893cce85cc0c7a54904b15cbed28a33ae1cc636a96c667be54` |
| `final.jsonl` | 76,079 | `def066718c703d9433c0c15b33badacefb7c664a836c5d4acc5a7aad8736a9f2` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/de/def066718c703d9433c0c15b33badacefb7c664a836c5d4acc5a7aad8736a9f2` |
| `audit.json` | 110 | `8ebdf2b72eee2095f7a9f176c4cfa0ae9c5fe975dac587993e95c3267bb7b943` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/8e/8ebdf2b72eee2095f7a9f176c4cfa0ae9c5fe975dac587993e95c3267bb7b943` |

The freeze JSONL digest matches the pre-log-recovery commit `ade5027439`. `audit.json` records 512 development rows, 64 frozen rows, 64 final rows, 128 independently verified rho logs and three full-point witnesses. It is not a PCC signed verdict. [pcc:unverified]
