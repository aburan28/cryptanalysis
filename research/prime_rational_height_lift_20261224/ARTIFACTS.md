# Immutable raw artifacts

All six files were uploaded to content-addressed GCS objects and downloaded into temporary files for byte equality checks on 2026-12-24 UTC. Raw records remain outside Git. [pcc:unverified]

| File | Bytes | SHA-256 | GCS object |
|---|---:|---|---|
| `dev.json` | 7,146 | `4bb7506afdbf3d40fd6400cca66579575984f20e46a8411d94cb3e0106348b38` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/4b/4bb7506afdbf3d40fd6400cca66579575984f20e46a8411d94cb3e0106348b38` |
| `dev.jsonl` | 5,293,738 | `a7b5c0c00a0583c2769008499d99c52b52ceff8c39962fe5e2d4edc67f327a0f` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/a7/a7b5c0c00a0583c2769008499d99c52b52ceff8c39962fe5e2d4edc67f327a0f` |
| `final.json` | 659 | `5c314698251d405ef192d9bbe78d91e1c94f323e3808743de06be5ad3e7bc1db` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/5c/5c314698251d405ef192d9bbe78d91e1c94f323e3808743de06be5ad3e7bc1db` |
| `final.jsonl` | 44,486 | `8a7c015b482cfe9a127c1d4c7651246979c997fc7b9e2129d9ed5a0e29a80475` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/8a/8a7c015b482cfe9a127c1d4c7651246979c997fc7b9e2129d9ed5a0e29a80475` |
| `freeze.jsonl` | 7,551 | `9e3cae6482b560179ffb0d9fe1f8cede0e53cd2d8ed35504f350db7710d447f4` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/9e/9e3cae6482b560179ffb0d9fe1f8cede0e53cd2d8ed35504f350db7710d447f4` |
| `audit.json` | 93 | `c3dd1a8d49b177f7adf788453bc02ddfe5c5342f83f0e5577109a0c1d1fb33a2` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/c3/c3dd1a8d49b177f7adf788453bc02ddfe5c5342f83f0e5577109a0c1d1fb33a2` |

`audit.json` reports 23,108 development rows, 64 final rows, 128 independently verified rho logs and zero verified final witnesses. The audit is a source-independent self-check, not a PCC signature. [pcc:unverified]
