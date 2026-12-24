# Immutable GCS evidence

Each object is `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/<first-two-hex>/<sha256>`. Uploads used `sha256` object metadata; each object was downloaded and byte-compared with the local source on 2026-12-24 UTC. Two local deterministic replays matched each source byte-for-byte. [pcc:unverified]

| File | SHA-256 | Bytes |
|---|---|---:|
| `dev.json` | `cd2c39ede83f7ce0b92fdf44c6cccc6622338fb9e33517aa8617794b9569dd85` | 2,680 |
| `dev.jsonl` | `230ab1e01405c5fce4e10d2181d55bb35fd4c95a29061bac3053a6df70ee7df5` | 734,478 |
| `final.json` | `460a53ac5840a721fb4fdcf9b300814ee0d9860887b3f49c0330d7af47cb7079` | 925 |
| `final.jsonl` | `099c5b4c306316aa84f63df8b1680789e8bee78ae31eea18ee4011a752e8187c` | 31,204 |

The JSONL files contain every development score or held-out target, charged `F_p` operations, and held-out recovered logs. No planted scalar is used. [pcc:unverified]
