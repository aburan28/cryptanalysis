# Content-addressed GCS evidence

Each object is at `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/<first-two-hex>/<sha256>`, with SHA-256 object metadata. Every object was uploaded, downloaded, and byte-compared on 2026-12-24 UTC. Development and corrected final files also reran byte-identically. No raw data file is tracked in Git. [pcc:unverified]

| File | SHA-256 | Bytes |
|---|---|---:|
| `dev.json` | `dfc103e40b29a7d83d8bc99f36d6113d15323adaa3acbfb39da44b69f3016b25` | 3,053 |
| `dev.jsonl` | `e71cf7be60eee61150c564ae5c667cb3a05cda3c8cbceb61734e688c636fecee` | 828,809 |
| `final.json` | `0246bb8cdf20777fca13ef8e41bc007a58b514ade02ff36c46a4f91a937a9320` | 568 |
| `final.jsonl` | `942d75f1776a71c95b2403ef25bdef9e6933f002754dcb20e4713ce2c8a5f62e` | 39,929 |
| `freeze.jsonl` | `56ed26b3800298a6cc3dc1624a16b05db628c6f4531322b7e0155ec688658724` | 4,616 |
| `audit.json` | `89ad44ec2f61506049dc8a89090adabbe3275d445987d0fa1907308989cda43d` | 92 |

The independently implemented affine audit checked all 8,612 development truth/flag labels, the exact coordinate target stream and frozen pass bits, 64 final targets, 128 full discrete-log recoveries, and two six-point witnesses. [pcc:unverified]
