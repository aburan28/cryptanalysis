# Content-addressed GCS evidence

Seven raw files were uploaded to SHA-256-addressed GCS objects and downloaded to temporary files for byte-equality checks on 2026-12-25 UTC. They are excluded from Git. [pcc:unverified]

| File | Bytes | SHA-256 | GCS object |
|---|---:|---|---|
| `dev.json` | 4,792 | `cc3166199e399bac09630a4bd8cef6227bf3a32904a3d2f6bf2f730cd1769bfb` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/cc/cc3166199e399bac09630a4bd8cef6227bf3a32904a3d2f6bf2f730cd1769bfb` |
| `dev.jsonl` | 155,756 | `0dbf0fcbabb29a116303d9b6900fa821fefc024ed76c50fdae0de5823dcd0f65` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/0d/0dbf0fcbabb29a116303d9b6900fa821fefc024ed76c50fdae0de5823dcd0f65` |
| `freeze.json` | 4,551 | `d1e6245b342e516dd86dd30a7d8e2bd672463348de9520bc7ac616d1325b0619` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/d1/d1e6245b342e516dd86dd30a7d8e2bd672463348de9520bc7ac616d1325b0619` |
| `freeze.jsonl` | 39,121 | `10a37391604bb90d2a5287a6d7ee81cad07bef2fb9df7e9fa0245b9f69d73dbd` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/10/10a37391604bb90d2a5287a6d7ee81cad07bef2fb9df7e9fa0245b9f69d73dbd` |
| `final.json` | 247 | `2521addbfab82f25c3ec5e6e389575a4ae92e2c7561d9f9a5f5740ad89aa10bf` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/25/2521addbfab82f25c3ec5e6e389575a4ae92e2c7561d9f9a5f5740ad89aa10bf` |
| `final.jsonl` | 82,724 | `1b93a79b67a2ca1c4e36e94670bec51746f6bc983613dee14156475c9a944ac1` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/1b/1b93a79b67a2ca1c4e36e94670bec51746f6bc983613dee14156475c9a944ac1` |
| `audit.json` | 135 | `9cca47d280622194ffdced912f4e3170ed7611dfe145b2148e32696be98cef50` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/9c/9cca47d280622194ffdced912f4e3170ed7611dfe145b2148e32696be98cef50` |

The frozen output digest matches pre-log-recovery commit `7166002c4e`. The independent `audit.json` reports 256 development, 64 frozen and 64 final rows, 320 matrix rows checked, six final witnesses and 128 independently verified rho logs. This is not a PCC signed verdict. [pcc:unverified]
