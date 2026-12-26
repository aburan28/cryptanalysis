# GCS raw evidence

Each object was uploaded under its SHA-256 key, downloaded into a fresh local path, and compared byte-for-byte with the source. No raw benchmark JSON is committed. [pcc:unverified]

| Record | SHA-256 | GCS object |
| --- | --- | --- |
| Development micro | `2c2cac86872b38878cb227997ccf1aafeef16f14f3a76e9c42aef4da0a46a32a` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/2c/2c2cac86872b38878cb227997ccf1aafeef16f14f3a76e9c42aef4da0a46a32a` |
| Final micro | `27437e8ef5b8552e2b61e5f14a75090de4118f00c5e97db63477d051e1fc4cea` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/27/27437e8ef5b8552e2b61e5f14a75090de4118f00c5e97db63477d051e1fc4cea` |
| Final same-target rho | `129ddb0353fb81d0ca965b59f92d9cd54d639c5a9dc5352fafd39eaf5a6deab6` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/12/129ddb0353fb81d0ca965b59f92d9cd54d639c5a9dc5352fafd39eaf5a6deab6` |
| Independent audit | `ab4576a0f4c54ada3262941190c5b03f088c28743ae1dcbac329a9f13b3fbc82` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/ab/ab4576a0f4c54ada3262941190c5b03f088c28743ae1dcbac329a9f13b3fbc82` |

Replay with `sage -python research/prime_slope_pencil_20261225/choose_curves.py`, then `python3 research/prime_slope_pencil_20261225/micro.py --stage final --output <path>`, `controls.py --micro <final-json> --output <rho-json>`, and `audit.py --dev <dev-json> --final <final-json> --rho <rho-json>`. Source freeze commit: `7f38e883f3`; curve panel commit: `98c08618b0`. [pcc:unverified]
