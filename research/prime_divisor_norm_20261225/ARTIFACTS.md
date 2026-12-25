# GCS raw evidence

Each raw object was uploaded under its SHA-256 key, downloaded into a fresh local path, and compared byte-for-byte with its source. The final micro run also replayed byte-identically. Raw JSON is not committed. [pcc:unverified]

| Record | SHA-256 | GCS object |
| --- | --- | --- |
| Development micro | `9b149feff4ef69bfab2efddb48b6f3b78d544abb8ca728ef42b78f915a90397d` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/9b/9b149feff4ef69bfab2efddb48b6f3b78d544abb8ca728ef42b78f915a90397d` |
| Final micro | `d3a53b24059d6db9b797713d0a2e51c446df7181de9da5000b689737cac6f838` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/d3/d3a53b24059d6db9b797713d0a2e51c446df7181de9da5000b689737cac6f838` |
| Final same-target rho | `79a876e8cd6d0275e4b1a599e46456b15650a4d9bb12e83ff9201a5e71f9e10a` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/79/79a876e8cd6d0275e4b1a599e46456b15650a4d9bb12e83ff9201a5e71f9e10a` |
| Independent audit | `721fdd24217ad0799370b97bb34a4c7e01de6e24940e2eb53632835cfa81f712` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/72/721fdd24217ad0799370b97bb34a4c7e01de6e24940e2eb53632835cfa81f712` |

Replay with `sage -python research/prime_divisor_norm_20261225/choose_curves.py`, then `python3 research/prime_divisor_norm_20261225/micro.py --stage dev --output <dev-json>` and `--stage final --output <final-json>`, `controls.py --micro <final-json> --output <rho-json>`, and `audit.py --dev <dev-json> --final <final-json> --rho <rho-json>`. Frozen source commit `0d0f63342c`, FactorDB composite-record correction `c0e7ad44ed`, and curve-panel commit `1f447fcdf9` precede relation outcomes. [pcc:unverified]
