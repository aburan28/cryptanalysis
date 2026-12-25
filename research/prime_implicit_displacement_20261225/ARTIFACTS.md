# Raw evidence in GCS

Each object was uploaded under its SHA-256 key, downloaded afresh, and compared byte for byte. The committed source and final freeze are in this directory. [pcc:unverified]

| Raw file | Bytes | SHA-256 | GCS object |
| --- | ---: | --- | --- |
| Development microbench `dev-v2.json` | 17,282 | `44fcc59bee39f142dcf0e3efa871bc89f89bfc215bf5a10a279707bf7f954690` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/44/44fcc59bee39f142dcf0e3efa871bc89f89bfc215bf5a10a279707bf7f954690` |
| Final microbench `final.json` | 17,758 | `f03ea1459df18996cc31d3e1b286807f323a3be3fca1ad8a98ab7e86dff8020e` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/f0/f03ea1459df18996cc31d3e1b286807f323a3be3fca1ad8a98ab7e86dff8020e` |
| Matched rho `rho.json` | 20,566 | `59cdec5547fadf3fbcde4515ccf1bb7308ef7ffae72ca407a3be44e1f34b4f40` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/59/59cdec5547fadf3fbcde4515ccf1bb7308ef7ffae72ca407a3be44e1f34b4f40` |
| Independent replay `audit.json` | 475 | `b319ff359dc8081ed0521be6d3e6717bbcf0ec3ff8e6c1a8bd819d6e16ed0e38` | `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/b3/b319ff359dc8081ed0521be6d3e6717bbcf0ec3ff8e6c1a8bd819d6e16ed0e38` |
