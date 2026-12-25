# Target-coupled ECC2K-130 ordinary panel

The [protocol](PROTOCOL.md) was committed at `bc7dd65cd` before the isolated cold example build or any ordinary query. The native Rust mode was committed at `e54b08609`; the same four coordinate-only targets were inherited from the frozen [panel](../ecc2k130-two-arm-ordinary-20261225/panel.json), SHA-256 `1b3fa05ba1d71702c1ff939efa11a84fdb708f3a9125002cc585db63a21cd27a`. Each was attempted once in the declared order under 35 s wall/4 GiB address space and a 100-conflict internal budget. These are producer measurements [pcc:unverified].

The isolated Rust 1.88 release [cold example build](cold-build.receipt.json) passed in 452.280 s wall, 1,211.082 s child user, 55.948 s child system and 3,992,140 KB peak RSS. Binary SHA-256: `869454273ad781be39a474b071b671d74ff5a60812a7aefdfea37896a456c6e2`; 1,445,200 bytes. The initially absent target directory grew to 427,662,264 bytes. The build receipt SHA-256 is `3d6ff925705e5a8a52d2cfeb67ca6baad8fca94d83e2a70396e718e43f3d9026`.

| Target | Result | Wall s | Setup s | Peak KB | Decisions | XOR passes | XOR scans | Target roots | Three-leaf activations |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [blind-0](blind-0.receipt.json) | unknown at 100 conflicts | 9.994 | 3.968 | 812,700 | 3,328 | 108 | 88,751 | 2 | 0 |
| [blind-1](blind-1.receipt.json) | unknown at 100 conflicts | 13.881 | 3.657 | 812,740 | 3,360 | 191 | 998,544 | 2 | 0 |
| [blind-2](blind-2.receipt.json) | unknown at 100 conflicts | 12.349 | 3.544 | 812,684 | 3,264 | 162 | 666,918 | 2 | 0 |
| [blind-3](blind-3.receipt.json) | unknown at 100 conflicts | 9.835 | 3.206 | 812,592 | 3,328 | 108 | 88,745 | 2 | 0 |

Every query built 214,464 variables, 608,528 CNF clauses and 11,836 XOR rows after lowering 4,142 short XORs to 18,230 clauses. Target-root theory activated once per target with two roots and 181/193/191/203 guarded clauses in order. None completed the first three supports; the three-leaf theory never activated. Decision, pass, scan and guard counts differ by target, consistent with target-specific search consequences. This is not an ordinary relation. [pcc:unverified]

The exact normal weight-five seed-support domain has `C(131,5) = 297,602,656` members. Rational lifts, projected point deduplication and signed Frobenius orbit folding were **not enumerated**, so an actual materialized factor-base cardinality is unknown. Each support has at most two rational lifts before projection. The exact source-domain count is not an independent relation column count. [pcc:unverified]

Four query processes used 46.060 s wall, 38.762 s child user and 7.068 s child system. Cold build plus queries used 498.340 s sequential wall, 1,249.844 s child user and 63.016 s child system. Query receipts, results and stderr/stdout total 22,001 bytes; the 427,662,264-byte cold Cargo directory and 1,445,200-byte binary are separately charged. There were no witness replay processes because no query returned a witness. The four query receipt SHA-256s in order are `ad7eec91f0747e2ba9858e6e1cd86944f7234688dfe24770101fa51b9484afd3`, `6366d2bc1fe99993c8b4a24a5ae95fe1205a6282f030b4b520b38b0a06dfc85e`, `cfc76c58edc1e4a41915643aac55ad8e308bbc078f7e587f54a07df7136ad740` and `8d3d4d2af1f5e4bbad638d9de882affb7b437026c7d8ae4f9cb18f8eace8f36e`.

Verified ordinary-target relation yield: **0/4**; independent relation rank: **0**. Compared with the prior batch-32 three-leaf panel, target-root reduces the circuit and reaches its budget in less wall time, but neither candidate produced a relation. The bound does not imply UNSAT or an ECDLP speedup. A matched signed-Frobenius rho comparison is not admitted without a positive relation yield. There is no challenge scalar or `p^{o(1)}` oracle. [pcc:unverified]
