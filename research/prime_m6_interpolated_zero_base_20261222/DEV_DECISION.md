# Frozen development decision

Decision time (UTC): 2026-12-22T19:16:50.141856+00:00
Source SHA-256: f1b8866ceaa69b1b3b253ea1a60f9c69706747429df751fcd4f9370b00f3f064
Development output SHA-256: 0cc36236b059b0907ee9bde24625b7197707121ca1001c71dbc1f1fe16085e45

| p | r | N | S/r exact | hits / 1024 | distinct hits | base + triple setup Fp ops | mean direct query Fp ops | favorable setup + query/p_rel | sqrt(r) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8009 | 8081 | 5 | 209/8081 | 27 | 0 | 9719 | 377.17 | 24302.11 | 89.89 |
| 32003 | 31963 | 6 | 462/31963 | 16 | 0 | 9299 | 609.14 | 51441.57 | 178.78 |
| 128021 | 127747 | 8 | 1715/127747 | 20 | 1 | 20619 | 1301.68 | 117578.94 | 357.42 |

The frozen pre-solver gate fails on all development rungs even for one relation and omitting source-generation, matching, sparse linear algebra, target descent and verification from the favorable cost floor. The actual cold boundary is higher. Stop full solver plumbing; run the fixed holdout without source changes, then cold same-Q log controls and independent replay. The one all-ones divisor relation gives rank one. Any apparent complement speed at N<=12 is toy-only: for N>12 a six-sum difference has support at most 12 and cannot be a nonzero multiple of the N-supported relation vector. [pcc:unverified]
