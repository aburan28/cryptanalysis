# `ic hec --model plane-quartic`: local development checks, 2026-12-03

Not benchmark records: one 4-core cloud container shared with another
build, no isolation, single runs, timings for orientation only.
`[pcc:unverified]`.

- Source commit `8bbdff8bb` (the reports say `git_dirty: true`: the only
  uncommitted change was `suite/tests/ic_hec.rs`, which is not part of the
  binary); binary BLAKE3 in `BINARY_BLAKE3`.
- Command list: [`run.sh`](run.sh); reports `out/*.json`, stderr
  `out/*.stderr`, exit codes and wall seconds `out/summary.tsv`.

| run | field | order from | relations | N bits | outcome | s |
|:--|:--|:--|:--|--:|:--|--:|
| `fp13-walk` | F_13 | point counts | walk | 8 | IC verified, matches planted | 0.28 |
| `fp31-auto-rho` | F_31 | point counts | walk (auto) | 13 | IC and rho verified | 1.23 |
| `fp47-auto-rho` | F_47 | point counts | walk (auto) | 13 | IC and rho verified | 3.32 |
| `fp103-lattice` | F_103 | relation lattice | lines: 155 split of 393 | 18 | IC verified | 1.05 |
| `fp307-lattice` | F_307 | relation lattice (310 places) | lines: 421 of 804 | 20 | IC verified | 4.33 |
| `f2e5-auto-rho` | F_{2^5} | point counts | walk (auto) | 14 | IC and rho verified | 2.59 |
| `f3e3-walk` | F_{3^3} | point counts | walk (auto) | 9 | IC verified | 3.59 |
| `klein-f23-full` | F_23, Klein quartic | point counts, `#Jac = 2^4·7·109` | Pohlig–Hellman | 13 | IC and rho verified | 0.30 |
| `subfield-2e61-rho` | F_{2^61} | L-polynomial over F_2, lifted | rho on Frobenius classes | 17 | verified | 1.03 |
| `subfield-5e29-rho` | F_{5^29} | over F_5, lifted | rho | 19 | verified | 10.76 |
| `subfield-7e31-rho` | F_{7^31} | over F_7, lifted | rho | 20 | verified | 14.93 |
| `subfield-3e8-refuse` | F_{3^8} | — | — | — | refused (`4 | n`), exit 2 | 0.13 |

Line split rates with residual degree 2: 0.39 (F_103) and 0.52 (F_307),
against a predicted 0.40 at F_103 (the run's own plan).
