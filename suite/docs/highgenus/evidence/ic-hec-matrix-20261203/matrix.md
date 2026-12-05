| sweep: command | exit | wall s | cells | verified | skipped | failed |
|:--|--:|--:|--:|--:|--:|--:|
| hyperelliptic: `sweep --models hyperelliptic --genera 2..32` | 0 | 162.3 | 31 | 31 | 0 | 0 |
| hyperelliptic-rho: `sweep --models hyperelliptic --genera 2..12 --rho` | 0 | 19.1 | 11 | 11 | 0 | 0 |
| quartics-rho: `sweep --models picard,quartic-y4,plane-quartic,c34 --genera 3 --rho` | 0 | 8.2 | 4 | 4 | 0 | 0 |
| trigonal-2-12: `sweep --models trigonal --genera 2..12` | 0 | 193.3 | 11 | 11 | 0 | 0 |
| super-m3-2-20: `sweep --models superelliptic --m 3 --genera 2..20` | 0 | 495.9 | 19 | 12 | 7 | 0 |
| trigonal-13-22: `sweep --models trigonal --genera 13..22` | 0 | 837.8 | 10 | 10 | 0 | 0 |
| super-m4-2-29: `sweep --models superelliptic --m 4 --genera 2..29` | 0 | 1614.3 | 28 | 9 | 19 | 0 |
| trigonal-23-27: `sweep --models trigonal --genera 23..27` | 0 | 1374.5 | 5 | 5 | 0 | 0 |
| super-m4-30-32: `sweep --models superelliptic --m 4 --genera 30..32` | 0 | 2809.8 | 3 | 1 | 2 | 0 |
| super-default-2-20: `sweep --models superelliptic --genera 2..20` | 0 | 1516.1 | 19 | 19 | 0 | 0 |
| trigonal-28-32: `sweep --models trigonal --genera 28..32` | 0 | 4459.7 | 5 | 5 | 0 | 0 |
| three-point: `sweep --models three-point --genera 3,5` | 0 | 203.2 | 2 | 1 | 1 | 0 |
| super-m3-21-32: `sweep --models superelliptic --m 3 --genera 21..32 --max-seconds 600` | 0 | 1727.8 | 12 | 5 | 7 | 0 |
| super-default-29-32: `sweep --models superelliptic --genera 29..32 --max-seconds 600` | 0 | 16.7 | 4 | 1 | 3 | 0 |
| super-default-21-28: `sweep --models superelliptic --genera 21..28 --max-seconds 600` | 124 | 3000.0 | 7 | 7 | 0 | 0 |

Skipped cells:

- super-m3-2-20 genus 2: usage: need m, n >= 2 with gcd(m, n) = 1 (m=3, n=3)
- super-m3-2-20 genus 5: usage: need m, n >= 2 with gcd(m, n) = 1 (m=3, n=6)
- super-m3-2-20 genus 8: usage: need m, n >= 2 with gcd(m, n) = 1 (m=3, n=9)
- super-m3-2-20 genus 11: usage: need m, n >= 2 with gcd(m, n) = 1 (m=3, n=12)
- super-m3-2-20 genus 14: usage: need m, n >= 2 with gcd(m, n) = 1 (m=3, n=15)
- super-m3-2-20 genus 17: usage: need m, n >= 2 with gcd(m, n) = 1 (m=3, n=18)
- super-m3-2-20 genus 20: usage: need m, n >= 2 with gcd(m, n) = 1 (m=3, n=21)
- super-m4-2-29 genus 2: usage: no n gives genus 2 with m = 4
- super-m4-2-29 genus 4: usage: no n gives genus 4 with m = 4
- super-m4-2-29 genus 5: usage: no n gives genus 5 with m = 4
- super-m4-2-29 genus 7: usage: no n gives genus 7 with m = 4
- super-m4-2-29 genus 8: usage: no n gives genus 8 with m = 4
- super-m4-2-29 genus 10: usage: no n gives genus 10 with m = 4
- super-m4-2-29 genus 11: usage: no n gives genus 11 with m = 4
- super-m4-2-29 genus 13: usage: no n gives genus 13 with m = 4
- super-m4-2-29 genus 14: usage: no n gives genus 14 with m = 4
- super-m4-2-29 genus 16: usage: no n gives genus 16 with m = 4
- super-m4-2-29 genus 17: usage: no n gives genus 17 with m = 4
- super-m4-2-29 genus 19: usage: no n gives genus 19 with m = 4
- super-m4-2-29 genus 20: usage: no n gives genus 20 with m = 4
- super-m4-2-29 genus 22: usage: no n gives genus 22 with m = 4
- super-m4-2-29 genus 23: usage: no n gives genus 23 with m = 4
- super-m4-2-29 genus 25: usage: no n gives genus 25 with m = 4
- super-m4-2-29 genus 26: usage: no n gives genus 26 with m = 4
- super-m4-2-29 genus 28: usage: no n gives genus 28 with m = 4
- super-m4-2-29 genus 29: usage: no n gives genus 29 with m = 4
- super-m4-30-32 genus 31: usage: no n gives genus 31 with m = 4
- super-m4-30-32 genus 32: usage: no n gives genus 32 with m = 4
- three-point genus 3: refused: index calculus over F_2676997 (q of 22 bits), genus 3: the smallest factor base (B = 1) has about 2^21.4 places (cap 12000) and needs about 2^23.7 relation trials; Pollard rho on the planted N of 17 bits needs about 2^8.6 group operations (ic hec rho); give a smaller field, or --bound with --force
- super-m3-21-32 genus 23: usage: need m, n >= 2 with gcd(m, n) = 1 (m=3, n=24)
- super-m3-21-32 genus 26: usage: need m, n >= 2 with gcd(m, n) = 1 (m=3, n=27)
- super-m3-21-32 genus 28: refused: index calculus at the automatic bound B = 5 (816 places, lines relations, with the order phase of the relation lattice) is predicted to take 11.0 min: 1.408e5 group operations at 4452.9 us each (c_J = 1257460 products, measured) and 4.376e9 field products in smoothness tests; the limit is 10.0 min (--max-seconds); pass --force or a larger --max-seconds to run anyway
- super-m3-21-32 genus 29: usage: need m, n >= 2 with gcd(m, n) = 1 (m=3, n=30)
- super-m3-21-32 genus 30: refused: index calculus at the automatic bound B = 5 (837 places, lines then walk relations, with the order phase of the relation lattice) is predicted to take 15.1 min: 1.760e5 group operations at 4963.8 us each (c_J = 1477047 products, measured) and 3.803e9 field products in smoothness tests; the limit is 10.0 min (--max-seconds); pass --force or a larger --max-seconds to run anyway
- super-m3-21-32 genus 31: refused: index calculus at the automatic bound B = 5 (799 places, lines relations, with the order phase of the relation lattice) is predicted to take 21.6 min: 2.312e5 group operations at 5414.8 us each (c_J = 1566337 products, measured) and 7.124e9 field products in smoothness tests; the limit is 10.0 min (--max-seconds); pass --force or a larger --max-seconds to run anyway
- super-m3-21-32 genus 32: usage: need m, n >= 2 with gcd(m, n) = 1 (m=3, n=33)
- super-default-29-32 genus 30: refused: index calculus at the automatic bound B = 5 (837 places, lines then walk relations, with the order phase of the relation lattice) is predicted to take 18.0 min: 1.760e5 group operations at 5926.6 us each (c_J = 1477047 products, measured) and 3.803e9 field products in smoothness tests; the limit is 10.0 min (--max-seconds); pass --force or a larger --max-seconds to run anyway
- super-default-29-32 genus 31: refused: index calculus at the automatic bound B = 5 (799 places, lines relations, with the order phase of the relation lattice) is predicted to take 22.5 min: 2.312e5 group operations at 5663.7 us each (c_J = 1566337 products, measured) and 7.124e9 field products in smoothness tests; the limit is 10.0 min (--max-seconds); pass --force or a larger --max-seconds to run anyway
- super-default-29-32 genus 32: refused: index calculus at the automatic bound B = 7 (525 places, lines relations, with the order phase of the relation lattice) is predicted to take 43.3 min: 1.594e5 group operations at 16152.2 us each (c_J = 5885423 products, measured) and 8.410e9 field products in smoothness tests; the limit is 10.0 min (--max-seconds); pass --force or a larger --max-seconds to run anyway

Every cell (wall `s` is the cell's; `run` is `seconds_total`; `prep` is `seconds_prepare`; `drawn` is the refused draws; `before` is the same cell on the binary before item 31, where it ran; `previous` is the same cell in the earlier matrix, `ref` meaning it was refused there; `†` marks a superelliptic `n = 2` cell on the hyperelliptic engine):

| sweep | g | m | p | seed | N bits | status | s | run | prep | drawn | before s | previous s |
|:--|--:|--:|--:|--:|--:|:--|--:|--:|--:|--:|--:|--:|
| hyperelliptic | 2 | 2 | 641 | 1 | 19 | verified | 0.4 | 0.1 | 0.3 | 0 | 0.2 | 0.2 |
| hyperelliptic | 3 | 2 | 281 | 1 | 17 | verified | 0.3 | 0.1 | 0.3 | 0 | 0.2 | 0.1 |
| hyperelliptic | 4 | 2 | 127 | 1 | 19 | verified | 0.2 | 0.1 | 0.1 | 0 | 0.1 | 0.1 |
| hyperelliptic | 5 | 2 | 23 | 1 | 18 | verified | 0.2 | 0.2 | 0.0 | 0 | 0.1 | 0.1 |
| hyperelliptic | 6 | 2 | 53 | 1 | 18 | verified | 0.2 | 0.2 | 0.0 | 0 | 0.2 | 0.1 |
| hyperelliptic | 7 | 2 | 31 | 1 | 20 | verified | 0.4 | 0.4 | 0.0 | 0 | 0.2 | 0.2 |
| hyperelliptic | 8 | 2 | 103 | 1 | 34 | verified | 11.4 | 11.4 | 0.0 | 0 | 5.5 | 6.0 |
| hyperelliptic | 9 | 2 | 5 | 3 | 17 | verified | 0.4 | 0.2 | 0.0 | 2 | 2.1 | 0.2 |
| hyperelliptic | 10 | 2 | 5 | 2 | 18 | verified | 0.4 | 0.2 | 0.0 | 1 | 2.6 | 0.2 |
| hyperelliptic | 11 | 2 | 5 | 2 | 18 | verified | 0.6 | 0.4 | 0.0 | 1 | 10.1 | 0.3 |
| hyperelliptic | 12 | 2 | 5 | 1 | 26 | verified | 1.5 | 1.5 | 0.0 | 0 | 0.2 | 0.3 |
| hyperelliptic | 13 | 2 | 3 | 2 | 13 | verified | 1.7 | 0.3 | 0.0 | 6 | 28.1 | 1.0 |
| hyperelliptic | 14 | 2 | 3 | 3 | 18 | verified | 0.5 | 0.2 | 0.0 | 2 | 0.5 | 0.5 |
| hyperelliptic | 15 | 2 | 3 | 1 | 19 | verified | 0.3 | 0.3 | 0.0 | 0 | 0.3 | 0.3 |
| hyperelliptic | 16 | 2 | 3 | 2 | 18 | verified | 0.7 | 0.4 | 0.0 | 1 | 0.4 | 0.5 |
| hyperelliptic | 17 | 2 | 3 | 1 | 18 | verified | 0.4 | 0.4 | 0.0 | 0 | 0.3 | 0.3 |
| hyperelliptic | 18 | 2 | 3 | 4 | 26 | verified | 3.0 | 0.8 | 0.0 | 3 | 1.6 | 1.6 |
| hyperelliptic | 19 | 2 | 3 | 1 | 17 | verified | 0.8 | 0.8 | 0.0 | 0 | 0.5 | 0.5 |
| hyperelliptic | 20 | 2 | 3 | 3 | 21 | verified | 2.9 | 1.2 | 0.0 | 2 | 1.5 | 1.6 |
| hyperelliptic | 21 | 2 | 3 | 2 | 18 | verified | 2.4 | 1.2 | 0.0 | 1 | 1.4 | 1.5 |
| hyperelliptic | 22 | 2 | 3 | 1 | 27 | verified | 1.9 | 1.9 | 0.0 | 0 | 1.3 | 1.4 |
| hyperelliptic | 23 | 2 | 3 | 1 | 26 | verified | 1.4 | 1.4 | 0.0 | 0 | 1.0 | 1.1 |
| hyperelliptic | 24 | 2 | 3 | 1 | 16 | verified | 2.9 | 2.9 | 0.0 | 0 | 1.6 | 1.7 |
| hyperelliptic | 25 | 2 | 3 | 1 | 25 | verified | 4.0 | 4.0 | 0.0 | 0 | 2.2 | 2.5 |
| hyperelliptic | 26 | 2 | 3 | 1 | 23 | verified | 2.9 | 2.9 | 0.0 | 0 | 1.6 | 1.7 |
| hyperelliptic | 27 | 2 | 3 | 2 | 23 | verified | 15.3 | 12.1 | 0.0 | 1 | 6.0 | 6.5 |
| hyperelliptic | 28 | 2 | 3 | 1 | 25 | verified | 12.7 | 12.7 | 0.0 | 0 | 7.5 | 7.6 |
| hyperelliptic | 29 | 2 | 3 | 1 | 18 | verified | 9.0 | 9.0 | 0.0 | 0 | 7.3 | 7.8 |
| hyperelliptic | 30 | 2 | 3 | 1 | 43 | verified | 15.2 | 15.2 | 0.0 | 0 | 10.5 | 11.0 |
| hyperelliptic | 31 | 2 | 3 | 1 | 21 | verified | 18.4 | 18.4 | 0.0 | 0 | 10.5 | 10.8 |
| hyperelliptic | 32 | 2 | 3 | 1 | 42 | verified | 49.4 | 49.4 | 0.0 | 0 | 32.0 | 30.9 |
| hyperelliptic-rho | 2 | 2 | 641 | 1 | 19 | verified | 0.5 | 0.1 | 0.4 | 0 | 0.2 | 0.2 |
| hyperelliptic-rho | 3 | 2 | 281 | 1 | 17 | verified | 0.4 | 0.1 | 0.3 | 0 | 0.2 | 0.3 |
| hyperelliptic-rho | 4 | 2 | 127 | 1 | 19 | verified | 0.2 | 0.1 | 0.1 | 0 | 0.2 | 0.1 |
| hyperelliptic-rho | 5 | 2 | 23 | 1 | 18 | verified | 0.3 | 0.2 | 0.0 | 0 | 0.1 | 0.1 |
| hyperelliptic-rho | 6 | 2 | 53 | 1 | 18 | verified | 0.3 | 0.3 | 0.0 | 0 | 0.2 | 0.2 |
| hyperelliptic-rho | 7 | 2 | 31 | 1 | 20 | verified | 0.6 | 0.4 | 0.1 | 0 | 0.4 | 0.3 |
| hyperelliptic-rho | 8 | 2 | 103 | 1 | 34 | verified | 13.7 | 13.6 | 0.2 | 0 | 7.2 | 8.2 |
| hyperelliptic-rho | 9 | 2 | 5 | 3 | 17 | verified | 0.3 | 0.1 | 0.0 | 2 | 2.1 | 0.3 |
| hyperelliptic-rho | 10 | 2 | 5 | 2 | 18 | verified | 0.3 | 0.3 | 0.0 | 1 | 2.8 | 0.3 |
| hyperelliptic-rho | 11 | 2 | 5 | 2 | 18 | verified | 0.7 | 0.5 | 0.0 | 1 | 9.8 | 0.3 |
| hyperelliptic-rho | 12 | 2 | 5 | 1 | 26 | verified | 1.5 | 1.5 | 0.0 | 0 | 0.6 | 0.5 |
| quartics-rho | 3 | 3 | 313 | 1 | 17 | verified | 1.7 | 1.3 | 0.4 | 0 | 0.9 | 0.9 |
| quartics-rho | 3 | 4 | 313 | 1 | 17 | verified | 2.4 | 2.2 | 0.2 | 0 | 1.4 | 1.8 |
| quartics-rho | 3 | 4 | 103 | 1 | 18 | verified | 1.3 | 0.9 | 0.5 | 0 | 0.5 | 1.0 |
| quartics-rho | 3 | 3 | 103 | 1 | 16 | verified | 2.5 | 0.8 | 1.7 | 0 | 2.0 | 1.3 |
| trigonal-2-12 | 2 | 3 | 1031 | 1 | 17 | verified | 9.0 | 2.7 | 6.3 | 0 | 7.4 | 5.8 |
| trigonal-2-12 | 3 | 3 | 103 | 1 | 16 | verified | 4.1 | 1.0 | 3.1 | 0 | 13.8 | 2.6 |
| trigonal-2-12 | 4 | 3 | 37 | 6 | 16 | verified | 25.8 | 2.2 | 3.0 | 5 | 16.9 | 17.0 |
| trigonal-2-12 | 5 | 3 | 17 | 5 | 14 | verified | 37.9 | 3.7 | 1.7 | 6 | 22.5 | 21.5 |
| trigonal-2-12 | 6 | 3 | 11 | 4 | 16 | verified | 20.3 | 3.8 | 2.1 | 3 | 13.7 | 11.8 |
| trigonal-2-12 | 7 | 3 | 11 | 1 | 16 | verified | 4.8 | 4.8 | 0.0 | 0 | 10.3 | 2.9 |
| trigonal-2-12 | 8 | 3 | 7 | 4 | 16 | verified | 24.3 | 7.2 | 0.0 | 3 | 43.6 | 12.6 |
| trigonal-2-12 | 9 | 3 | 5 | 5 | 16 | verified | 16.7 | 4.4 | 0.0 | 4 | 70.5 | 11.7 |
| trigonal-2-12 | 10 | 3 | 5 | 1 | 15 | verified | 25.6 | 5.6 | 0.0 | 6 | 318.7 | 20.0 |
| trigonal-2-12 | 11 | 3 | 5 | 2 | 17 | verified | 11.2 | 7.2 | 0.0 | 1 | 468.1 | 10.3 |
| trigonal-2-12 | 12 | 3 | 5 | 1 | 20 | verified | 13.4 | 13.4 | 0.0 | 0 | 12.5 | 11.7 |
| super-m3-2-20 | 2 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m3-2-20 | 3 | 3 | 313 | 1 | 17 | verified | 0.8 | 0.6 | 0.2 | 0 |  | 0.7 |
| super-m3-2-20 | 4 | 3 | 61 | 1 | 18 | verified | 5.4 | 5.4 | 0.1 | 0 |  | 3.4 |
| super-m3-2-20 | 5 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m3-2-20 | 6 | 3 | 43 | 1 | 28 | verified | 3.4 | 3.3 | 0.1 | 0 |  | 2.0 |
| super-m3-2-20 | 7 | 3 | 73 | 1 | 21 | verified | 5.8 | 5.7 | 0.1 | 0 |  | 4.3 |
| super-m3-2-20 | 8 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m3-2-20 | 9 | 3 | 5 | 5 | 14 | verified | 22.6 | 5.8 | 0.0 | 6 |  | 13.2 |
| super-m3-2-20 | 10 | 3 | 5 | 6 | 18 | verified | 32.8 | 10.8 | 0.0 | 5 |  | 20.2 |
| super-m3-2-20 | 11 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m3-2-20 | 12 | 3 | 5 | 1 | 17 | verified | 13.3 | 13.3 | 0.0 | 0 |  | 11.3 |
| super-m3-2-20 | 13 | 3 | 5 | 2 | 16 | verified | 42.8 | 22.7 | 0.0 | 1 |  | 25.3 |
| super-m3-2-20 | 14 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m3-2-20 | 15 | 3 | 5 | 1 | 25 | verified | 26.2 | 26.2 | 0.0 | 0 |  | 17.4 |
| super-m3-2-20 | 16 | 3 | 5 | 1 | 37 | verified | 59.1 | 59.1 | 0.0 | 0 |  | 36.6 |
| super-m3-2-20 | 17 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m3-2-20 | 18 | 3 | 5 | 1 | 16 | verified | 182.2 | 182.2 | 0.0 | 0 |  | 134.6 |
| super-m3-2-20 | 19 | 3 | 5 | 1 | 32 | verified | 101.4 | 101.4 | 0.0 | 0 |  | 90.8 |
| super-m3-2-20 | 20 |  |  |  |  | skipped |  |  |  |  |  |  |
| trigonal-13-22 | 13 | 3 | 5 | 2 | 18 | verified | 30.2 | 13.6 | 0.0 | 1 |  | 25.4 |
| trigonal-13-22 | 14 | 3 | 5 | 1 | 23 | verified | 17.3 | 17.3 | 0.0 | 0 |  | 18.0 |
| trigonal-13-22 | 15 | 3 | 5 | 2 | 21 | verified | 51.7 | 26.1 | 0.0 | 1 |  | 47.1 |
| trigonal-13-22 | 16 | 3 | 5 | 1 | 22 | verified | 34.3 | 34.3 | 0.0 | 0 |  | 31.1 |
| trigonal-13-22 | 17 | 3 | 5 | 1 | 22 | verified | 41.9 | 41.9 | 0.0 | 0 |  | 37.1 |
| trigonal-13-22 | 18 | 3 | 5 | 1 | 29 | verified | 39.0 | 39.0 | 0.0 | 0 |  | 34.3 |
| trigonal-13-22 | 19 | 3 | 5 | 1 | 18 | verified | 40.5 | 40.5 | 0.0 | 0 |  | 36.2 |
| trigonal-13-22 | 20 | 3 | 5 | 1 | 23 | verified | 46.0 | 46.0 | 0.0 | 0 |  | 43.6 |
| trigonal-13-22 | 21 | 3 | 5 | 1 | 24 | verified | 163.8 | 163.8 | 0.0 | 0 |  | 136.9 |
| trigonal-13-22 | 22 | 3 | 5 | 2 | 27 | verified | 373.1 | 187.7 | 0.0 | 1 |  | 315.3 |
| super-m4-2-29 | 2 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m4-2-29 | 3 | 4 | 313 | 1 | 17 | verified | 2.1 | 1.6 | 0.4 | 0 |  | 1.2 |
| super-m4-2-29 | 4 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m4-2-29 | 5 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m4-2-29 | 6 | 4 | 61 | 1 | 19 | verified | 22.8 | 22.7 | 0.1 | 0 |  | 13.8 |
| super-m4-2-29 | 7 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m4-2-29 | 8 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m4-2-29 | 9 | 4 | 5 | 4 | 12 | verified | 46.2 | 9.9 | 0.0 | 6 |  | 28.0 |
| super-m4-2-29 | 10 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m4-2-29 | 11 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m4-2-29 | 12 | 4 | 5 | 1 | 16 | verified | 21.9 | 21.9 | 0.0 | 0 |  | 17.2 |
| super-m4-2-29 | 13 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m4-2-29 | 14 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m4-2-29 | 15 | 4 | 3 | 5 | 11 | verified | 136.4 | 28.5 | 0.0 | 6 |  | 87.6 |
| super-m4-2-29 | 16 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m4-2-29 | 17 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m4-2-29 | 18 | 4 | 3 | 5 | 12 | verified | 203.0 | 46.9 | 0.0 | 6 |  | 159.1 |
| super-m4-2-29 | 19 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m4-2-29 | 20 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m4-2-29 | 21 | 4 | 3 | 1 | 16 | verified | 44.7 | 44.7 | 0.0 | 0 |  | 37.4 |
| super-m4-2-29 | 22 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m4-2-29 | 23 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m4-2-29 | 24 | 4 | 3 | 1 | 19 | verified | 199.4 | 199.4 | 0.0 | 0 |  | 178.7 |
| super-m4-2-29 | 25 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m4-2-29 | 26 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m4-2-29 | 27 | 4 | 3 | 2 | 19 | verified | 937.3 | 451.5 | 0.0 | 1 |  | 862.9 |
| super-m4-2-29 | 28 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m4-2-29 | 29 |  |  |  |  | skipped |  |  |  |  |  |  |
| trigonal-23-27 | 23 | 3 | 5 | 1 | 37 | verified | 206.3 | 206.3 | 0.0 | 0 |  | 334.7 |
| trigonal-23-27 | 24 | 3 | 5 | 1 | 43 | verified | 300.9 | 300.9 | 0.0 | 0 |  | 577.4 |
| trigonal-23-27 | 25 | 3 | 5 | 1 | 20 | verified | 258.2 | 258.2 | 0.0 | 0 |  | 229.5 |
| trigonal-23-27 | 26 | 3 | 5 | 1 | 38 | verified | 276.6 | 276.6 | 0.0 | 0 |  | 248.6 |
| trigonal-23-27 | 27 | 3 | 5 | 1 | 22 | verified | 332.4 | 332.4 | 0.0 | 0 |  | 296.1 |
| super-m4-30-32 | 30 | 4 | 3 | 2 | 18 | verified | 2809.7 | 1048.6 | 0.0 | 1 |  |  |
| super-m4-30-32 | 31 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m4-30-32 | 32 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-default-2-20 | 2 | 5 | 641 | 1 | 19 | verified † | 0.2 | 0.0 | 0.1 | 0 |  | 0.1 |
| super-default-2-20 | 3 | 3 | 313 | 1 | 17 | verified | 0.8 | 0.6 | 0.2 | 0 |  | 0.7 |
| super-default-2-20 | 4 | 3 | 61 | 1 | 18 | verified | 3.4 | 3.3 | 0.1 | 0 |  | 3.3 |
| super-default-2-20 | 5 | 11 | 23 | 1 | 24 | verified † | 0.0 | 0.0 | 0.0 | 0 |  | 0.1 |
| super-default-2-20 | 6 | 3 | 43 | 1 | 28 | verified | 2.0 | 1.9 | 0.1 | 0 |  | 2.2 |
| super-default-2-20 | 7 | 3 | 73 | 1 | 21 | verified | 4.8 | 4.7 | 0.1 | 0 |  | 4.2 |
| super-default-2-20 | 8 | 17 | 239 | 1 | 27 | verified † | 763.1 | 763.0 | 0.1 | 0 |  | 679.3 |
| super-default-2-20 | 9 | 3 | 5 | 5 | 14 | verified | 15.1 | 3.8 | 0.0 | 6 |  | 12.8 |
| super-default-2-20 | 10 | 3 | 5 | 6 | 18 | verified | 18.9 | 6.6 | 0.0 | 5 |  | 17.8 |
| super-default-2-20 | 11 | 23 | 5 | 1 | 13 | verified † | 1.1 | 0.2 | 0.0 | 6 |  | 1.0 |
| super-default-2-20 | 12 | 3 | 5 | 1 | 17 | verified | 10.5 | 10.5 | 0.0 | 0 |  | 10.1 |
| super-default-2-20 | 13 | 3 | 5 | 2 | 16 | verified | 28.4 | 14.2 | 0.0 | 1 |  | 24.2 |
| super-default-2-20 | 14 | 5 | 3 | 4 | 12 | verified | 87.2 | 22.8 | 0.0 | 6 |  | 79.1 |
| super-default-2-20 | 15 | 3 | 5 | 1 | 25 | verified | 18.4 | 18.4 | 0.0 | 0 |  | 16.1 |
| super-default-2-20 | 16 | 3 | 5 | 1 | 37 | verified | 36.0 | 36.0 | 0.0 | 0 |  | 30.9 |
| super-default-2-20 | 17 | 35 | 3 | 1 | 9 | verified † | 1.7 | 0.3 | 0.0 | 6 |  | 1.4 |
| super-default-2-20 | 18 | 3 | 5 | 1 | 16 | verified | 148.2 | 148.2 | 0.0 | 0 |  | 132.6 |
| super-default-2-20 | 19 | 3 | 5 | 1 | 32 | verified | 102.4 | 102.4 | 0.0 | 0 |  | 95.0 |
| super-default-2-20 | 20 | 5 | 3 | 4 | 16 | verified | 273.6 | 91.7 | 0.0 | 3 |  | 249.0 |
| trigonal-28-32 | 28 | 3 | 5 | 1 | 61 | verified | 411.7 | 411.7 | 0.0 | 0 |  | 361.1 |
| trigonal-28-32 | 29 | 3 | 5 | 1 | 26 | verified | 907.5 | 907.5 | 0.0 | 0 |  | 490.4 |
| trigonal-28-32 | 30 | 3 | 5 | 1 | 31 | verified | 876.9 | 876.9 | 0.0 | 0 |  | ref |
| trigonal-28-32 | 31 | 3 | 5 | 1 | 54 | verified | 932.0 | 932.0 | 0.0 | 0 |  | 1005.6 |
| trigonal-28-32 | 32 | 3 | 5 | 1 | 37 | verified | 1331.5 | 1331.5 | 0.0 | 0 |  |  |
| three-point | 3 |  |  |  |  | skipped |  |  |  |  |  |  |
| three-point | 5 | 11 | 89 | 1 | 18 | verified | 201.3 | 200.3 | 1.0 | 0 |  |  |
| super-m3-21-32 | 21 | 3 | 5 | 1 | 36 | verified | 193.9 | 193.9 | 0.0 | 0 |  | 506.2 |
| super-m3-21-32 | 22 | 3 | 5 | 1 | 24 | verified | 406.3 | 406.3 | 0.0 | 0 |  | 275.0 |
| super-m3-21-32 | 23 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m3-21-32 | 24 | 3 | 5 | 1 | 34 | verified | 234.9 | 234.9 | 0.0 | 0 |  | 199.7 |
| super-m3-21-32 | 25 | 3 | 5 | 1 | 46 | verified | 396.4 | 396.4 | 0.0 | 0 |  | ref |
| super-m3-21-32 | 26 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m3-21-32 | 27 | 3 | 5 | 1 | 30 | verified | 492.4 | 492.4 | 0.0 | 0 |  | 339.6 |
| super-m3-21-32 | 28 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m3-21-32 | 29 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m3-21-32 | 30 |  |  |  |  | skipped |  |  |  |  |  | 896.4 |
| super-m3-21-32 | 31 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-m3-21-32 | 32 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-default-29-32 | 29 | 59 | 3 | 1 | 30 | verified † | 8.0 | 8.0 | 0.0 | 0 |  |  |
| super-default-29-32 | 30 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-default-29-32 | 31 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-default-29-32 | 32 |  |  |  |  | skipped |  |  |  |  |  |  |
| super-default-21-28 | 21 |  | 5 |  | 36 | verified (stderr) | 176.3 |  |  |  |  | 696.1 |
| super-default-21-28 | 22 |  | 5 |  | 24 | verified (stderr) | 384.5 |  |  |  |  | 445.2 |
| super-default-21-28 | 23 |  | 3 |  | 32 | verified (stderr) | 1.5 |  |  |  |  | 2.6 |
| super-default-21-28 | 24 |  | 5 |  | 34 | verified (stderr) | 221.4 |  |  |  |  | 331.1 |
| super-default-21-28 | 25 |  | 5 |  | 46 | verified (stderr) | 373.6 |  |  |  |  |  |
| super-default-21-28 | 26 |  | 3 |  | 23 | verified (stderr) | 533.0 |  |  |  |  |  |
| super-default-21-28 | 27 |  | 5 |  | 30 | verified (stderr) | 470.5 |  |  |  |  |  |
