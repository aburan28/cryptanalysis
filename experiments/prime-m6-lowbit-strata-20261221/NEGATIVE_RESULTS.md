# Negative-results ledger: output-bit 3+3 postfilter

2026-12-21 UTC. Mechanism `m6-lowbit-postfilter`, a scoped instance of crypto's L7 lead. The protocol, seeds, pre-repeat amendment, Rust harness and all raw runs are in this directory. These are deterministic toy component observations, all `[pcc:unverified]`.

The first run let the shuffled priority choose the separate infinity bucket. At the middle curve this gave zero hits. The frozen amendment restricts shuffled priority to finite buckets and retains the first run. The corrected run agrees byte for byte with a repeat at each of the six curve/arm rows. The same eight coordinate-only targets were used by the structured and random-base arms on each curve. Every returned first hit was checked by adding its six points to the target, with 8/8 checks in every corrected row. These are group relations, not certified independent logarithm rows `[pcc:unverified]`.

| r | B | Arm | Build M+S | Full unique keys | Top finite stratum keys | Top hits / probes | Shuffled hits / probes |
|---:|---:|---|---:|---:|---:|---:|---:|
| 2621 | 14 | structured | 92,316 | 440 | 124 | 2,279 / 21,952 | 1,792 / 21,952 |
| 2621 | 14 | random null | 99,372 | 521 | 145 | 898 / 21,952 | 724 / 21,952 |
| 33547 | 33 | structured | 1,817,079 | 5,522 | 1,503 | 15,105 / 287,496 | 15,105 / 287,496 |
| 33547 | 33 | random null | 1,871,991 | 5,894 | 1,479 | 12,194 / 287,496 | 12,668 / 287,496 |
| 63647 | 40 | structured | 3,624,000 | 9,810 | 2,504 | 18,548 / 512,000 | 18,361 / 512,000 |
| 63647 | 40 | random null | 3,712,160 | 10,592 | 2,680 | 21,229 / 512,000 | 20,638 / 512,000 |

**Exact failure term for the implemented mechanism.** To know the output-bit stratum of each ordered triple, the harness performs two elliptic-curve additions for every one of B³ triples. With B the least integer satisfying B³≥r, this is at least 2r group additions before any target query. Even an optimal amortized constant-field-operation group-add backend leaves `Omega(r)` cold build work. This exceeds both `r^(1/3+o(1))` and the square-root boundary. The affine counter's `Theta(r log r)` M+S reflects inversion exponentiation and is an upper-cost implementation, so the negative conclusion rests on the group-add count. The actual full map held 440, 5,522 and 9,810 unique keys. Keeping just the top stratum after a streaming count pass would reduce retained keys but still require at least one complete B³ generation pass. This does not exclude a genuinely implicit sublinear stratum generator, which remains the open part of L7 `[pcc:unverified]`.

The top-stratum hit fraction is 0.1038, 0.0525, 0.0362 for the structured base and 0.0409, 0.0424, 0.0415 for the random-base null across increasing r. Eight targets at three sizes give no valid exponent, equivalence, or general-curve inference. Duplicate tuples, cancellation, infinity, and wrong-sign controls are represented or tested; no common certified relation rank, factor-log recovery, target descent, held-out cold logarithm solve, or matched same-target rho is present. No ECDLP performance claim is made `[pcc:unverified]`.

FactorDB API returned P for field primes and group orders with fids `2579/2621`, `33647/33547`, and `63211/63647`, fetched 2026-12-21 UTC. Exact curve point counts in the harness match each pinned order. The group-law exceptional test also uses p=127 (fid 127, P) and group order 106 (fid 106, FF). Every numeric factorization/primality statement here was checked against FactorDB before use and again before this ledger was written.
