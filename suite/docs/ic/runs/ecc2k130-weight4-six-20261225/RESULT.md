# Exact weight-four projected-base prefix: 46,111 columns

The [prospective protocol](PROTOCOL.md) reaudited the first 92,302 records of the retained full ECC2K-130 normal-weight-at-most-five census. The runner independently checked the prefix count `1+sum_{k=1}^4 binomial(131,k)/131`, every prefix seed's weight at most four, the following seed's weight five, and both full shard hashes against the committed [batch manifest](../ecc2k130-weight5-census-20261225/batch-00-08.json). The validated full shards occupy 6,948,014 bytes; the prefix record lines occupy 4,900,858 bytes with SHA-256 `15ecead17c4d38c27b8756167116e9ab4b566959f6535aeac5441175999060d4`. The derived [receipt](prefix.json) has SHA-256 `77dd159dd14e17c813e4c08f748631c43ac156ced11ee06525598232beacec7a`; its raw stdout/stderr are retained. [pcc:unverified]

| Exact prefix count | Value |
| --- | ---: |
| Candidate normal-coordinate x-orbits | 92,302 |
| Rational x-orbits | 46,112 |
| Unliftable x-orbits | 46,190 |
| Identity projections | 1 |
| Distinct nonidentity projected Frobenius columns | **46,111** |
| Short projected Frobenius orbits | 0 |
| Signed projected subgroup points | **12,081,082** |

The projected keys have no subfield abscissa, so each signed column has 262 points (131 Frobenius translates and their negatives) on this prime-degree field. The exact average number of ordered six-summand representations across uniformly indexed subgroup targets is `12,081,082^6 / 680564733841876926932320129493409985129 = 4568.415032656...`. It is an average tuple count, **not** an observed ordinary-target yield, a bound on relation-finding time, or proof that every target is covered. The frozen capacity gate (`B^6/N >= 100`, columns at most 100,000, no short orbit) passed. Compared with the full weight-five base's 1,181,807 log columns, the weight-four base would need about 25.63 times fewer independent columns for rank, but no relations have been found for it. [pcc:unverified]

This analysis reused the previously measured census artifacts. Local validation and prefix parsing took **0.295 s wall**, 0.248 s self user CPU, 0.046 s self system CPU and 15,204 KiB peak self RSS. The historical **complete** weight-five source campaign cost 546.910 s shard wall, 2.461 s merge and about 0.958 s orbit audit, plus 133,704,268 output bytes; the committed eight-shard first batch took 122.311 s wall, without isolated per-shard timing. Neither number is a measured fresh cold weight-four setup cost. Any weight-four attack comparison must include a separately measured build/census or conservatively charge the reused source campaign. [pcc:unverified]

Next is a separately frozen exact weight-four six-source Rust control and fresh coordinate-only ordinary panel. This receipt supplies factor-base size and a capacity motivation only. Verified weight-four ordinary relations and independent rank remain zero; there is no matched rho comparison, ECC2K-130 scalar or `p^{o(1)}` oracle. [pcc:unverified]
