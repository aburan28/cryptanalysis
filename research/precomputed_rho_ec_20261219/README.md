# Precomputed-table rho for ECDLP (distinguished-point time–memory–data tradeoff)

Date: 2026-12-19 · Branch: `opencode/precomputed-rho-20261219` · PR #3092 ·
Class: algorithm implementation + exact toy measurements, `[pcc:unverified]`.
No claim on ECCp-131 (2^65 cold).

## What

The ecdlp.live ECCp-131 page quotes a 2^49 *online* cost that omits the
precomputation; this is the algorithm behind that figure, implemented in the
cryptanalysis suite for elliptic curves.

- `suite/src/cryptanalysis/preprocessing_rho_ec.rs` — the elliptic-curve
  precomputed-table rho:
  - **Offline** (`precompute` / `precompute_curve`): r-adding walk in the
    group of a fixed generator `P` of order `n`. The step multiplier is
    `s_j` for bucket `j = bucket(key(X))`; the walk starts at a random known
    multiple `[a0]P` and stops at a distinguished point (DP, `dp_bits` low
    hash bits zero), storing `DP -> a` with `X = [a]P`. Budgets:
    `max_steps`, `max_entries`, `max_walk_steps` (cycle cap).
  - **Online** (`online` / `online_curve`): walk the same function from the
    target `Q + [c0]P` (first attempt `c0 = 0`), tracking `c`; at a DP look
    its key up. A hit with stored `a` gives `log_P Q = a - c (mod n)`,
    checked against `[log]P == Q`. A miss restarts with a fresh offset. Counters:
    `steps` (group additions), `scalar_muls`, `attempts`, `dp_lookups`,
    `dp_hits`, `verified`.
  - Generic over group closures (`precompute` / `online`) plus EC wrappers
    over `CurveParams` / `Point`. [pcc:unverified]
- `suite/src/cryptanalysis/certicom_dlp/mod.rs`: `precomputed_rho` and
  `precomputed_rho_solve` adapters on `ChallengeGroup` (ECCp-131 / ECC2-131).
- `suite/src/cryptanalysis/certicom_dlp_cli.rs`: `icx solve --method
  precomputed-rho` with `--precompute-dp-bits`, `--precompute-buckets`,
  `--precompute-steps` (uses `--max-table-entries`, `--max-iterations`,
  `--max-restarts`, `--seed`).
- (The existing `preprocessing_rho` module is the `Z_p^*` multiplicative
  version; this is the elliptic-curve module.)

## The tradeoff (why the "online" number leaves out the precomputation)

With `W` precomputation walk steps, DP probability `2^-dp_bits` and table
`T = W / 2^dp_bits` entries, the online walk hits a stored DP in about
`A = n / T` steps, valid while `T` covers the DP space (`A < sqrt(n)`). The
factor over cold rho (`~sqrt(πn/4)`) is `W / sqrt(n)`; nothing is gained
below `W ≈ sqrt(n)`. [pcc:unverified]

For ECCp-131 (`log2 n ≈ 131`, `sqrt(n) ≈ 2^65.5`):

| precompute W | online per key | table T | factor |
|---:|---:|---:|---:|
| 2^60 | 2^65.5 (no gain) | — | none |
| 2^70 | 2^61 | 2^9 | 16× |
| 2^80 | 2^51 | 2^29 | 2^14.5 |
| 2^82 | 2^49 | 2^33 (~200 GB) | 2^16.5 |

## Toy measurements (exact, deterministic seeds)

- `y² = x³ + 2` over `F_211` (`#E = 199` prime): `dp_bits=3`, `buckets=16`,
  8-entry table (5000-step budget); the online walk recovers all 7 planted
  logs `x ∈ {1,2,3,17,42,100,198}` with `[x]P == Q` verification, in walk
  steps far below the 200,000-step cap.
- `y² = x³ + 3x + 6` over `F_10007` (`#E = 10039` prime): `dp_bits=4`,
  `buckets=32`, 30,000-step budget, 200-entry table; all 7 planted logs
  `x ∈ {1,7,99,1234,5000,10000,10038}` recovered and checked.
- Guard tests: empty table refused; a table entry with the right DP key but
  a wrong scalar is rejected by the `[log]P == Q` check (never returned).
- Determinism: `WalkParams::step_multipliers` and the bucket/DP predicates
  are pure functions of `(seed, order)`; precomputation and online walks use
  the same function, which is what makes trails meet.

Run:

```sh
cd suite && cargo test --release --lib preprocessing_rho_ec
```

## Notes / limits

- A walk that falls into a DP-free cycle is cut at `max_walk_steps` and
  counted (`capped_walks`); on the small curves this happens (cycle length
  ~ sqrt(n)), so budgets must allow for it. The implementation does not
  currently use the negation map or a cycle-escape table.
- Table memory is `T` entries of (key, scalar, counters); no disk
  serialization is included in this cut.
- No claim on ECCp-131: 2^65 cold work is out of reach here, and the
  precomputation that would make 2^49 online is ~2^82 work + ~200 GB.
