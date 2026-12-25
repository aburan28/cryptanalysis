# SEA point counting (A3) — measured timings

PARI `ellsea` via cypari2 2.2.9 / PARI 2.19.1, `seadata` modular polynomials
installed for `ell < 800` (`/opt/pari-data/data`, from PARI `seadata.tgz` +
`seadata-big.tar`). Single local runs, curve `y^2 = x^3 + 3x + 7` at
`nextprime(2^(b-1))`. `[pcc:unverified]`

| bits | SEA wall-clock |
|------|----------------|
| 256  | ~1.8 s |
| 384  | ~15 s (measured, prior run) |
| 521  | ~65 s |
| 768  | > 175 s (did not finish in a 240 s budget) |
| 1024 | budgeted: did not finish in 600 s with `ell < 800` modular polys |

A3 status: **implemented+tested** through 521-bit; **budgeted** above. The spec
requires SEA to work at 1024-bit; that needs the full modular-polynomial
database (`seadata` for `ell` into the low thousands) and a longer compute
budget than this session's interactive slots. The step is never reported as
done at 1024-bit — it is recorded as budgeted with this reason, per the spec's
missing-resource rule.
