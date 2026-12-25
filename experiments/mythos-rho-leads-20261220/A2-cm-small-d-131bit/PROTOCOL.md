# A2 — CM small-D search for the mu_B splitter at 131 bits (the one opening)

**Lead**: A2 / G2 / `IDEA-20261109-61a2cf` (`LEADS.md` §A2; `LEAD-A2-COST.md`; `goals.json` G2)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `open` (conditionally) — closed negative at 256 bits as a cost lead; the 131-bit
CM route was left "about a coin flip" (expected successes ~0.535, `LEAD-A2-COST.md`)

## Claim

A cyclic B-isogeny splitter (B | #E'(F_p), B = p^{1/3}) makes the mu_B tower run on primes
where p-1 has no suitable divisor. Splitting is **verified** (`a2_isogeny.py`, safe primes).
Closed negative at 256 bits because the build costs p^{1/3} curve orderings (or an unproven
CM coincidence, expected hits ~2^-109 there).

## Cheapest discriminating test

At the ECCp-131 prime (p = 0x4_8e1d43f293469e33_194c43186b3abc0b, `pf64.h` of
`certicom131_rho_parity_20261023`), search every candidate trace
`t = p + 1 - k*B` (B = largest prime below p^{1/3}, |t| <= 2 sqrt(p)) for a representation
`4p - t^2 = D f^2` with squarefree D <= 10^6. `LEAD-A2-COST.md` estimates ~0.535 expected
successes; the search decides whether the construction alone is affordable at 131 bits.

## Pre-registered falsifier

No candidate t has `4p - t^2 = D f^2` with squarefree D <= 10^6 => A2 stays closed at every
size. A hit => the build is affordable, the tower cost (29-94x rho at w=0) becomes the
binding constraint again, and A2 reopens as a cost lead at 131 bits.

## Cost and hardware

~1.3e7 candidate traces; inverted enumeration (per squarefree D <= 10^6, solve
`(kB - (p+1))^2 = 4p (mod D)` by Tonelli-Shanks + Hensel + CRT, then test each candidate)
runs in minutes single-core Python. Launch via `exp compute`.

## Launch

```sh
cd <this dir>
exp compute -- python3 search_cm131.py            # full Dmax = 10^6 search
# naive reference at toy sizes (already run during TRANCHE-A):
python3 a2_cm.py 10007 23 2000
```

## Artifacts and evidence

- `search_cm131.py` (this directory) — the decisive search, inverted-enumeration method.
- `a2_cm.py`, `a2_isogeny.py`, `LEAD-A2-COST.md` (copied from `mythos-run-rho/`).
- Prior evidence: TRANCHE-A §A2 (splitting verified, p=10,007 B=23 and p=100,043 B=47);
  PR crypto#8067 (build-cost pricing, conductor T-666); `goals.json` G2.1–G2.3 `done`.
