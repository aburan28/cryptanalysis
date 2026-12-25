# Classical prime-field ECDLP structural solver — protocol v1

**Freeze timestamp (UTC):** 2026-12-25T13:45Z  
**Bucket:** `CHECKPOINT_GCS_BUCKET=clyde-frog`  
**Status of every observation unless later verified externally:** `[pcc:unverified]`

## 1. Question and scope

On ordinary prime-order curves `E/F_p` with `r = #E(F_p)` prime and
`E(F_p) = <G>`, decide whether a **classical, coordinate-only** solver for
`Q = dG` can be built without:

1. smoothness, factor bases, Semaev/summation-polynomial relation collection,
   large-prime graphs, or integer-lift sieves;
2. Pollard rho/kangaroo, BSGS, or any disguised birthday collision table as the
   candidate mechanism; or
3. anomalous (`r = p`), small-embedding-degree/MOV, smooth-order, or quantum
   curves.

The solver oracle receives only `(p, a, b, G, Q, r)` with the target given by
its curve coordinates. Scalars `d` live in a separate file not imported by the
solver. A lead may be claimed **only** if both the analytical charged
`F_p`-multiplication exponent and the empirical exponent satisfy
`alpha < 0.50`; otherwise the exact obstruction collapsing to
`Omega(r^(1/2))` must be stated. Matched BSGS and Pollard rho are run only as
reference baselines; they are disqualified as candidate mechanisms by §1(2).

## 2. Frozen curves and targets (before any solver outcome)

Five deterministic public synthetic curves, one at each bit size
`16, 20, 24, 28, 32`, are frozen in `frozen_instances.json`
(SHA-256 `792e4703eaeb3efac69edd681098adc8cd872c498952db00bcfc878c9fd49c70`).
Generation rule (`code/freeze_curves.sage`):

- `p = previous_prime(2^bits)`;
- SHA-256 seeded `(a,b)` for the curve `y^2 = x^3 + ax + b`, accepting the
  first attempt with prime `r = #E(F_p)`, `r != p`, `r >= 2^(bits-1)`, and
  `ord_r(p) >= max(256, 2^(bits/2+3))` (this excludes small embedding degree);
- deterministic seed-derived generator `G` satisfying `[r]G = O`;
- five distinct target scalars `d_i` per curve, generated from the sealed
  `frozen_secrets.json`, with only `Q_i = [d_i]G` and a SHA-256 scalar
  commitment placed in the public manifest.

Frozen parameters (public):

| bits | p | r | trace t | ord_r(p) | ord_r(p)/sqrt(r) |
|---:|---:|---:|---:|---:|---:|
| 16 | 65521 | 65173 | 349 | 65172 | 255.3 |
| 20 | 1048573 | 1049941 | -1367 | 1049940 | 1024.7 |
| 24 | 16777213 | 16777381 | -167 | 8388690 | 2048.0 |
| 28 | 268435399 | 268419587 | 15813 | 268419586 | 16383.5 |
| 32 | 4294967291 | 4294965679 | 1613 | 2147482839 | 32768.0 |

`frozen_secrets.json` SHA-256 commitment
`9715538e9352473eec26acee7e913f9e673cc038b93bc330f14892441be7e072` is
recorded in `frozen_instances.json`. The solver runner never opens the secrets
file; external verification opens it only after all solver outputs are frozen.

## 3. Charged operation model

All arms share `code/ec_counted.py`, affine short-Weierstrass arithmetic, and
the same counted primitives. Every `F_p` multiplication, squaring, addition,
subtraction, negation, inversion, point comparison, table insertion/probe, hash
probe, scalar multiplication invocation, and peak stored field/metadata word is
incremented where it occurs. No curve-group shortcut or uncharged precomputation
is allowed. Point inversions are counted as raw `fp_inv`; the headline charged
model is

```
C = fp_mul + fp_sqr + w_inv * fp_inv,   w_inv = 16,
```

with sensitivity at `w_inv in {0, 32}`. Group-level counters are reported
separately and are never converted into field work. Peak memory is reported as
stored field words and metadata words; it is never traded for uncharged time
or omitted. Polynomial/linear-algebra probe operations are charged through the
same field primitives.

## 4. Arms

### R1 — matched BSGS (reference baseline; disqualified as candidate)

`m = ceil(sqrt(r))`; baby table stores `x([j]G)` for `j = 0..m-1`; giant
loop stores `R = Q - i[m]G` and looks up its x-coordinate. An x-match gives
candidates `d = im +/- j (mod r)`, each independently verified `[pcc:unverified]` by `[d]G == Q`
(verification charged). Memory is `m` x-field words plus index metadata.
Expected charged time `Theta(sqrt(r))`.

### R2 — matched Pollard rho (reference baseline; disqualified as candidate)

Deterministic x-partition walk with step rules `+G`, `+Q`, `-G` keyed by
`(x + salt) mod 3`, x-keyed collision table storing `(a,b)` to represent
`X = aG + bQ`; on an x-collision both signs are solved modulo `r` and verified
by `[d]G == Q` (`[pcc:unverified]`). Degenerate collisions restart with the next salt. Memory is the
walk table (`x` field word and two metadata words per entry). Expected charged
time `Theta(sqrt(r))`.

### C0 — direct non-birthday recurrence scan (allowed control, not competitive)

Iterate `P_{d+1} = P_d + G` for `d = 1..r-1`, compare `x(P_d)` against
`x(Q)`, recover `d` or `r-d`, and verify. This uses no smoothness, factor base,
or birthday walk; it is the honest `O(r)` structural control. Per-target cap:
2,000,000 point additions, 2 GiB, 600 s. Capped targets are preserved as
censored and receive no recovery claim.

### S1 — Hankel / Berlekamp-Massey structural probe (non-solver)

For each target, generate `a_d = x(Q + [d]G)` for `d = 0..2L-1` with
`L = 255`, and run charged Berlekamp-Massey over `F_p`. If the returned linear
complexity equals `L`, the `L x L` Hankel matrix of the target-shifted
x-coordinate sequence is nonsingular; if it is below `L`, a low-rank recurrence
would be present and must be reported. S1 does not recover `d` and therefore
cannot claim a solver lead; it tests the division-polynomial/Dickson-Hankel
low-rank hypothesis directly. (Theory predicts global linear complexity at least
`ord_r(p)`, which for the frozen curves ranges from `65172` (16-bit) to
`2147482839` (32-bit), i.e. between about 2^16 and 2^32; this is a
clarification of an exponent-range typo in the original freeze, not a change
to the defined arm.)

### S2 — division-polynomial / elliptic-net identity check (symbolic)

Verified with SageMath (`code/identity_check.sage`) `[pcc:unverified]`:

- division-polynomial recurrence identities and exact degree growth
  `deg_x psi_d = (d^2 - 1)/2` (odd), `(d^2 - 4)/2` (even, after removing `2y`);
- Kummer identity `x([d]P) = x - psi_{d-1} psi_{d+1}/psi_d^2`;
- Ward elliptic-net recurrence on a concrete curve;
- period/minimal-polynomial bound and Frobenius action on frozen curves.

### S3 — auxiliary correspondence / p-adic lift obstruction (symbolic)

Checked on a small ordinary prime-order curve over `Z/p^2Z` / `Q_p`: the
formal-group lift defect contributes an unobservable `F_p` digit multiplied by
`r`; since `r` is a unit modulo `p` for the frozen non-anomalous curves, the
one mod-`p` logarithmic digit cannot determine `d`. The anomalous `r = p` case
is excluded by §1(3).

## 5. Fitting, censoring, and multiplicity

Primary endpoint is the per-target charged work `C` defined above `[pcc:unverified]`. For each
solver/reference arm, fit OLS on the 25 `(log r, log C)` target cells
(5 curves x 5 targets), reporting slope `alpha`, intercept, `R^2`, standard
error, 95% normal CI, and leave-one-curve-size-out sensitivity. Also report
per-size median charged work and ratio to R1/R2 on identical targets. Space is
fit as `log peak_field_words ~ mu log r`. No censored C0 cell enters any slope
fit; all censored cells, failed verifications, and restarts are retained in raw
JSON. A lead requires all of: (a) 25/25 independent scalar recoveries verified
against sealed secrets by `[d]G == Q`; (b) analytical exponent `< 0.50`;
(c) empirical `alpha_hat < 0.50` with upper 95% CI `< 0.50`; and (d) no ban in
§1. Reference BSGS/rho cannot satisfy (d). A single rerun of the 16-bit panel
with identical inputs is a repeatability check, not an independent sample.

## 6. Caps and custody

Per-target cap for all arms: 600 CPU seconds, 2 GiB resident memory, and
2,000,000,000 charged `F_mul_eq` (C0 additionally capped at 2,000,000 point
additions). Exceeding a cap records `censored: true`; it is not a mathematical
failure and is never silently resized. Raw outputs, logs, scripts, identity
check JSON, and the result manifest are stored locally and uploaded to
`gs://clyde-frog/classical-prime-ecdlp-20261225/`; `ARTIFACTS.json` pins every
uploaded file by byte count and SHA-256.

## Pre-outcome engineering amendment 2026-12-25T13:55Z: matched rho walk

The first smoke ladder exposed a defect in the R2 sketch of §4: a 3-step
positive-coefficient walk (`+G,+Q,+(G+Q)`) has a near-1D exponent drift, and
a small-coefficient signed walk has short zero-sum loops. Both are poor
Pollard-rho references and the first raw attempt (`data/ladder_raw_attempt1_invalid_rho.json`,
`logs/ladder_main_attempt1_invalid_rho.log`) is retained only as a rejected
engineering record, not pooled into any result. R2 is therefore fixed before
the main ladder as a standard `r`-adding random walk: four public SplitMix64-
derived large increments `[a_i]G+[b_i]Q` (charged precomputation, `a_i,b_i`
uniform mod `r`), a public SplitMix64 rule stream independent of the secret,
x-keyed collision table, both-sign algebraic relation recovery, and charged
verification. This matches the `Theta(sqrt(r))` expected time and
`Theta(sqrt(r))` table memory of BSGS; its setup cost is charged once per
target. No other arm, curve, target, pricing weight, cap, or lead criterion
changes. All R1/R2/S1/C0/S2/S3 definitions otherwise remain as frozen above.
