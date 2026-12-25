# Counting the places of a known-order curve (item 31, README item 9)

Single runs on the shared 4-core container, not benchmark records.
`[pcc:unverified]`

- `quartics-rho-ca-ic-S.json`, `quartics-rho-ca-ic-T.json`: the matrix's
  quartic sweep (`sweep --models picard,quartic-y4,plane-quartic,c34
  --genera 3 --rho`) on `ca-ic-S` (no count) and `ca-ic-T` (`dc9ba3ec4`,
  count up to the largest bound the cap admits), from the matrix runs on
  those binaries that were stopped for the next fix. Plane quartic 0.37 s
  and 1.70 s, C3,4 0.46 s and 1.20 s (`seconds_total`).
- `run-plane-quartic-ca-ic-{S,T,U}.json`, `run-c34-ca-ic-{S,T,U}.json`:
  `hec run --model plane-quartic|c34 --seed 1` on the three binaries, one
  after another: plane quartic 0.40 s, 1.59 s, 0.33 s; C3,4 0.39 s, 1.16 s,
  0.39 s; `plan.places_by_degree` none, `[0, 95, 5383]`, `[0, 95]` (and
  `[0, 106, 5287]`, `[0, 106]`), all verified at `B = 1`.
- `run-superelliptic-g8-ca-ic-T.json`: `hec run --model superelliptic
  --genus 8 --seed 1` on `ca-ic-T`: `X² = Y¹⁷ + 182` over `F_239`, 172
  places of degree 1, trial budget 138 895 703, 44 910 723 trials,
  verified in 692.6 s (predicted 11.2 min).
