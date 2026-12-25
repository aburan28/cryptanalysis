# Predictions: `HNP-NONCE-LEAK-CONTROL-20261222`

Frozen prior to any implementation or measurement. All empirical figures carry `[pcc:unverified]`.

- **P1 (Null control, `l = 0`):** For both `toy32` and `toy48`, in both Stream A and Stream A', the HNP Kannan-embedding LLL solver recovers `0 / 40` (`0%`) exact private scalars `[d]G == Q` `[pcc:unverified]`.
- **P2 (Biased positive control, `l = 6, 8`):** For both `toy32` and `toy48`, in both Stream A and Stream A', the HNP Kannan-embedding LLL solver recovers `>= 90%` (`>= 36 / 40`) exact private scalars `[d]G == Q`, with `100%` of reported recoveries passing `[d_hat]G == Q` `[pcc:unverified]`.
- **P3 (Leakage transition):** Recovery rate increases monotonically (up to finite-sample noise) from `l = 0` through `l = 8` as `l` crosses the lattice reduction threshold for each curve order `[pcc:unverified]`.
- **P4 (Cost contrast vs blind rho):** At `l = 6, 8`, mean HNP LLL wall-clock `ns/solve` is orders of magnitude lower than `cyclefree_pollard_rho` on `toy48` (and substantially lower on `toy32`), confirming the qualitative separation between algebraic side-channel leakage and blind coordinate-only ECDLP `[pcc:unverified]`.
- **P5 (Runtime budget):** Total measurement runtime (both streams, both curves, both LLL and rho) completes in `< 60 s` `[pcc:unverified]`.

## Frozen falsifier

`l = 0` unbiased control yields `> 0%` lattice recovery OR `l = 6, 8` biased synthetic control fails to recover `>= 90%` exact scalars `[d]G == Q` at `32` and `48` bits.
