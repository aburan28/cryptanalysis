# Doubling-orbit factor-base hits — negative-results ledger

Recorded 2026-12-24 UTC. Evidence class: **scoped negative** for direct full-point doubling-orbit lookup into a charged known-log factor base; development measurements are toy-only component evidence. Final family-disjoint holdouts remain sealed at this commit. All claims are [pcc:unverified].

## Exact obstruction and accounting boundary

For any prime-order `E(F_p)` subgroup of size `r`, any known-log full-point base of size `B`, and a uniform affine source `S=[a]G+[b]Q` with `a` uniform in `F_r`, `b` uniform in `F_r^*`, the set of source points yielding an identity or base hit in `t` doubling positions has size

`|U_t| = |{O} union { [2^(-j)s_i]G : 0<=j<t, 1<=i<=B }| <= 1+tB`.

This is exact for each fixed nonidentity `Q`: conditional on any nonzero `b`, uniform `a` makes `S` uniform. Hence `p_rel=|U_t|/r <= (1+tB)/r`. Collisions among preimages only decrease support. A nonhit uses `t` hash lookups and `t-1` full-point doublings; source construction adds work. For `t>=2` and `tB=o(r)`, expected `F_p` work per useful direct hit is at least `Omega((t-1)(1-p_rel)/p_rel)=Omega(r/B)`. At `t=1` the charged source construction yields the same bound. With `B=Theta(r^(1/3))`, the scoped direct-hit route has `Omega(r^(2/3))` work, already worse than the square-root exponent, before cold base setup, target verification, or memory/hash costs. This does not bound implicit algebraic decomposition, multiple useful rows per source, or external endomorphisms. [pcc:unverified]

All rows are **full-point** equalities `2^j(aG+bQ)=[s_i]G`, with known base logs. Identity hits give `a+b log_G(Q)=0`. One hit solves the target, so `N_relations=1`; no factor-base linear algebra or descent is needed in this deliberately favorable variant. The candidate's cold setup includes root recovery for the deterministic generator, rejected base scalars, all base scalar multiplications, table construction and an order check. Trial counts include both source scalar multiplications, additions, all failed doublings, successful logarithm recovery and `[k]G=Q` verification. `F_p` prices sum A+M+S, with inverse exponentiation already counted inside M/S; I is metadata, not added again. `F_r` coefficient operations, hash lookups, target-coordinate selection and peak RSS are reported separately. [pcc:unverified]

## Frozen development screen

Protocol commit `472da58e1a`; paired-stream amendment `1a00591013` before outcomes; executable screen `3cf19ce081` before outcomes. The three development curves are ordinary, nonsingular, prime-order and nonanomalous, independently point-counted. Each uses one natural coordinate-only target selected without a scalar witness, the same factor base across all five arms, and 256 paired coefficient draws per arm. Exact `p_rel` comes from set cardinality, not a fitted sample rate. The deterministic hit fraction is a check, not a population estimate. [pcc:unverified]

| `p/r` | `B` | `t` | exact support `|U_t|/r` | hits / 256 | mean trial `F_p` | cold setup `F_p` | sample-based one-hit projection `F_p` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1031/971 | 10 | 1 | 11/971 | 4 | 594 | 3,507 | 55,902 |
| 1031/971 | 10 | 2 | 20/971 | 5 | 619 | 3,507 | 33,555 |
| 1031/971 | 10 | 4 | 38/971 | 12 | 673 | 3,507 | 20,698 |
| 1031/971 | 10 | 8 | 71/971 | 20 | 772 | 3,507 | 14,066 |
| 1031/971 | 10 | 16 | 131/971 | 33 | 962 | 3,507 | 10,637 |
| 2029/2083 | 13 | 1 | 14/2083 | 2 | 838 | 5,638 | 130,271 |
| 2029/2083 | 13 | 2 | 27/2083 | 3 | 870 | 5,638 | 72,770 |
| 2029/2083 | 13 | 4 | 53/2083 | 3 | 931 | 5,638 | 42,246 |
| 2029/2083 | 13 | 8 | 104/2083 | 9 | 1,063 | 5,638 | 26,936 |
| 2029/2083 | 13 | 16 | 194/2083 | 22 | 1,319 | 5,638 | 19,797 |
| 4099/4021 | 16 | 1 | 17/4021 | 1 | 768 | 6,462 | 188,079 |
| 4099/4021 | 16 | 2 | 33/4021 | 1 | 794 | 6,462 | 103,178 |
| 4099/4021 | 16 | 4 | 65/4021 | 4 | 849 | 6,462 | 58,988 |
| 4099/4021 | 16 | 8 | 129/4021 | 6 | 954 | 6,462 | 36,187 |
| 4099/4021 | 16 | 16 | 250/4021 | 13 | 1,164 | 6,462 | 25,189 |

The projection is `setup_Fp + mean_trial_Fp/p_rel` with `N_relations=1`; separate `F_r` projections, mean lookups, rejections and operation vectors are in the summary object. Even the least costly measured arm on each development curve exceeds that curve's cheaper matched cold rho walk: `10,637` versus `2,210`, `19,797` versus `9,009`, and `25,189` versus `9,313` counted `F_p` operations. These finite toy ratios are not an exponent estimate. [pcc:unverified]

## Replay and GCS custody

The development run has 3,840 raw trial rows. An independent affine-law replay checked every hit **and every miss**, all 138 positive rows, exact support sizes, and the two cold rho logarithms for each natural target. The screen peaked at 22,593,536 bytes RSS (<128 MiB). The table holds exactly B full points and logs; space is `Theta(B)` plus constant walk state. A full census or shared table across targets is not credited to the attack. [pcc:unverified]

Screen source SHA-256 `513519a88047ab8f9decd256faa1fa9870971f942dac9544527236ff3f27d3fd`; independent audit source SHA-256 `37b79c17455345bfd2491d42cd6533614f6467a34bc0518597cc4ade341c1892`. The three development objects were uploaded to `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/<first-two-hex>/<digest>` and downloaded byte-identically:

| Evidence | SHA-256 digest |
| --- | --- |
| development summary JSON | `ab9b82dd7f60340168079dea814333776d2a7586cc1ed6af49b65b45e0bef059` |
| development raw JSONL gzip | `70a7531a1add99d904234d2d5b01cb7f247a7d5869e2da7696970488a2f57f4e` |
| independent development audit | `474713aa46dfe6deb91b747c0ffa7f66f50105953dde723d03ae76b4bf019fa7` |

Six directed controls passed, including full-group support enumeration, infinity/inverse/2-torsion branches, wrong sign, later orbit hit, rejected `b=0` and Tonelli root work. FactorDB fetched before selection and again 2026-12-24 UTC: fids 1031, 971, 2029, 2083, 4099, 4021 all status `P`. The result remains toy-only; the lower bound is exact for the stated interface. [pcc:unverified]
