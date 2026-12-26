# Doubling-orbit factor-base hits — negative-results ledger

Recorded 2026-12-24 UTC. Evidence class: **scoped negative** for direct full-point doubling-orbit lookup into a charged known-log factor base; all measurements are toy-only. The development report was committed at `dc717665da` before the two family-disjoint final holdouts were run. All claims are [pcc:unverified].

## Exact obstruction and accounting boundary

For any prime-order `E(F_p)` subgroup of size `r`, any known-log full-point base of size `B`, and a uniform affine source `S=[a]G+[b]Q` with `a` uniform in `F_r`, `b` uniform in `F_r^*`, the set of source points yielding an identity or base hit in `t` doubling positions has size

`|U_t| = |{O} union { [2^(-j)s_i]G : 0<=j<t, 1<=i<=B }| <= 1+tB`.

This is exact for each fixed nonidentity `Q`: conditional on any nonzero `b`, uniform `a` makes `S` uniform. Hence `p_rel=|U_t|/r <= (1+tB)/r`. Collisions among preimages only decrease support. A nonhit uses `t` hash lookups and `t-1` full-point doublings; source construction adds work. For `t>=2` and `tB=o(r)`, expected `F_p` work per useful direct hit is at least `Omega((t-1)(1-p_rel)/p_rel)=Omega(r/B)`. At `t=1` the charged source construction yields the same bound. [pcc:unverified]

The same `Omega(r/B)` lower bound holds if `t` grows past `r/B`, within this uniform-source interface. Let `H` be the first hit position. For any prefix of `j` tested positions, `Pr(H<j)<= (1+jB)/r`. With `B=o(r)`, the first `floor(r/(4B))` positions therefore remain unhit with probability bounded below by a positive constant. A trial long enough to reach that prefix has `Omega(r/B)` expected doublings before stopping; a shorter trial has `Omega(t)` expected scan work and success probability `O(tB/r)`. Repeating independent uniform trials cannot reduce their expected work-per-hit below `Omega(r/B)`. With `B=Theta(r^(1/3))`, the scoped direct-hit route has `Omega(r^(2/3))` work for any depth policy, already worse than the square-root exponent, before cold base setup, target verification, or memory/hash costs. This does not bound implicit algebraic decomposition, multiple useful rows per source, or external endomorphisms. [pcc:unverified]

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

The development run has 3,840 raw trial rows. An independent affine-law replay checked every hit **and every miss**, all 138 positive rows, exact support sizes, and the two cold rho logarithms for each natural target. The corrected development process peaked at 22,937,600 bytes RSS by `/usr/bin/time -l` (<128 MiB). The table holds exactly B full points and logs; space is `Theta(B)` plus constant walk state. A full census or shared table across targets is not credited to the attack. [pcc:unverified]

The first replay exposed a volatile RSS field in summary JSON; output-format correction `af8212d968` moved it to the timing log, changed no scientific input or result, and both corrected stage summaries and raw streams replayed byte for byte. The original development summary digest is superseded. Final screen source SHA-256 `61677b289062aded1a76c927609ec88e4a971c995f4084a0507fcf1a007c6fd1`; independent audit source SHA-256 `37b79c17455345bfd2491d42cd6533614f6467a34bc0518597cc4ade341c1892`. The corrected development objects were uploaded to `gs://setec-astronomy/cryptanalysis-artifacts/store/sha256/<first-two-hex>/<digest>` and downloaded byte-identically:

| Evidence | SHA-256 digest |
| --- | --- |
| development summary JSON | `609226ca7fbf12a75ff0061f127a2900db343733dae7356119fae3b155b1f458` |
| development raw JSONL gzip | `70a7531a1add99d904234d2d5b01cb7f247a7d5869e2da7696970488a2f57f4e` |
| independent development audit | `474713aa46dfe6deb91b747c0ffa7f66f50105953dde723d03ae76b4bf019fa7` |
| development timing and RSS | `2413bdfe3040d413d7293f68c23f5330f18bd5bf1f0f2f9b67a32f12ff1a10a2` |

## Family-disjoint final holdouts

After the development ledger commit, the unchanged curve/seed panel was run on the two sealed ordinary prime-field families. Both direct-hit arms recovered the full natural target log and the independent affine-law audit checked all 36 attempted rows, including 34 failed attempts and the two hits. Both plain and negation-canonical rho controls independently recovered each log from cold start; direct-hit cost includes base construction, every failed attempt, root-free full-point matching, coefficient recovery and final verification. No fallback was needed, though the executable charges one if a capped run misses. [pcc:unverified]

| `p/r` | natural `Q` | verified log | `B` | exact `t=8` support | attempts/cap | candidate cold `F_p` | candidate `F_r` | plain rho `F_p` | negation rho `F_p` |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8191/8053 | (4639,4035) | 4918 | 20 | 161/8053 | 23/204 | 46,530 | 50 | 9,297 | 49,063 |
| 10007/10039 | (3577,1797) | 7427 | 22 | 177/10039 | 13/232 | 29,651 | 46 | 14,623 | 109,300 |

The candidate is `5.0x` and `2.0x` costlier than the cheaper same-target rho control on these two held-out toys. The `F_r` column is separate, so adding it only worsens the candidate. The final process peaked at 23,560,192 bytes RSS by `/usr/bin/time -l`, below the 128 MiB cap. These two samples do not establish a growing-size exponent; the scoped `Omega(r/B)` support bound does. [pcc:unverified]

The four final objects, uploaded to the same GCS prefix and downloaded byte-identically, are:

| Evidence | SHA-256 digest |
| --- | --- |
| final summary JSON | `7fa97c70daf60344707c4315d6c1fe5454d6632d6ed7b76c3e1ca675cfca53e4` |
| final raw JSONL gzip | `9a50f9bb83c8d28bfa73966be21a7f082e4dbbfde9c68ae45acd15de2f6607c2` |
| independent final audit | `3d95814350385e593c8e553b26a7bf313769bdc9589d1769d68f200ca5bbe567` |
| final timing and RSS | `43733d3f7a6be2e8ded67f9b52ee42b78574be4e66ea2917e7970d0dad9be160` |

Eight directed controls passed, including full-group support enumeration, infinity/inverse/2-torsion branches, wrong sign, later orbit hit, repeated base scalar, target/base coincidence, forced hash collision, rejected `b=0`, and Tonelli root work. FactorDB fetched before selection and again 2026-12-24 UTC: fids 1031, 971, 2029, 2083, 4099, 4021, 8191, 8053, 10007 and 10039 all status `P`. The result remains toy-only; the lower bound is exact for the stated interface. [pcc:unverified]
