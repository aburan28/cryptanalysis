# Cold cost boundary and its measured components

This supplement makes the incomplete attack boundary explicit. The [raw census](raw.csv) and [closed benchmark record](../../benchmarks/records/20261222T0209Z-prime-m6-isogeny-quotient-gate.json) contain a **component** experiment; no logarithm was solved. Hence there is no numerical end-to-end time, no certified row-rank requirement, and no rho ratio. [pcc:unverified]

For a cold solver using this explicit image table and `T` independent uniform source queries, the charged boundary is

`C_cold = C_base + C_triples + C_image + T(C_source + C_lookup + C_lift) + C_roots + C_rank + C_LA + C_descent + C_verify`.

`C_base` includes coordinate testing, Legendre and square-root recovery, rejection and subgroup mapping; `C_triples` is the native triple construction; `C_image` maps and stores triple images; `C_source` constructs one source; `C_lookup` scans every distinct image triple key and hashes its partner; `C_lift` checks candidate masks and full-point preimages; `C_roots` covers any extra root recovery beyond the counted base scan; `C_rank`, `C_LA`, `C_descent` and `C_verify` are nonnegative and **unmeasured** because this component has no solver. An inversion counted through exponentiation in Fp M/S is not charged again as M/S; its separate I counter is diagnostic. Host hash work, memory allocation and scalar-field row arithmetic likewise have no Fp translation here. [pcc:unverified]

| r | base Fp | native triple Fp | image-map Fp | source-step Fp/query | image query Fp | exact `p_rel` | retained image keys / native triple masks |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2,053 | 4,072 | 5,328 | 6,400 | 23 | 788 | 35/2,053 | 30 / 120 |
| 4,133 | 7,412 | 13,600 | 18,960 | 33 | 1,676 | 89/4,133 | 44 / 220 |
| 8,167 | 14,155 | 26,208 | 45,024 | 35 | 3,068 | 322/8,167 | 77 / 364 |

The image-map Fp column also includes diagnostic mapping of complete six-sum support and codomain checks, so it is an **upper** accounting for that implementation's map work, not a minimal map estimate. The six-support census Fp totals 46,569, 288,330 and 1,081,044 are separate research measurement costs; an attack that somehow already knows `p_rel` need not pay them, but any measured performance study pays the census work. Peak retained state is at least the image keys, full native triple points and all label masks in the last column; the hash table and coefficient vectors add memory. [pcc:unverified]

For the proposed explicit table, `C_triples + C_image = Omega(N³)` and peak key space is `Omega(N³)` in the stated generic collision-free seed model, since a degree-two map has at most two native preimages for each image key. With `N=Theta(r^(1/6))`, both are `Omega(r^(1/2))`. This is a lower bound on the stated architecture **even if** all unmeasured solver terms were free; their real cost can only raise it. It is not a lower bound on general ECDLP, coordinate-defined structured bases with proven compact indices, or implicit decomposition routines. [pcc:unverified]
