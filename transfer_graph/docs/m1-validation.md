# M1 validation report (transfer_graph)

- PARI: 2.19.1, cypari2: 2.2.9, seed: 2054058854
- Layer-1 size == independent oracle for all primes: **True**
- L_E | L_C for every admissible genus-2 node: **True**
- Every real split-Jacobian found is in the existence filter: **True**

| p | E (a4,a6) | trace | layer1 | oracle | ok | g2 admissible | real sampled | real splits | all in filter |
|---|-----------|-------|--------|--------|----|---------------|--------------|-------------|---------------|
| 23 | (1,1) | -4 | 4 | 4 | OK | 19 | 600 | 109 | OK |
| 101 | (3,7) | 11 | 3 | 3 | OK | 41 | 600 | 68 | OK |
| 211 | (5,7) | -13 | 10 | 10 | OK | 59 | 600 | 35 | OK |
| 307 | (1,2) | -8 | 16 | 16 | OK | 71 | 600 | 29 | OK |
| 521 | (4,9) | 21 | 10 | 10 | OK | 91 | 600 | 29 | OK |
| 997 | (2,3) | 16 | 16 | 16 | OK | 127 | 600 | 19 | OK |

All claims in this report are `[pcc:unverified]` until independently replayed.