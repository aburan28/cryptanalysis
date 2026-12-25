Counted orders (`--order-from count --subgroup full`) against `(p + 1)^3`:

| run | model | p | counted #Jac | (p + 1)^3 | equal | exit | s |
|:--|:--|--:|--:|--:|:--|--:|--:|
| `count-pq-p11` | plane-quartic | 11 | 1728 | 1728 | yes | 0 | 0.1 |
| `count-c34-p11` | c34 | 11 | 1728 | 1728 | yes | 0 | 0.1 |
| `count-picard-p11` | picard | 11 | 1728 | 1728 | yes | 0 | 0.1 |
| `count-pq-p23` | plane-quartic | 23 | 13824 | 13824 | yes | 0 | 0.2 |
| `count-c34-p23` | c34 | 23 | 13824 | 13824 | yes | 0 | 0.3 |
| `count-picard-p23` | picard | 23 | 13824 | 13824 | yes | 0 | 0.1 |
| `count-pq-p47` | plane-quartic | 47 | 110592 | 110592 | yes | 0 | 1.1 |
| `count-picard-p47` | picard | 47 | 110592 | 110592 | yes | 0 | 0.2 |

Supersingular-source runs:

| run | command | model | p bits | order = (p + 1)^3 | N bits | planted k | result | via | group ops | exit | s |
|:--|:--|:--|--:|:--|--:|--:|:--|:--|--:|--:|--:|
| `ic-picard-p563` | run | picard | 10 | yes | 6 | 5 | 5 (verified) | index calculus | 523 | 0 | 0.5 |
| `ic-c34-p563` | run | c34 | 10 | yes | 6 | 41 | 41 (verified) | index calculus | 567 | 0 | 0.3 |
| `ic-plane-quartic-p563` | run | plane-quartic | 10 | yes | 6 | 18 | 18 (verified) | index calculus | 514 | 0 | 0.4 |
| `ic-picard-p1031` | run | picard | 11 | yes | 6 | 8 | 8 (verified) | index calculus | 495 | 0 | 0.4 |
| `ic-c34-p1031` | run | c34 | 11 | yes | 6 | 23 | 23 (verified) | index calculus | 511 | 0 | 0.4 |
| `ic-plane-quartic-p1031` | run | plane-quartic | 11 | yes | 6 | 31 | 31 (verified) | index calculus | 471 | 0 | 0.5 |
| `ic-picard-p2063` | run | picard | 12 | yes | 6 | 32 | 32 (verified) | index calculus | 521 | 0 | 0.8 |
| `ic-c34-p2063` | run | c34 | 12 | yes | 6 | 25 | 25 (verified) | index calculus | 529 | 0 | 0.7 |
| `ic-plane-quartic-p2063` | run | plane-quartic | 12 | yes | 6 | 2 | 2 (verified) | index calculus | 465 | 0 | 1.1 |
| `ph-plane-quartic-p1031-full` | run | plane-quartic | 11 | yes | 11 | 750 | 750 (verified) | pohlig-hellman | 22 | 0 | 0.1 |
| `inst-plane-quartic-p64` | instance | plane-quartic | 64 | yes | 20 | 872200 | planted | — | — | 0 | 0.3 |
| `rho-plane-quartic-p64` | rho | plane-quartic | 64 | yes | 20 | 872200 | 872200 (verified) | rho | 2471 | 0 | 0.7 |
| `inst-c34-p64` | instance | c34 | 64 | yes | 20 | 774205 | planted | — | — | 0 | 0.3 |
| `rho-c34-p64` | rho | c34 | 64 | yes | 20 | 774205 | 774205 (verified) | rho | 1482 | 0 | 0.5 |
| `inst-plane-quartic-p128` | instance | plane-quartic | 128 | yes | 20 | 807689 | planted | — | — | 0 | 2.7 |
| `rho-plane-quartic-p128` | rho | plane-quartic | 128 | yes | 20 | 807689 | 807689 (verified) | rho | 3319 | 0 | 16.3 |
| `inst-c34-p128` | instance | c34 | 128 | yes | 20 | 558200 | planted | — | — | 0 | 5.1 |
| `rho-c34-p128` | rho | c34 | 128 | yes | 20 | 558200 | 558200 (verified) | rho | 3378 | 0 | 16.1 |
| `inst-plane-quartic-p256` | instance | plane-quartic | 256 | yes | 20 | 235922 | planted | — | — | 0 | 7.8 |
| `rho-plane-quartic-p256` | rho | plane-quartic | 256 | yes | 20 | 235922 | 235922 (verified) | rho | 1169 | 0 | 54.5 |
| `inst-c34-p256` | instance | c34 | 256 | yes | 20 | 826361 | planted | — | — | 0 | 16.6 |
| `rho-c34-p256` | rho | c34 | 256 | yes | 20 | 826361 | 826361 (verified) | rho | 1188 | 0 | 42.1 |
| `inst-plane-quartic-p128-n100` | instance | plane-quartic | 128 | yes | 112 | 2246476381794596824862546700278523 | planted | — | — | 0 | 2.9 |
| `pq-p64-instance` | instance | plane-quartic | 64 | yes | 20 | 872200 | planted | — | — | 0 | 0.3 |
| `pq-p64-rho` | rho | plane-quartic | 64 | yes | 20 | — (supplied) | 872200 (verified) | rho | 2471 | 0 | 0.7 |
| `pq-p64-verify` | verify | plane-quartic | 64 | yes | 20 | — (supplied) | holds | verify | — | 0 | 0.3 |
| `pq-p64-verify-k+1` | verify | plane-quartic | 64 | yes | 20 | — (supplied) | fails | verify | — | 1 | 0.3 |
| `c34-p563-instance` | instance | c34 | 10 | yes | 6 | 41 | planted | — | — | 0 | 0.1 |
| `c34-p563-run` | run | c34 | 10 | yes | 6 | — (supplied) | 41 (verified) | index calculus | 567 | 0 | 0.3 |
| `c34-p563-verify` | verify | c34 | 10 | yes | 6 | — (supplied) | holds | verify | — | 0 | 0.1 |
| `c34-p563-verify-k+1` | verify | c34 | 10 | yes | 6 | — (supplied) | fails | verify | — | 1 | 0.1 |
| `pq-p563-instance` | instance | plane-quartic | 10 | yes | 6 | 18 | planted | — | — | 0 | 0.1 |
| `pq-p563-run` | run | plane-quartic | 10 | yes | 6 | — (supplied) | 18 (verified) | index calculus | 514 | 0 | 0.4 |
| `pq-p563-verify` | verify | plane-quartic | 10 | yes | 6 | — (supplied) | holds | verify | — | 0 | 0.1 |
| `pq-p563-verify-k+1` | verify | plane-quartic | 10 | yes | 6 | — (supplied) | fails | verify | — | 1 | 0.1 |

Usage errors:

| run | command | exit | message |
|:--|:--|--:|:--|
| `usage-field-ext` | `instance --model plane-quartic --source supersingular --field 11^3` | 2 | usage: --source supersingular works over a prime field F_p (give --p or --p-bits), not F_(p^3); --source subfield takes --field p^n |
| `usage-picard-field-ext` | `instance --model picard --source supersingular --field 11^3` | 2 | usage: --source supersingular works over a prime field F_p (give --p or --p-bits), not F_(p^3); --source subfield takes --field p^n |
| `usage-p13` | `instance --model c34 --source supersingular --p 13` | 2 | usage: the supersingular quartics need p = 11 mod 12 (p = 13 is 1 mod 12) |
| `usage-trigonal` | `instance --model trigonal --genus 4 --source supersingular` | 2 | usage: model trigonal supports source(s) random |
| `usage-c34-count-p47-full` | `instance --model c34 --field 47 --c34 0:0:5,0,0,0,1 --order-from count --subgroup full` | 2 | usage: --subgroup full needs a known group order (--order, a point count, baby-step giant-step or a closed form); this curve's order would come from the relation lattice |
