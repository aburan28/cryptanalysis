| curve | model g / field | h | N | N factored | planted k | solved by | method group ops | lattice-phase group ops | s | supplied run: recovered | verify k | verify k+1 |
|:--|:--|--:|--:|:--|--:|:--|--:|--:|--:|:--|:--|:--|
| `g2-f211` | hyperelliptic g=2 / F_211 | 40144 | 10036 | 2^2 · 13 · 193 | 6901 | index_calculus (pohlig-hellman) | 43 | 3966 | 0.1 | 6901 (= planted, 0.1 s) | holds (exit 0) | fails (exit 1) |
| `g32-f3-auto` | hyperelliptic g=32 / F_3 | 666691482001168 | 166672870500292 | 2^2 · 13 · 3205247509621 | 77714091945540 | index_calculus (pohlig-hellman) | 180584 | 39388 | 59.4 | 77714091945540 (= planted, 57.4 s) | holds (exit 0) | fails (exit 1) |
| `trigonal-g4` | trigonal g=4 / F_37 | 1949292 | 108294 | 2 · 3 · 18049 | 91115 | index_calculus (pohlig-hellman) | 158 | 2009 | 0.9 | 91115 (= planted, 1.0 s) | holds (exit 0) | fails (exit 1) |
| `picard` | picard g=3 / F_103 | 1108513 | 1108513 | 7 · 158359 | 1034333 | index_calculus (pohlig-hellman) | 628 | 3019 | 0.8 | 1034333 (= planted, 0.7 s) | holds (exit 0) | fails (exit 1) |
| `c34` | c34 g=3 / F_103 | 2085524 | 74483 | 211 · 353 | 62589 | index_calculus (pohlig-hellman) | 59 | 3286 | 0.6 | 62589 (= planted, 0.6 s) | holds (exit 0) | fails (exit 1) |
| `pq-f103` | plane-quartic g=3 / F_103 | 1052631 | 350877 | 3 · 116959 | 171730 | index_calculus (pohlig-hellman) | 517 | 3057 | 0.5 | 171730 (= planted, 0.5 s) | holds (exit 0) | fails (exit 1) |
| `c34-p47-count` | c34 g=3 / F_47 | 442368 | 48 | 2^4 · 3 | 42 | index_calculus (pohlig-hellman) | 15 | 1305 | 0.1 | 42 (= planted, 0.1 s) | holds (exit 0) | fails (exit 1) |

- `g2-f211-full-rho` (`rho --p 211 --f 1,1,2,3,0,1 --order-from lattice --subgroup full`): exit 0, rho recovered 6901 (pohlig-hellman), matches planted True.
- `g2-f211-full-instance` (`instance --p 211 --f 1,1,2,3,0,1 --order-from lattice --subgroup full`): exit 0, status stopped: the group order is not known before relations are collected (it comes from the relation lattice): `ic hec run --subgroup full` draws D1 inside the subgroup the factor base generates, at its full order.
