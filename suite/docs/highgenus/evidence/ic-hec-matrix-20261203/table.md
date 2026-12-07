| `--order-from bsgs` | `auto` | curves |
|:--|:--|--:|
| ambiguous | BSGS ambiguous | 27 |
| ambiguous | counted | 83 |
| ambiguous | refused: no prime subgroup of at least 8 bits and below 2^256 | 12 |
| ambiguous | skipped (gate) | 41 |
| ambiguous | skipped (product cap) | 8 |
| not run | lattice (no BSGS) | 268 |
| refused: not a genus of the model | refused: not a genus of the model | 14 |
| skipped (product cap) | skipped (gate) | 18 |
| skipped (product cap) | skipped (product cap) | 13 |
| unique | BSGS unique | 77 |
| unique | counted | 23 |

unique orders the gate skips: 0
largest width/q^g with a unique order:
   {'model': 'hyperelliptic', 'g': 6, 'p': 31, 'seed': 2, 'width': 1262557956, 'ratio': 1.4225946134413836, 'auto': 'BSGS unique'}
   {'model': 'trigonal', 'g': 5, 'p': 13, 'seed': 1, 'width': 340704, 'ratio': 0.9176149294492489, 'auto': 'counted'}
   {'model': 'hyperelliptic', 'g': 6, 'p': 101, 'seed': 1, 'width': 626716428756, 'ratio': 0.5903952255651224, 'auto': 'BSGS unique'}
   {'model': 'hyperelliptic', 'g': 6, 'p': 101, 'seed': 2, 'width': 626716428756, 'ratio': 0.5903952255651224, 'auto': 'BSGS unique'}
   {'model': 'hyperelliptic', 'g': 5, 'p': 31, 'seed': 1, 'width': 15821904, 'ratio': 0.5526501292336612, 'auto': 'BSGS unique'}
width/q^g of unique orders: max 1.42, median 0.031 (100)
width/q^g of ambiguous searches: min 0.00126, median 2.03 (171)
seconds of ambiguous searches the gate skips (bsgs - auto inspect wall): 86.8
ambiguous searches auto still runs: 27, slowest:
   {'model': 'quartic-y4', 'g': 3, 'p': 1009, 'seed': 1, 'ratio': 0.001257267349061617, 'sec_auto': 28.97, 'part_auto': 'gate-final'}
   {'model': 'super-m4', 'g': 6, 'p': 13, 'seed': 1, 'ratio': 0.8411470186618115, 'sec_auto': 19.67, 'part_auto': 'gate-final'}
   {'model': 'quartic-y4', 'g': 3, 'p': 3001, 'seed': 1, 'ratio': 0.010244280452556024, 'sec_auto': 13.16, 'part_auto': 'gate-final'}
   {'model': 'quartic-y4', 'g': 3, 'p': 307, 'seed': 1, 'ratio': 0.00763933834841749, 'sec_auto': 6.59, 'part_auto': 'gate-final'}
   {'model': 'trigonal', 'g': 5, 'p': 61, 'seed': 1, 'ratio': 0.1324868601336676, 'sec_auto': 6.17, 'part_auto': 'gate-rerun'}
   {'model': 'trigonal', 'g': 6, 'p': 19, 'seed': 1, 'ratio': 1.4848873167026035, 'sec_auto': 5.16, 'part_auto': 'gate-rerun'}
   {'model': 'trigonal', 'g': 6, 'p': 19, 'seed': 2, 'ratio': 1.4848873167026035, 'sec_auto': 4.88, 'part_auto': 'gate-rerun'}
   {'model': 'trigonal', 'g': 4, 'p': 211, 'seed': 2, 'ratio': 0.04105842378446254, 'sec_auto': 4.59, 'part_auto': 'gate-rerun'}
   {'model': 'hyperelliptic', 'g': 6, 'p': 61, 'seed': 2, 'ratio': 0.3310143457519121, 'sec_auto': 4.49, 'part_auto': 'gate-rerun'}
   {'model': 'trigonal', 'g': 5, 'p': 37, 'seed': 2, 'ratio': 0.38473535624740884, 'sec_auto': 3.47, 'part_auto': 'gate-rerun'}
