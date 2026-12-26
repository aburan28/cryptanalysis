# Public M31 x-coordinate BSGS hash

The candidate keys the 46,342 baby steps by x and checks the full point at a
hit, then uses `i*m+j` or `i*m−j` modulo the prime subgroup order. The control
keys each complete point. Both use the same 64-lane batch group arithmetic and
public scalar verification. A separate public `[n−5]G` admission exercised
the negative-sign branch. Python affine arithmetic independently replayed
every answer and signed witness in both timing panels. [pcc:unverified]

| Panel | Arms | Control charged wall/CPU median | X-only charged wall/CPU median | Paired control/x-only wall/CPU median | Wins wall/CPU | Frozen gate |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| First | 40 | 4.656 / 3.359 ms | 3.885 / 2.602 ms | 1.209 / 1.299 | 20/20 / 20/20 | Passed local 1.20 and 16/20 gate |
| A/A confirmation | 90 | 4.672 / 3.303 ms (`control_a`) | 4.058 / 2.678 ms | 1.156 / 1.248 | 30/30 / 30/30 | **Failed** 1.20 wall gate |

The confirmation's duplicate full-point control had median charged wall/CPU
4.736/3.382 ms. Paired `control_a/control_b` medians were 0.978 wall and
0.990 CPU, inside the frozen [0.95,1.05] A/A range. The candidate's table
generation median fell from 1.237 ms to 0.683 ms against `control_a` in the
confirmation. That phase reduction and the 30/30 wins show an optimization in
these local observations; the predeclared confirmation criterion did not clear
on wall time, so no selected robust speedup is claimed. The twenty and thirty
blocks repeat five fixed public targets and do not add independent problem
instances. Process wall includes launch through exit, table setup, search and
public scalar check; compilation is outside. [pcc:unverified]

The first panel source commit was `6a2d23977`, and the confirmation source
commit was `a61d4be3e`. Both manifest files pin source and executable hashes.
The first raw SHA-256 is
`3ed5f419370016da4adb300b84e0dbb8ca890771bb2380af25bc29a73bdcd917`;
the confirmation raw SHA-256 is
`f15ce2d69145727a7d626a134e54a91141e03b9b5434c72504c54c8edae8e655`.
Replay with `python3 -B replay.py` and `python3 -B replay.py confirm` from this
directory. This is a classical BSGS control improvement, not an
index-calculus result. [pcc:unverified]
