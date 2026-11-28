# Cold M31 m2 width and rho screen

This is a separate frozen screen on the fastest prior `m31-fast` two-summand
path, holding the interval basis construction fixed while varying B over
`320,384,448,512,640,768`. Use the same five public target coordinates as
the basis comparison and three new target-specific seeds from the first eight
big-endian SHA-256 bytes of `m31-m2-width/v1:<target>:<replicate>`. The 15
blocks are shuffled with `random.Random(311285)`; within each block rotate
the six IC widths and archived C++ rho by `(target+replicate) mod 7`.

Every IC arm uses `m31-fast --summands 2 --method indexed --base interval
--lanes 64 --chunk 64 --max-queries 4000000 --max-ms 5000` with its B, Q
and seed. The archived rho source is
`snapshot/comparison/{common.hpp,compare_rho.cpp}`, SHA-256
`7f54ac2b36ebb0bf569a7a5ae2a376706e336582a74e822d9e04c3f7fab3414e`
and `430b7f5e022314f3a2f2fabac66bd0a6a1deee93cd91395520a48ad831a47de2`.
Compile both once before timing. Charge rho `public.txt` construction and
every process launch through output parse and independent generator check;
the IC binary charges base generation, index, collection, elimination and
certificate replay inside its fresh process. Child CPU is recorded separately.
Cap each arm at 12 seconds and retain all failures without retry. OS caches
and host scheduling are uncontrolled.

Report success/failure counts, paired B384/candidate wall and CPU medians,
per-target variation, rank and query counts, and each width's same-target
distance to rho. A local width selection requires 15/15 verified solves,
at least 12/15 wins and at least 1.15 paired median improvement in both wall
and CPU against B384. This one-host screen does not prove novelty or
generalize beyond these public targets. The rho code uses a different PRNG;
numeric seed matching is an identification control, not identical traces.
