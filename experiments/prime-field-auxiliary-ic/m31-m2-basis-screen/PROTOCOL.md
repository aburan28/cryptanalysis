# Fixed-width M31 m2 factor-base construction screen

This tests whether a structured torus/auxiliary base changes the cold
two-summand relation and rank trajectory at fixed B384. The controls are the
first 384 liftable x coordinates (`interval`) and the solver's public random
base with base seed 42 (`random`). All arms use the unchanged `m31-fast`
collector, signed pair index, sparse elimination and complete certificate
verification. No target scalar enters the solver.

Use all five targets in `m31-integrated-local-screen/fresh-public.json`,
three seeds per target derived from the first eight SHA-256 bytes, big endian,
of `m31-m2-basis/v1:<target>:<replicate>`. Use `--columns 384 --summands 2
--method indexed --lanes 64 --chunk 64 --max-queries 4000000 --max-ms 5000`.
Each target/seed block contains interval, torus and random bases in rotated
order; shuffle the 15 blocks with Python `random.Random(311284)`. All 45
arms start fresh processes. Compile once before timing. The charged wall and
parent-plus-child CPU windows start before process launch and end after JSON
parse, independent generator multiplication and process exit. Basis
generation, pair-index setup, relation collection, elimination and certificate
verification run inside each process. OS caches are uncontrolled. Cap each
process at 12 seconds; retain failures and exhausted outcomes without retry.

Record source, binary, public-fixture and raw digests. Compare medians of
paired interval/torus and interval/random wall and CPU ratios, plus work,
rank, base generation time and pair-index time. A local performance lead
requires all 45 arms to verify, at least 12/15 torus wins on each clock and
median paired interval/torus ratios at least 1.20 on both clocks. This is a
screen, not a rho crossover test; any candidate still needs a matched rho
panel and a mathematical explanation on the original target curve.
