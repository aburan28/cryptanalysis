# Frozen cold rho distance check for M31 3+1

Compare the already frozen 15 public target/seed blocks in
`m31-three-one-table/FULL_RAW.jsonl` with one fresh process of the archived
C++ `compare_rho.cpp` per block. Preserve exact target coordinates and
numeric seeds. The C++ RNG and walk differ from the Rust IC RNG and walk;
matching the seed integer is an identification control, not identical random
work. The archived rho implementation is a distance control, not a claim to
the strongest generic implementation.

Source SHA-256 values for `snapshot/comparison/common.hpp` and
`compare_rho.cpp` must be
`7f54ac2b36ebb0bf569a7a5ae2a376706e336582a74e822d9e04c3f7fab3414e`
and `430b7f5e022314f3a2f2fabac66bd0a6a1deee93cd91395520a48ad831a47de2`.
Compile once before timing with `c++ -std=c++17 -O3 -DFIELD_BITS=31`.
For each arm, charge `public.txt` construction, process launch, rho walk,
output parse and exit to wall time; child CPU is measured separately. The
IC arm also charged factor-base and triple table setup. Compilation and OS
cache flushing are outside both timing windows. Run target-major order with
replicates 0..2. Cap each process at 12 seconds, no retries or replacement;
preserve failures and timeouts. Independently multiply each returned scalar
by the public generator and compare to its target.

Report medians of paired 3+1/rho wall and CPU ratios, per-target medians,
outcomes and source hashes. Do not pool rho into the prior IC/IC ratio.
