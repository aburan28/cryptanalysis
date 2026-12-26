# Resume: cryptanalysis @ optimize/ecc2k130-ic-optloop-20261225

## Goal
Aggressive IC optimization loop (owner ask, 2026-12-25): perf-driven CPU
pass + GPU kernel optimizations on the ECC2K-130 index calculus codebase.
Worktree `/home/adamburan/work/wt-ic-optloop-20261225`, off the inc68 chain
head (`243979d534`). PR #3464 (draft, stacked on #3427's branch).

## State
DONE (this session, two entries in docs/session-logs/2026-12-25.md):

1. **GPU increment shipped**: sigma-walk 512x1 block geometry, +3.97%
   median (3 interleaved pairs, RTX PRO 6000 Max-Q, 2454.0 -> 2551.5 M
   it/s); points identical (sorted DP-record set hashes, both devices),
   hosttest 2,862 checks + 48/48 known answers, health 10,209,264 reports
   fault-free, 88/88 golden-model re-walks. New Makefile sigma preset.
   CHAIN_FIRST/unroll2/prefetch neutral/negative. Bench record
   `20261225T1447Z-sigma-geom512-20261225` (measured, closed).

2. **ncu attribution + PGO regeneration**:
   - ncu (sudo; ERR_NVGPUCTRPERM otherwise): sigma walk is ALU-bound
     (ALU-heavy pipe 87%), NOT carry-less-bound (xu 2.25% — the README's
     clmad floor prices the TABLE walk). The Frobenius mask network (49
     stages, noinline, 352 instr) is ~28% of runtime; sigma is an affine
     bit permutation (i -> 2^j(i+1)-1 mod 131); the network is dense for
     every j, beats the gather floor, and the squaring alternative is
     -48% (divergence). **Network at its floor — no increment available
     without a representation change.** Remaining GPU headroom: the
     non-network ALU work (products/reductions ~108 LOP3/slot + 66
     shifts/slot, INT64 addressing at 1/16 rate) — unattributed.
   - PGO regenerated under rustc 1.101.0 (recorded profile was keyed to
     the uninstalled 1.100.1): gate PASS both degrees (all counters,
     recovered logs, s bit-identical); −3.15% deg-23 / −5.37% deg-13
     (5 interleaved pairs each, spread <2K). Recipe workdir cached at
     /var/tmp/opencode/pgo-101.
   - CPU chain source pool: exhausted (fresh perf record confirms ticks
     193-200 verdict on 1.101.0).

## Open threads (next concrete steps)
1. Track PR #3464 to merge; fix any CI failures it causes.
2. Fleet health check (`deploy/gpu-health/`) on campaign fleet nodes
   before they adopt the 512x1 preset.
3. If another GPU increment is wanted: SASS-level pass over the product
   reduction path (the non-network ALU pool) — the last unattributed
   GPU cost.
4. Merge campaign for the stack (inc28 gates were queued as of tick 211).

## Environment notes
- CUDA device order REVERSED vs nvidia-smi: CUDA 0 = RTX PRO 6000 Max-Q
  (188 SMs), CUDA 1 = RTX PRO 4500 (82 SMs).
- Both GPUs busy (campaign walkers + vLLM); A/Bs under identical load on
  CUDA device 0; absolute it/s not comparable to README rows.
- Host at load ~800 (runaway ecdlp_l12_w3_check test, ~43 cores since
  Dec 24); wall-clock is load-dominated — instructions:u and it/s A/Bs
  are unaffected.
- `make test` fails at cputest on this machine (pre-existing g++ 15.2.0
  vs f131x.h AVX-512 types); hosttest passes.
- ncu needs sudo (profiling counters restricted to admin).

## Stop and success conditions
Success (met): landed, verified, measured GPU speedup + closed bench
record + PGO layer restored. Never ship a kernel change without the
point-identity gate (sorted DP-record set hashes) and a health run.