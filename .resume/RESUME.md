# Resume: cryptanalysis @ optimize/ecc2k130-ic-optloop-20261225

## Goal
Aggressive IC optimization loop (owner ask, 2026-12-25): perf-driven CPU
pass + GPU kernel optimizations on the ECC2K-130 index calculus codebase.
Worktree `/home/adamburan/work/wt-ic-optloop-20261225`, off the inc68 chain
head (`243979d534`).

## State
DONE (this session): GPU-track increment shipped — sigma-walk 512x1 block
geometry, +3.97% median (3 interleaved pairs, RTX PRO 6000 Max-Q, 2454.0 ->
2551.5 M it/s); points identical (sorted DP-record set hashes, both
devices), hosttest 2,862 checks + 48/48 known answers, health 10,209,264
reports fault-free, 88/88 golden-model re-walks. Shipped as the new Makefile
sigma preset; CHAIN_FIRST/unroll2/prefetch measured neutral/negative, not
shipped. Phase profiler wired to the client (`ECC2K_PHASE_DUMP=1`, build
with `-DECC_PHASE_PROFILE=1`): forward 49% / inversion 12% / reverse 39%
per warp-step, geometry-invariant. Bench record
`20261225T1447Z-sigma-geom512-20261225` (measured, closed), evidence
`benchmarks/20261225-sigma-geom512/`, session log
`docs/session-logs/2026-12-25.md`, ACTIVE.md line appended.

CPU track: fresh perf record on rustc 1.101.0 confirms the ticks 193-200
floor verdict (Simd512::kernel 69.6-75.7%, pool exhausted) — no CPU
increment. Baseline gate refs captured in /tmp/ic-optloop/baseline-deg{13,23}.json
(deg-23 41.39M / deg-13 2.02M instructions:u; pinned constants hold).

## Open threads (next concrete steps)
1. Draft PR for this increment (stacked on the inc68 stack, #3427's branch);
   fill the PR number into the ACTIVE.md line.
2. Fleet check: `deploy/gpu-health/` on the campaign fleet's nodes before
   the fleet adopts the 512x1 preset (verified on this node's two sm_120
   devices only).
3. PGO regeneration for the CPU chain: the recorded profile is keyed to
   rustc 1.100.1 (uninstalled); re-run `tools/pgo-build.sh` from the repo
   root under 1.101.0 (~15 min) and re-gate before any PGO A/B.
4. geom512 mechanism attribution (ncu/clock64 pass if the driver permits
   under contention) — measured, not explained.
5. Merge campaign: inc28 gates were queued behind a 200+ runner queue as of
   tick 211; track and merge bottom-up per MERGE-PLAN.md.

## Environment notes
- CUDA device order is REVERSED vs nvidia-smi: CUDA 0 = RTX PRO 6000 Max-Q
  (188 SMs), CUDA 1 = RTX PRO 4500 (82 SMs).
- Both GPUs busy all session (campaign walkers 40130/40178 + vLLM); all
  A/Bs ran under identical load on CUDA device 0; absolute it/s are not
  comparable to the README's idle Server-Edition rows.
- Host at load ~800 (runaway `ecdlp_l12_w3_check` test PID 2753164, ~43
  cores since Dec 24); wall-clock measurements are load-dominated — the
  chain's instructions:u and GPU it/s A/Bs are unaffected.
- `make test` fails at cputest on this machine (pre-existing: g++ 15.2.0 vs
  `f131x.h:726` AVX-512 types); hosttest (the GPU gate) passes.

## Stop and success conditions
Success (met): a landed, verified, measured GPU speedup with a closed bench
record. Never ship a kernel change without the point-identity gate (sorted
DP-record set hashes) and a health run.