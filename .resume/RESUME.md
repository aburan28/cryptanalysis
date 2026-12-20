# Resume: cryptanalysis @ opencode/curve125-wide-rho-20261219

## Goal
Break the ecdlp.live **curve125** daily challenge (p = 2^125 - 9, 123-bit
prime-order subgroup, cofactor 4) with this repo's tooling: wide prime-order
Pollard rho (q < 2^256), the curve125 public-challenge fixture, and a CUDA
Blackwell (sm_120) two-limb device Montgomery rho kernel; recover d for the
round-34945012 target Q and verify [d]G = Q. Worktree
`/home/adamburan/work/wt-curve125-wide-rho-20261219`, branch
`opencode/curve125-wide-rho-20261219`, draft PR
https://github.com/isogeny-labs/cryptanalysis/pull/3093, Conductor task
`T-806`.

## Lead / hypothesis
No structural shortcut exists (checked 2026-12-19): embedding degree > 24
(no MOV), Frobenius discriminant ~ 2^125 (no efficient CM endomorphism, no
GLV), not anomalous, n prime. Generic Pollard rho at ~2^61 group operations
is the only known path — matching the site's "~2^61 ops". The challenge is
public (ecdlp.live API: curve params, daily drand-derived Q, proof rules),
so it is inside the repo's authorized target scope.

## Current state (all committed and pushed on the branch)
1. `ca_wrho_solve_u256` (C wide layer): wide rho for prime subgroup orders
   q < 2^256 — commit ec138a30d. `ca wide rho --q <256-bit>` CLI + FFI
   `caw_rho_u256`. Tests: fp-j0-b80 known-log solve (0x13da recovered),
   curve125 capped walk. Full C suite 25/25.
2. Wide two-limb CUDA rho (p < 2^128, q < 2^128): commit 6440a2b6f —
   `cuda/ca_device.cuh` (2-limb Montgomery CIOS + wide walk body), wide
   driver with checkpoint/resume (`src/gpu_rho.c`), CUDA + emulator
   backends, `ca wide gpu-rho` CLI with `--checkpoint/--progress-secs/
   --checkpoint-secs`, `ca_gpu_wrho_solve[_checkpointed]`. CMake: sm_120
   added (CUDA 13 dropped sm_70) + CUDA include path fix for gpu_cuda.c.
   Verified: device arithmetic parity vs ca_u256 (3 two-limb primes),
   walk invariant with negation map, known-log end-to-end solve on
   fp-j0-b80 through emulator AND CUDA on RTX PRO 6000 Blackwell (sm_120).
3. curve125 corpus fixture: commit c9b059fdc — `challenges/ecc/generate.py`
   `build_published()` + regenerated corpus (264 curves; validate.py passes
   all 97 prime-field records) + session log.
4. Throughput record: commit 30a2d529f —
   `benchmarks/records/20261219T2332Z-curve125-wide-gpu-rho-throughput.json`
   (censored by max_ops by design): ~9.8e8 walk steps/s on one RTX PRO 6000
   Blackwell co-tenanting with vLLM; ~6.2e8 on RTX PRO 4500 with the
   ECC2K-130 GPU walk. CA_GPU_W sweep: W=8 default (W=4 slower 6.6e8; W=16
   ~13% faster on free VRAM but OOMs on the vLLM-loaded device; W=32 n/a).

## Key commands
- Build (CPU): `cmake -B /tmp/ca-build-cpu -DCA_CUDA=OFF && cmake --build /tmp/ca-build-cpu -j 8`
- Build (CUDA): `PATH=/usr/local/cuda-13.5/bin:$PATH cmake -B /tmp/ca-build-cuda -DCA_CUDA=ON -DCMAKE_CUDA_COMPILER=/usr/local/cuda-13.5/bin/nvcc && cmake --build /tmp/ca-build-cuda -j 8`
- Known-log check (fast, any machine):
  `/tmp/ca-build-cuda/ca wide gpu-rho --group ec --p 0x80000000000000e7e4ef --a 0 --b 1 --order 0xd45d87bf --g 0x2d63e96ced26c67e4fc4,0xd3692280f3b60fba508 --h 0x7e28c808c27f1f1075a9,0x7303ff317da8f25e2c15 --backend cuda --seed 1`
  → expect x = 5082.
- curve125 run (durable):
  `/tmp/ca-build-cuda/ca wide gpu-rho --group ec --p 0x1ffffffffffffffffffffffffffffff7 --a 0x15555555555555555555555341571e0f --b 0x0f684bda12f684bda1308f79f3c0fd9b --order 0x07fffffffffffffff86372349fbba0eb --g 0x15555555555555555555555555562a79,0x0b976324a6df18ef4c6bca2f90249a7e --h <Qx>,<Qy> --backend cuda --device 0 --seed <S> --checkpoint <path> --checkpoint-secs 3600`
- Target Q (round 34945012, 2026-12-19): x = 0x1419a442bac286d44546ce4d1f9dde63, y = 0x0b6d4720701f57fb2195f9915db5d7e8 (also in challenges/ecc/curves/curve125.json). A fresh daily Q comes from https://ecdlp.live/api/curve/curve125 (round + randomness in the response).
- Verify a recovered d: `ca wide rho`-style scalar replay — the solvers already verify [d]G == Q before returning; for the record, re-run the C library's verify or the suite's checker.

## Runs in flight
- Runpod diagnostic pod `curve125-diag` (id 1qfico4pkobhi8, RTX 5090
  community $0.69/hr, stopAt cap 2h from ~00:45Z 2026-12-20): CUDA 12.8
  toolkit installed, building `ca` and running the known-log solve + a
  capped 2^34-op curve125 bench. Control via the v2 exec API
  (`POST /v2/pods/{id}/exec`, timeoutSeconds <= 25) — proxy SSH rejects
  the local key; the v2 API key works. Logs: /tmp/work.log on the pod.
- No long solve started yet (owner decision pending on fleet size); GPUs
  are co-tenanted locally: ECC2K-130 walk pid 3030 on RTX PRO 4500, vLLM
  pid 8409 on RTX PRO 6000.

## Runpod v2 migration (2026-12-20)
- REST v1 retired 2026-11-15 (rest.runpod.io NXDOMAIN). `cloud/runpod_pod.py`
  migrated to https://api.runpod.io/v2 (commits ca314c8b6, 781cb1207):
  wrapped list, PodStatus field, nested create body (single gpu.id —
  catalog availability is stale; create() falls through the preference
  list on capacity 400s), ssh.direct with ssh.proxy fallback, platform
  `stopAt` lifetime cap (no API key inside the pod).
- v2 exec API (`POST /v2/pods/{id}/exec`, argv, 25s cap) is the reliable
  control path for community pods without direct ssh.
- `fleet.py` and `cairn_queue.py` still target v1 — open thread.
- Live prices (community): 4090 $0.34 (capacity 400 at probe time),
  5090 $0.69, PRO 4500 $0.34, PRO 6000 SE $1.69, H100 $2.69, A100-80GB $1.39.

## Next steps
1. Owner decisions needed: (a) handle for submission; (b) compute route —
   cloud burst (repo cloud/ tools: Modal/Runpod), kernel restructuring
   (register-resident walk state; ECC2K-style packing reached 6.9e9/s on
   GF(2^131) in this repo's ecc2k130/), or a long durable local run
   (checkpointed; resumable anytime); (c) whether to pause co-tenant GPU
   jobs for a clean measurement/run.
2. When d is found: sign `ecdlp.live|v1|curve125|<round>|<handle>` ECDSA-
   SHA256 P1363 low-s with the curve125 parameters; POST /api/submissions
   (>= 2^60 work → 202 pending_validation + offline bundle).
3. Tick the ACTIVE.md line when the challenge is actually broken.

## Stop / success conditions
- Success = recovered d with [d]G == Q verified by the library's scalar
  multiplication, plus (optionally) an accepted ecdlp.live submission.
- Stop = owner stops/pauses, or a GPU co-tenant job finishes and the run
  is re-planned around it.
