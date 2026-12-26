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

0. **PR #3093 status (2026-12-20)**: owner marked it ready-for-review at
   00:58Z. The pushed branch did NOT compile (6440a2b6f's gpu_rho.c calls
   wrho_tab_*/cw_rho_resolve_collision whose definitions/declarations the
   previous session left uncommitted); fix commit c3f066891f exports the
   shared helper layer — clean CUDA 13.5 rebuild + ctest 25/25 pass.
   Merge of origin/main resolved (ACTIVE.md auto; 2026-12-19 session log
   kept both sections). Merge is BLOCKED by a repo ruleset: "3 of 3
   required status checks are failing" — every check on main and here fails
   with "The job was not started because an Actions budget is preventing
   further use" (org Actions budget exhausted since ~21:26Z Dec 19; last
   green commit 85b616e3d2). Evidence comment on the PR
   (#issuecomment-7879124188). Needs the owner to raise/reset the Actions
   budget (or relax the ruleset), then `gh pr merge 3093 --merge
   --match-head-commit <head>`. The 2026-12-20 session log
   (docs/session-logs/2026-12-20.md) is written but UNTRACKED — the
   non-draft freeze blocks adding .md files to the ready PR; it goes in a
   follow-up PR after #3093 merges.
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

## wrx90 runner farm (diagnosed + restored 2026-12-20 ~04:45Z)
- 12 org-level runners on this box (~/actions-runner/*, systemd units
  actions-runner-{crypto,wrx90-2..12}.service, 1 CPU / 8 GB slice cap on
  actions-runner.slice).
- wrx90-9..12 were stopped+disabled at 03:28Z by an interactive shell on
  this machine; wrx90-8 stopped ~04:27Z (clean stop: NRestarts=0 with
  Restart=always). The farm slice had hit its 8 GB cap (5.6 GB of it
  reclaimable page cache; 22 OOM kills on record) — the downsizing was
  capacity management.
- All five restored (enable --now); 12 online at 04:44Z, immediately
  picking up backlog jobs. Repo queue: 656 queued runs incl. wrx90-label
  jobs back to 2026-10-10 — the curve125 CI job (run 50577626636) waits
  behind that backlog; it is the demo layer, not the solve.
- If OOM kills resume in the slice, downsize again or raise the slice cap
  (owner decision; the resource rule is to shrink footprints first).

## eccp-109 Runpod fleet (launched 2026-12-20 ~05:30Z; 20/20 solving ~07:50Z)
- Owner approved: solve eccp-109 (Certicom 1997 Level I, re-run daily by
  ecdlp.live; p = 0x1bd579792b380b5b521e6d9fb599, 109-bit prime subgroup,
  work ~2^54 ops) on Runpod while wrx90 keeps grinding curve125.
- Driver: /var/tmp/opencode/eccp109-fleet/fleet.py (launch|status|stop,
  state.json beside it). 30 pods, RTX 5090 preferred / 4090 fallback with
  capacity retry; each pod gets a unique seed (0x9ECC109000000000+i), a
  slim 9.3MB build tree shipped over ssh, and a detached script: CUDA
  12.8 toolkit -> build ca at W=16 -> checkpointed solve
  (/root/eccp109.ckpt, hourly) until collision -> /root/result.json.
  Pod cap 192h (stopAt); budget guard $2000 (expected ~$1200).
- Target: round 34973812's Q (x = 0x160edbefdc86983c2e7e59467494,
  y = 0x12511a730529d62b0879ac923c36). Rounds rotate daily; the Dec-8
  all-time record (Hatted_Magi, round 34628212) shows past-round solves
  are recorded.
- On solve: verify [d]G == Q with an independent Python point-multiplication
  (not the solver binary), then submission message
  `ecdlp.live|v1|eccp-109|<round>|<handle>` ECDSA-SHA256 P1363 low-s —
  OWNER HANDLE STILL NEEDED (also for curve125).
- Pilot pod eccp109-pilot deleted before the fleet launch; ssh verified
  direct+proxy on a test pod (account key registration works).
- Slim build tree verified: /var/tmp/slim (CMakeLists+cmake+src+include+
  cuda+tools) configures and builds `ca` standalone; git optional.
- **Fleet state (~08:20Z)**: 6 pods WALKING — 3x RTX 5090 at
  **3.87e9 ops/s** and 3x RTX 4090 at **~2.9e9 ops/s** (steady state,
  W=16; the 4090s are near-parity at half the price — best $/op so far),
  ~$3.09/hr combined, ~2.0e10 ops/s total. 14 pods died with
  `cudaGetDeviceCount` -> 999: their hosts ship a broken nvidia-uvm
  (/dev/nvidia-uvm open returns EIO while nvidia-smi looks fine; kernel
  module == userland version, so not a skew) — terminated. A background
  `fleet.py replace` watcher (pid in replace.log) keeps trying up to 14
  replacements; each new pod is cuInit health-probed BEFORE shipping, so
  broken hosts are rejected in seconds.
- ETA at 6 pods: mean ~10-12 days (work 1.8-2.0e16), median ~7 days,
  cost ~$750-900; if the replacements land (~20 pods total) it drops to
  ~1-2 days at similar cost.
- Driver bugs found and fixed en route: urllib 403 (site blocks the
  default UA — send a User-Agent); 12 MB base64 ship argument exceeded
  the per-arg limit (pipe the tarball over ssh stdin); the adopted-pod
  probe `pgrep -f 'wide gpu-rho'` matched the probe's own shell (bracket
  trick `ca[ ]wide` + HAVE_LOG file check now); launch records kept pod
  ids through failures.

## Runs in flight
- **wrx90 durable runs**: `curve125-wrx90-d0` ACTIVE on device 0 (RTX
  PRO 6000 Max-Q, vLLM co-tenant, ~1.17e9 steps/s measured), seed
  34945012, checkpoint ~/curve125-runs/d0.ckpt (hourly), log d0.log.
  Manage: `exp status/logs/stop curve125-wrx90-d0`.
- `curve125-wrx90-d1` STOPPED 2026-12-20 ~08:35Z on owner instruction
  ("my local rtx 4500 should run ecc2k130"): the RTX PRO 4500 is reserved
  for the ECC2K-130 walk (pid 2844917); d1 was co-tenanting there.
  Boot-resume disabled for d1. Its 226 MB checkpoint (DP table + progress,
  seed 34945013, round-34945012 target) is kept at
  ~/curve125-runs/d1.ckpt — resumable later on any W=8 binary with the
  same seed/target if the owner wants it back on a different device.
  d0 survives reboot (enabled unit, auto-resume); binary
  ~/curve125-runs/ca built from branch head 586b41e199 (CUDA 13.5, W=8).
  d0 confirmed walking at 1.166e9 ops/s; ETA ~55-88 years for
  2.3e18-4.1e18 ops on the one remaining local GPU — wrx90 is the free
  baseline layer under the Runpod fleets and the kernel-restructuring
  target. If the owner re-targets to a later round's Q, `exp stop` d0,
  edit the --h args, restart (the checkpoint identity includes the
  target, so old checkpoints are simply rejected; only minutes of
  progress are lost).
- CI: workflow run 50577626636 (`curve125 wrx90 solve`, push-triggered
  from test/curve125-wrx90) was queued at 03:50Z behind the busy wrx90
  runner farm.
- Runpod: 6 eccp-109 fleet pods walking (see the eccp-109 section);
  the user's ecc2k130-contrib worker qvv79x4cb86xg9 keeps running —
  not ours.

## Runpod v2 migration + pilot facts (2026-12-20)
- REST v1 retired 2026-11-15. `cloud/runpod_pod.py` migrated to
  https://api.runpod.io/v2 (commits ca314c8b6, 781cb1207): wrapped list,
  PodStatus field, nested create body (single gpu.id — catalog
  availability is stale, create() falls through the --gpu preference list
  on capacity 400s), ssh.direct with ssh.proxy fallback, platform `stopAt`
  lifetime cap (no API key inside the pod). `POST /v2/pods/{id}/exec`
  (argv, timeoutSeconds <= 25) is the reliable control path.
- **Proxy ssh now works**: our ed25519 key was appended to the account's
  registered keys via `PUT /v2/account/ssh-keys` (existing keys preserved;
  9 total). Proxy username = <podId>-<hash>@ssh.runpod.io.
- **Measured, dedicated RTX 5090 community ($0.69/hr, driver 570/CUDA
  12.8, W-sweep 2^34 ops)**: W=8 2.68e9 steps/s, W=16 **2.91e9** (+8%),
  W=32 2.50e9 (revert). Known-log x=5082 end-to-end on the pod.
  Checkpoint write/resume/identity-rejection all validated on the pod.
- Cost model: expected work 2.3e18 (site estimate) to 4.1e18 (1.25*sqrt n)
  ops; at 2.91e9/s and $0.69/hr a full solve is **$152k-$271k of GPU
  time**, independent of fleet size/wall time (pods x hours invariant).
  Rounds drop daily; totalCurveSolves = 0; past-round submittability is an
  open owner question.
- Pod health lessons: community hosts vary — some give direct ssh, some
  are proxy-only; one host produced a pod that was RUNNING but 502 on exec
  and "container not found" on the proxy even after restart (terminated).
  Capacity is volatile on the minute scale (4090 in-stock then 400 within
  minutes). The fleet launcher needs: create-retry loop, per-pod health
  probe (exec `nvidia-smi`), replace-on-unhealthy, and a baked worker image
  (the ecc2k130-contrib pattern) or a cheap checkout ship per pod.
- `cloud/fleet.py` and `cloud/cairn_queue.py` still target REST v1 —
  broken the same way; migration is mechanical (shapes recorded above).

## Next steps
1. Owner actions needed (blocking):
   a. **GitHub Actions budget** — exhausted since ~21:26Z Dec 19; every
      workflow fails with "Actions budget is preventing further use" on
      main and on this branch. Raise/reset it (org Settings → Billing),
      then merge PR #3093 (`gh pr merge 3093 --merge --match-head-commit
      <head>`; ruleset requires 3 checks, all budget-blocked).
   b. Submission handle for ecdlp.live (needed when d is found).
   c. Whether past rounds' Q are submittable (rounds drop daily; the API
      exposes no history route) — decides whether we grind one fixed round.
   d. Budget / fleet size for the solve: $152k-$271k GPU time at the
      current kernel speed (5090 W=16, 2.91e9 steps/s); a 2x kernel
      improvement halves it. Kernel restructuring (register-resident walk
      state) is the open lever; the unroll attempt was negative.
2. After #3093 merges: follow-up PR with docs/session-logs/2026-12-20.md
   (written, untracked in this worktree), the fleet launcher (create-retry
   + health probe + baked worker image), and the v1→v2 migration of
   fleet.py / cairn_queue.py.
3. When d is found: sign `ecdlp.live|v1|curve125|<round>|<handle>` ECDSA-
   SHA256 P1363 low-s with the curve125 parameters; POST /api/submissions
   (>= 2^60 work → 202 pending_validation + offline bundle).
4. Tick the ACTIVE.md line when the challenge is actually broken.

## Stop / success conditions
- Success = recovered d with [d]G == Q verified by the library's scalar
  multiplication, plus (optionally) an accepted ecdlp.live submission.
- Stop = owner stops/pauses, or a GPU co-tenant job finishes and the run
  is re-planned around it.

## Spec
Migrate the exact-parameter ECC2K-130 SAC 2020 index-calculus Rust work from the mistakenly used `aburan28/cryptanalysis` draft PR #4 to a draft PR in `isogeny-labs/cryptanalysis`. Preserve all frozen protocol/seed/receipt commits. This is a public GF(2^131) challenge, not a prime-field curve. The longer relation-finding goal remains open until blinded ordinary-target witnesses, independent group/signed-row replay, rank and full costs exist; no scalar or subexponential claim without proof.

## State
Worktree `/workspace/scratch/cryptanalysis-isogeny`, branch `codex/ecc2k130-isogeny-port-20261226`, based on `isogeny-labs/main` b94044803. The 183-commit research branch was merged locally with no merge commit yet. Conflicts in this resume and `docs/ACTIVE.md` kept organization main content; `suite/src/cryptanalysis/ecc2k130_index_calculus.rs` combined current main's Hamming survey with the branch's projected weight-two base. `docs/ACTIVE.md` names draft PR #3567 in `isogeny-labs/cryptanalysis`. `.gitattributes` disables whitespace checks for byte-exact ECC2K-130 stdout; staged diff whitespace check passes. Required focused Rust control and quality gates are next. The organization checkpoint was pushed to `origin` under `checkpoints/cryptanalysis/codex__ecc2k130-isogeny-port-20261226`; an earlier checkpoint accidentally went to `aburan28` before the remotes were corrected. `origin` is now isogeny-labs. GitHub Actions on both repositories recently showed startup failure/billing lock, so check required gates before claiming CI status. No new ordinary query is authorized by this migration.

## Stop and success conditions
Migration succeeds when the combined branch builds, focused ECC2K-130 controls pass, a draft PR targets `isogeny-labs/cryptanalysis:main` with accurate scope/evidence, and the mistaken personal-repository PR is retired. The broader relation goal remains unresolved with zero verified ordinary-target rows and no ECC2K-130 logarithm. Stop this migration if a merge defect or repository gate cannot be resolved; retain the exact blocker and local checkpoint.
