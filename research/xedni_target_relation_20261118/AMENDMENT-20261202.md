# Pre-outcome amendments for the frozen target-bearing Xedni selector (2026-12-02)

Date: 2026-12-02 (PST). Standing: producer-side, `[pcc:unverified]`.

Both amendments below were made and recorded **before any natural outcome row
was generated**. The first execution attempt of the frozen command crashed at
`runner.py:231` before creating `run/` or any row; the working tree contained
no outcome artifacts at amendment time. The frozen scientific content —
candidate sets, both selection orderings, exact certificates, the shifted
source-recovery replay, the panel grid, the master seed, and the analyzer — is
unchanged by both amendments.

## A1. Binary rebuild from the freeze commit

The frozen binary `suite/target/release/ca-icx`
(sha256 `bae7fc5a5df3c2468dea92eab777ffe6e68c9e3a9d46a498dbe118ad0f0854e5`)
no longer exists on any local checkout or worktree (main checkout has a Nov 19
rebuild `56dc5f37…`, install-test copy `274202e7…`, others have none). The
binary was rebuilt from the exact freeze commit `941627f5c0`
("research: specify target-bearing xedni selector") in the isolated worktree
`/Volumes/SSD990/llm/tmp/opencode/xedni-freeze` with rustc/cargo 1.93.1
(Homebrew), `cargo build --release --bin ca-icx`, finishing in 83 s.

- Rebuilt binary sha256:
  `ca225afa6a9511799e74ad33f1a55f752640d7bb0f4e739eeaabb79e612e2517`
- The hash differs from the frozen pin solely because of the build-directory
  change; the source tree is the freeze commit itself, verified by the pinned
  content hashes below, all of which match on the worktree:
  - `research/xedni_target_relation_20261118/runner.py` (pre-amendment)
    `a97b967bbe08cf29db12454d35fcdef626992b972651df99fc4d143a63171a32`
  - `research/xedni_target_relation_20261118/analyze.py`
    `317036b28c2e2b51da5a98a145c2597dc1b7a05d19d751d7ff629bd65a252005`
  - `research/xedni_target_relation_20261118/PROTOCOL.md`
    `02b59a57ba351f724dee35345195dae341b44b4667a7162ad94cc6294214cce6`
  - `research/xedni_plane_group_20261117/sweep.py`
    `3ba120d6a7cb27205a7c24e1c1eb97a50e395e9768760a5b70cd4eb26bb039d5`
  - `research/xedni_lift_success_20261112/sweep.py`
    `19892a888a1e2bb99b16cf43e8d31b07773e843441f488c1db0dbf4e1b16a3ba`

## A2. One-line invocation-plumbing fix in `runner.py`

The frozen `runner.py` `run` path ended with

```python
BASE.sys.argv = [str(BASE_PATH), "run", *remainder]
```

but the frozen `sweep.py` never imports `sys`, so the module object has no
`sys` attribute; the line raises `AttributeError` before any row is produced.
`sweep.py:462` calls `parser.parse_args()` with no arguments, which reads the
process-global `sys.argv`. The faithful minimal repair is to set the real
`sys.argv`:

```diff
 from pathlib import Path
 import random
+import sys
@@
-    BASE.sys.argv = [str(BASE_PATH), "run", *remainder]
+    sys.argv = [str(BASE_PATH), "run", *remainder]
     BASE.main()
```

Amended `runner.py` sha256 (recorded post-fix, pre-run):
`3ac8be3d2e0aa63418194e6e39b3fd97d5a82eecbc4e23289f9ca76aadc067b1`. The frozen `selftest` gate passes identically before and
after the fix (baseline `[-2,0,0,0,1,0,0,0,0]`, target `[-1,0,0,0,-1,0,0,0,1]`,
both arms 1 check). No other line of the runner, the sweep, the analyzer, or
the protocol is changed by this amendment.

## Execution provenance

Executed by an OpenCode agent session at the owner's direction on 2026-12-02,
in the detached worktree at freeze commit `941627f5c0`. Conductor coordination
was unavailable during the session (intents/check endpoint returning HTTP 500
despite a healthy /health), which the owner explicitly waived for this work.
