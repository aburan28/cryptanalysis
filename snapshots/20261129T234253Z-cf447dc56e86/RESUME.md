# Resume: six NIST (3,3,3) transfer obligations

## Goal

Complete the six owner-requested obligations: the signed P-224 point map,
end-to-end forward/transpose checks, practical plane-quartic Jacobian
arithmetic and NIST-subgroup retraction, separate P-256 reconstruction,
complexity-changing mechanisms only, and an independent Frobenius-polynomial
certificate. Keep every result `[pcc:unverified]` until independently replayed
and signed.

## Lead / hypothesis

The P-224/P-256 study already has exact 27-element kernels, 64 quotient
level-2 Weil values, descended smooth plane quartics, rational divisor bases,
and an eight-dimensional kernel among Tian's 120 symmetric products. The
remaining bridge should be obtainable by porting the already executed P-192
control architecture in `crypto/research/nist_cover_three_tests_20261116/`:
bitangent contact algebras, normalized even Weil functions, an 8-by-8
good-function change of basis, the saturated 11-equation lift, and explicit
forward/transpose correspondences. The P-192 result is a control and design
source, not evidence for either NIST curve.

## Spec

The active acceptance statement is the queue entry in `docs/ACTIVE.md`, the
six-row continuation table in `requirements.md`, and merged implementation PRs
#2176, #2181, and #2184. Tracker/status PRs #2173, #2178, #2180, #2183, and
#2186 and earlier PRs #2145, #2155, #2159, and #2160 are merged. Implementation
PR #2187 is ready with auto-merge enabled but blocked by the required PCC
storage job's repository AWS credential failure.
The existing fixed inputs are under
`experiments/nist-333-transfer-20261120/artifacts/`; the source report and
failed/partial attempts are `report.md` and `attempts.md`. New code must retain
the curve labels, theta marking, exact field arithmetic, held-out triples,
perturbed-input rejections, and separate certificates for the basis bridge,
signed lift, forward map, transpose map, and both compositions. No timing or
ECDLP speedup claim is in scope for this run.

## State

- Repository: `/workspace/workspace-root/repos/cryptanalysis`
- Branch: `codex/nist-bitangent-recovery-20261129`
- Active implementation PR: #2187 (ready; auto-merge enabled; required PCC
  storage pull fails with `InvalidAccessKeyId`)
- Merged tracking PRs: #2180, #2183, #2186
- Merged implementation PR: #2176 (`82c8f57f`)
- Merged status PR: #2178 (`e3d529ba`)
- Workspace-root pin PRs: #232, #233, #235; #235 merged as workspace
  `96f628a2` and pins cryptanalysis release successor `44202557` through #2184
- Research-control task: `T-NIST-333-TRANSFER-20261129`, blocked, revision 1
- Current implementation head: `76af7e48a`
- Resume tracking commits: `8e4f93e3e`, `c93233bcf`; implementation commits
  `1aa21804d`, `12817cb06`. No scientific target run has started on this
  branch.
- P-224/P-256 symmetric product matrix: rank 112, nullity 8.
- Destination basis bridge: P-256 producer code merged in #2155, exact NIST
  invocation checkpoint-gated; P-224 still lacks the retained marking.
- A hash-bound P-224 marking/descent receipt verifier now requires the
  coordinate matrix, ordered seven-line Aronhold anchors, and all 28 labelled
  source bitangents. It recomputes the labels from syzygetic fingerprints,
  checks both quartics, all transformed bitangents and round trips, Frobenius
  closure, the rational `X=0` bitangent, and a changed-matrix rejection. It
  does not reconstruct the missing receipt. The destination bridge now has a
  P-224 loader that accepts only this verification artifact, rotates `X=0` to
  the bridge's `Z=0` chart, and binds the artifact hash.
- The retained P-256 control now exhaustively audits completions of the first
  four ordered Aronhold anchors among all 28 bitangents: six candidate fifth
  lines form exactly two unordered three-line completions. The retained triple
  is one and a distinct triple is the other. Therefore four anchors plus the
  quartic do not uniquely recover the seven-line marking in this control; no
  P-224 completion census has been run.
- The exact P-256 binary-quartic square-equation, Sylvester-resultant,
  finite-field-root, and direct line-verification engine is now reusable.
  Its refactored P-256 invocation reproduces the retained full certificate
  byte-for-byte (SHA-256 `a4b4acc2f93d32d1fd81d4b1cb230e1a1e15edb7d42aeb7d287ef87b130c3ec6`).
  The P-224 entry point safely preflights the accepted 15-term quartic, cubic
  2-division field, Frobenius closure, and rational `X=0` bitangent. Its
  `--execute` path runs `scripts/checkpoint.sh gate` before loading/factoring
  the target; the real invocation exits 2 on missing upload transport, so no
  P-224 factorization or line census occurred.
- Tian 11-polynomial system: builder and lossless emitter merged in #2155,
  exact P-256 invocation checkpoint-gated.
- Signed destination root/divisor recovery: not yet executed.
- NIST forward/transpose maps and `pi_dagger*pi=[3]`: not yet executed.
- Merged follow-up #2160 adds a supplied-root verifier that requires exact binding,
  eleven zero residuals, curve/noncollinearity checks, good-image and target
  Kummer re-encoding, and a changed-saturation-variable rejection. It leaves
  signed orientation false until a destination group backend distinguishes
  `D` from `-D`.
- Merged follow-up #2160 adds a hash-bound backend verifier for the 27-element kernel,
  both `[3]` compositions, six typed fixtures per direction, and four computed
  mutations. There is intentionally no NIST backend yet.
- The pre-#2187 suite had 49 tests. On #2187, 54 full local tests pass with the
  Flint-only root test skipped in the system interpreter; all six focused
  tests pass in a pinned Flint environment, and hosted exact replay passes all
  55 tests. The retained control still includes an exact
  replay of the retained P-256 marking/descent with Frobenius orbit lengths
  `1,3,3,3,3,3,3,3,3,3`. These are developer/interface checks, not a new
  NIST certificate.
- Hosted PR exact-replay passed on #2187's final head in 2m56s, including the
  P-224 safe preflight, regenerated P-256 theta/full-descent controls, and all
  55 tests. The PCC unit controls pass, but the required PCC gate stops
  before claim verification because the repository Actions AWS credential is
  invalid (`InvalidAccessKeyId`) while pulling storage-backed claim inputs.
- P-224 has a fixed rational contact divisor, generic `[D3-3P1]` encoding, and
  a generated exact Sage `km_large` handoff using `7P1`. Sage is absent, so no
  arithmetic receipt, signed map, or retraction exists.
- The P-224 descent exporter now prints `M`, `B`, and `B^-1` on a future Magma
  run and descends/round-trips retained Aronhold lines when present. The frozen
  theta JSON predates line-coordinate retention, so it fails closed with
  `DESCENDED_ARONHOLD_LINES_UNAVAILABLE`.
- P-256 has a separate non-scalar-Frobenius quartic/descent construction, but
  no admitted exact bridge run or signed map.
- The expected P-224 L-polynomial is recorded. A fail-closed verifier now
  reconstructs it from hash-bound independent counts at degrees 1, 2, and 3,
  but no independent quartic count or torsion certificate exists yet.
- The bounded primary-source mechanism screen found no smaller-field transfer
  or fixed-genus-three complete relation exponent below `1/2`; the executable
  gate rejects the accepted same-field route at exponent 1. This is not an
  absence proof.
- P-192 control in `crypto`: exact forward and transpose fixtures with both
  degree-three compositions, producer-unverified; it is not a NIST result.
- Benchmark gate on base is failing because the repository's AWS Actions
  security token is invalid. No benchmark or performance run is planned.
- Research-KB wrapper has no executable. Primary repository records and the
  connected research ledger were inspected; absence there is not treated as
  evidence of novelty.
- No scientific process is running.
- PR #2187 remains unmerged solely because the required PCC storage pull is
  red; an attempted admin merge was refused by repository rules. Do not weaken
  the gate. Rerun it after the repository AWS credential is repaired.

## Next steps

1. Use the owner-authorized Git checkpoint transport before any exact NIST
   generator or point-count run. The transport publishes timestamped archives
   by fast-forward-only commits under
   `refs/heads/checkpoints/cryptanalysis/codex__nist-bitangent-recovery-20261129`
   and records an executable restore command in `meta.json`.
2. Run `src/p224_bitangent_recovery.py --execute` after checkpoint admission to
   recover and directly verify the unlabelled 28-line set. Then rerun the P-224
   theta/descent producer or supply an equivalent theta-derived discriminator
   to select and order the seven anchors (the first four are not unique in the
   P-256 control), label all 28 lines, pass the hash-bound marking receipt, and
   build its destination
   bridge/system and solve and verify signed roots.
3. Execute the Sage arithmetic handoff and attach the hash-bound NIST
   forward/transpose correspondence backend; exercise exceptional and kernel
   fixtures and both multiplier-three compositions.
4. Run P-256's retained independent non-scalar-Frobenius destination bridge,
   solve a source-image signed root, and attach its correspondence backend.
5. Produce direct P-224 curve counts at degrees 1, 2, and 3 and pass the
   independent Frobenius verifier.
6. Continue complexity work only for smaller-field subgroup-preserving
   transfers or complete relation exponents `<1/2`.

Initial recheck commands after a successful checkpoint gate:

```sh
cd /workspace/workspace-root/repos/cryptanalysis
python3 -m unittest discover -s experiments/nist-333-transfer-20261120/tests -v
python3 tools/prepush_research_gate.py --base origin/main
```

## Runs in flight

None. The admitted exact run completed at head
`5069a6c0281076895c1ba39ca0338a782e54d632` on host `7697cf10c531`:

```sh
SYMPY_GROUND_TYPES=python CHECKPOINT_TRANSPORT=git /tmp/nist-333-p224-20261129-2332/venv/bin/python experiments/nist-333-transfer-20261120/src/p224_bitangent_recovery.py --execute --out experiments/nist-333-transfer-20261120/artifacts/p224_unlabelled_bitangents.json
```

The environment is Python 3.12.14 with the workflow-pinned
`python-flint==0.9.0` (FLINT 3.6.0), `sympy==1.14.0`, and its resolved
`mpmath==1.3.0`, plus `numpy==2.3.5`; the test suite uses the workflow's
`SYMPY_GROUND_TYPES=python`. The first admitted process ran from
`2026-11-29T23:33:29Z` to `23:33:30Z` and exited 1 before factorization because
the base runtime lacked `flint`; its exact transcript is
`/tmp/nist-333-p224-20261129-2332/transcript.log`. A direct install into the
read-only base runtime failed with permission denied, so the retry uses the
isolated environment above. A second process at `23:34:45Z` exited 1 during
module import because that new environment lacked the workflow-pinned SymPy;
its transcript is `transcript-r2.log`. SymPy is now installed at the exact
workflow version. These are environment failures, not mathematical evidence.

The third process ran from `2026-11-29T23:35:32Z` to `23:35:34Z` and exited
0. It produced the 16,778-byte
`artifacts/p224_unlabelled_bitangents.json`, SHA-256
`95f9bb8b111b9a9ac9ce0457e3b04f5116bd2b5af82d027226eec859bbc5bf21`:
27 affine lines, one infinity-chart line, and 28 distinct projective lines.
A separate replay re-evaluated every line on the accepted quartic, obtained
28/28 bitangent checks, confirmed Frobenius closure with exactly one fixed
line, and rebound the quartic hash. The final pinned-environment suite passed
56 tests in 74.298 seconds. The earlier full-suite attempt without NumPy and
without `SYMPY_GROUND_TYPES=python` failed at environment setup and is not
scientific evidence. Exact process transcripts remain under
`/tmp/nist-333-p224-20261129-2332/`.

Capture combined process output, start/finish timestamps, and exit status in
`/tmp/nist-333-p224-20261129-2332/`; collect the exact JSON output from
`experiments/nist-333-transfer-20261120/artifacts/p224_unlabelled_bitangents.json`.
The stop condition is any nonzero exit, checkpoint failure, factorization
failure, count other than 28, or failed direct bitangent verification. After
the process exits, hash and validate the JSON, update this section, and push a
fresh checkpoint before making any claim.

The earlier user-requested exact P-224 bitangent recovery attempt at
`2026-11-29T23:08:57Z` used head `76af7e48ae81ae029055bbce5acaa05d978f1f79`
and command
`python3 experiments/nist-333-transfer-20261120/src/p224_bitangent_recovery.py --execute --out experiments/nist-333-transfer-20261120/artifacts/p224_unlabelled_bitangents.json`.
It exited 2 at `2026-11-29T23:08:59Z` before factorization because checkpoint
transport had no AWS profile, `CHECKPOINT_UPLOAD_TOKEN`, or token file. Raw
stdout/stderr, timestamps, commit, and exit code are in
`/tmp/tmp.H1iiSFj9RU/`; the target artifact is absent. An earlier wrapper-only
attempt exited 127 before launching Python because `/usr/bin/time` is absent.
Do not start the next exact certificate generator until a fresh checkpoint
push and gate succeed. The next open stage is binding these 28 unlabelled lines
to the original theta marking; no signed divisor or correspondence has been
constructed by this run.

At `2026-11-29T23:29Z`, the Git transport's gate, remote archive readback, and
exact worktree restore passed against a disposable bare remote, including a
second fast-forward checkpoint that retained both timestamped snapshots. The owner
explicitly approved replacing the unavailable S3 route with this Git-backed
checkpoint on 2026-11-29. Real checkpoints `39ea660ce` and `d0b6770bb` are on
the remote checkpoint ref; the latter records the first admitted command.

## Stop and success conditions

Stop a stage on any field mismatch, theta-label mismatch, rank below eight,
failed held-out triple, nonzero claimed lift equation, failed saturation
control, exceptional divisor representation without a declared interface,
kernel/subgroup mismatch, or failed composition. Do not infer a signed divisor
from Kummer coordinates alone. Do not call the dual executable until actual
divisor classes are evaluated in both directions and both compositions equal
`[3]` on fixed exact fixtures. Success for the present goal requires committed
reproducible certificates, mutation controls, tests, a source-linked report
and diagram/PDF, and explicit producer-unverified standing. A performance or
ECDLP reduction claim additionally requires a separately authorized measured
comparison and is not part of this run.
