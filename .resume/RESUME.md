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
#2176, #2181, #2184, #2187, and #2191. Tracker/status PRs #2173, #2178,
#2180, #2183, and #2186 and earlier PRs #2145, #2155, #2159, and #2160 are
merged. Draft implementation PR #2192 owns the current theta/Weil bridge,
signed-lift, and executable-composition continuation.
The existing fixed inputs are under
`experiments/nist-333-transfer-20261120/artifacts/`; the source report and
failed/partial attempts are `report.md` and `attempts.md`. New code must retain
the curve labels, theta marking, exact field arithmetic, held-out triples,
perturbed-input rejections, and separate certificates for the basis bridge,
signed lift, forward map, transpose map, and both compositions. No timing or
ECDLP speedup claim is in scope for this run. [pcc:unverified]

## State

- Repository: `/workspace/workspace-root/repos/cryptanalysis`
- Branch: `codex/nist-p224-additive-ladder-20261130`
- Draft PR: #2211
- Current implementation head: `d5478d11b`; it adds coordinate-only
  `P,Q,P+Q,2P` source fixtures, a four-system Tian exporter, fail-closed
  Groebner/root import, exact eleven-equation/Kummer/good-image replay, and
  mutation tests. No additive result has run yet on this head.
- Fixture generation exited 0. Retained candidate artifact
  `artifacts/p224_additive_source_fixtures.json` is 16,242 bytes, SHA-256
  `ba474a51272c9733e0a454e3221877128518ac55baaa00e67249adb369e47d00`.
  It verifies every coordinate on P-224, both subgroup memberships, scalar-
  vector independence of `P` and `Q`, and the exact coordinate identities for
  `P+Q` and `2P`. The evaluator input is the encoded coordinates only.
- The first four-test focused run spent 645.291 seconds and passed the exact
  historical system-hash compatibility gate plus two other tests, then found
  one test-only mutation bug: it tried integer addition on a hexadecimal JSON
  coefficient. The control was corrected to replace that encoded coefficient;
  its focused rerun passed in 5.275 seconds. No mathematical or artifact check
  failed. A final full focused replay remains due after the exact artifacts are
  retained.
- The first `emit` attempt exited 1 in 0.870 seconds before theta or Groebner
  work. The exporter compared the compact bridge against the five base input
  hashes before adding the separately retained generic-point-pool hash. The
  binding order now matches the merged verifier: fixtures bind the five base
  inputs, while the bridge binds those five plus
  `p224_generic_quartic_points.json`. A focused six-hash equality check passes.
- The corrected shared exporter exited 0 after approximately eight minutes.
  Retained `artifacts/p224_additive_tian_systems.json` is 40,861 bytes,
  SHA-256 `9279fbae2d33a4a3ca70743f5d2b478e53f8e1807bb8b016e145f15059ac642e`.
  The four exact system hashes are `P=72f74e69...` (byte-compatible digest with
  the merged one-fixture system), `Q=ecbc7fa9...`,
  `P_plus_Q=27380d6e...`, and `two_P=d89fa48c...`; every pivot is zero. The
  four Julia scripts are 824,737--824,828 bytes and remain under the checkpoint
  run directory, with hashes bound by the retained metadata. No Groebner solve
  or root extraction has started yet.
- Exact run directory reserved for this continuation:
  `/tmp/p224-additive-ladder-20261207`.
- Julia/Nemo backend is retained locally at Julia 1.11.7,
  `JULIA_DEPOT_PATH=/tmp/julia-p224/depot`, Nemo 0.57.2, and Groebner.jl
  0.10.12. The previously accepted extractor remains
  `src/p224_basis_root_extract.jl`.
- Tracking PR #2208 auto-merged before source; implementation successor PR #2210 is draft.
- Merged implementation PR: #2206 at merge commit `92665a8bc`; workspace
  PR #240 also merged and pins that exact commit without moving `crypto`.
  [pcc:unverified]
- Merged tracking PRs: #2180, #2183, #2186
- Merged implementation PR: #2176 (`82c8f57f`)
- Merged status PR: #2178 (`e3d529ba`)
- Workspace-root pin PRs: #232, #233, #235; #235 merged as workspace
  `96f628a2` and pins cryptanalysis release successor `44202557` through #2184
- Research-control task: `T-NIST-333-TRANSFER-20261129`, blocked, revision 1
- Historical one-fixture group-law implementation head: `0ef94616c`
- Resume tracking commits: `8e4f93e3e`, `c93233bcf`; implementation commits
  `1aa21804d`, `12817cb06`. No scientific target run has started on this
  branch.
- P-224/P-256 symmetric product matrix: rank 112, nullity 8.
- Destination basis bridge: P-256 producer code merged in #2155. P-224 now
  has all 28 exact unlabelled lines from merged PR #2191, but still lacks the
  retained theta labels and hash-bound marking/descent verification.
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
  The admitted P-224 run recovered 27 affine lines plus the infinity-chart
  line, all 28 direct bitangent checks passed, and the set is Frobenius closed
  with one fixed line. This is unlabelled producer evidence only.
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
- The P-224 descent exporter prints `M`, `B`, and `B^-1` and descends/round-trips
  retained Aronhold lines when present. The current theta JSON predates
  line-coordinate retention, while the merged producer now emits the seven
  lines. The next experiment regenerates that deterministic theta artifact,
  then reconstructs the projective coordinate change and full marking from
  the regenerated seven anchors plus the recovered 28-line set.
- The retained theta artifact was regenerated successfully with the seven
  explicit lines at SHA-256
  `6efda6ea41ce8e544a0c59a88b1f802889b96f131852cb07675d054f94256805`.
  New uncommitted `src/p224_marking_recovery.py` enumerates compatible ordered
  four-line projective frames, rejects candidates on exact quartic probes and
  full pullback proportionality, transports all 28 lines, and assigns labels
  by seven-anchor syzygetic fingerprints. Its three focused interface tests
  pass. The exact P-224 recovery has not run yet.
- The first exact recovery attempt was manually censored after 6m45s at
  99.9% of one CPU and about 50 MiB RSS. The traceback showed it was still in
  the 3,276 exact syzygetic rank tests because those base-field contacts had
  been unnecessarily embedded into the degree-six theta field. It produced no
  artifact and is a cost/implementation observation, not mathematical
  evidence. The implementation now performs contact and syzygy enumeration in
  the native cubic field `F_(p^3)`, embeds only candidate coordinate matrices
  into the degree-six field, and emits deterministic stage counters.
- The second exact attempt reached the new stage counter in 17.876s: 28
  contacts, 1,260 syzygetic triples, and 5,040 compatible unordered frames
  (120,960 ordered frames). It was manually censored before 10,000 frames
  because candidate probes still embedded every matrix into the degree-six
  field. Inspection confirmed every regenerated theta-quartic coefficient has
  zero quadratic component, so the full source quartic, probes, and exact
  pullback comparison now run natively in `F_(p^3)`; only the unique surviving
  matrix is embedded for the fail-closed receipt verifier.
- The third exact attempt exited 0. The search tested all 120,960 compatible
  ordered frames; six passed the cheap probes and exactly one passed full
  quartic pullback proportionality. The search stage reported 597.838s at
  120,000 frames. It matched recovered line indices `[0,14,24,9]`, labelled
  all 28 lines, obtained Frobenius orbit lengths
  `[1,3,3,3,3,3,3,3,3,3]`, enumerated two completions of the first four
  anchors, passed 28 coordinate round trips, and rejected the changed matrix.
  Artifact `artifacts/p224_marking_recovery.json` is 61,388 bytes with SHA-256
  `674a34c4e89d8780edafeb8b99329962fe6cb1f06cef5f685c9c1d4640321254`.
  This remains producer-unverified marking recovery; the separate persisted
  receipt verifier subsequently exited 0 and wrote
  `artifacts/p224_marking_descent_verification.json`, 54,902 bytes, SHA-256
  `36b377107a9adf5be4d00d6e72f27832824a593e26a0de8b46c783aa41f02ca7`.
  It independently recomputed 28 source and 28 descended bitangent checks, 28
  coordinate round trips, labels, two Aronhold completions, Frobenius orbit
  lengths `[1,3,3,3,3,3,3,3,3,3]`, canonical rational characteristic
  `111111`, and the changed-matrix rejection. Standing remains
  producer-unverified. The next admitted command is the P-224 destination
  Weil-basis bridge using this exact verification artifact.
- The first P-224 bridge invocation exited 1 during origin torsion
  normalization with `IndexError` in `EvenKummer.even_point`: the bridge had
  retained paths only for basis codes `0..7`, while P-224's canonical
  characteristic `111111` requires auxiliary even translations such as codes
  8, 10, and 17. No bridge artifact was written. The implementation now builds
  those deterministic auxiliary paths lazily while retaining the eight basis
  paths in the certificate. A focused regression exercises an out-of-basis
  even code for delta 63; all 13 destination-bridge unit tests pass. This is an
  implementation defect/fix, not mathematical evidence.
- The second bridge invocation passed auxiliary-path construction but exited 1
  at the first theta-null signed-sum identity. Diagnosis found that the bridge
  used `quotient["factors"]` as individual theta constants even though the
  theta producer records six characteristic-dependent formal root squares in
  `quotient["u"]`; only even-exponent products may omit explicit root choices.
  The bridge now resolves one coherent exact square root for each basis value
  and multiplies the corresponding roots into all 64 constants. The signed-root
  replay uses the same helper. A finite-field regression checks all 64 squared
  constants against their factor/root-square definition. This retry has not
  run yet and may still reject if the deterministic root signs do not satisfy
  the retained theta convention.
- The third bridge invocation passed the theta-null identities, origin/torsion
  normalization, and auxiliary paths, then exited 1 after about 12m38s on the
  first training triple. `good_values` attempted to unpack each element of the
  120-entry dense kernel rows as an `(index, coefficient)` pair. Both P-224 and
  P-256 loaders intentionally return dense rows, and `LiftSystem` already uses
  that representation correctly. `good_values` now enumerates the dense row
  and skips zero coefficients; a focused exact finite-field regression binds
  this interface. No bridge artifact was written, and the elapsed work is an
  implementation-cost observation only.
- The fourth bridge invocation exited 0 after approximately 17 minutes and
  wrote `artifacts/p224_destination_weil_bridge.json`, 594,013 bytes, SHA-256
  `b2623942e17089d0e3df19bb6f475ceebcfe55fcd079b920d1cdcaa0faec29bd`.
  It reports rank 8, 64 torsion checks, four path-order checks, 64 normal-group
  checks, eight Heisenberg checks, eight training triples, sixteen held-out
  triples, and the changed-matrix rejection. Standing is producer-unverified.
  Repository policy forbids committing this JSON because it exceeds 64 KiB;
  the next code change replaces each verbose deterministic row with its support
  indices and SHA-256 digest. The signed-lift verifier will reconstruct the
  omitted row from the bound inputs and reject a digest mismatch. The raw file
  remains local until that compact derivative is produced and checked.
- The hash-bound compact derivative is now the retained bridge artifact:
  50,703 bytes, SHA-256
  `972c33b39cac3ced835ffdba10a47b97b7ebe986a183d4a16b599aa859c78a32`.
  All non-row fields match the successful raw certificate; each of the 8
  training and 16 held-out rows retains its support indices and the SHA-256 of
  the canonical verbose points/divisor/Kummer/good row. New signed-lift code
  supports P-224's cubic-over-quadratic tower, reconstructs every compact row
  from the bound target, and rejects a row-digest mismatch before qualifying
  Tian's eleven-polynomial system. Seventeen focused bridge/lift unit tests
  pass. The exact signed-lift system replay has not yet run.
- The exact signed-lift replay exited 0 after roughly 18 minutes and wrote
  `artifacts/p224_signed_lift_system.json`, 11,037 bytes, SHA-256
  `7f68d5a2d406b84dd2ccb62bc4ff00a49d86e4577a7c06f7f13c9a4e29f80034`.
  It reconstructed and hash-checked the compact bridge rows, passed 304 exact
  equation/value checks, 16 perturbed-image rejections, and three saturation
  checks. The shared polynomial hash is
  `aeb5ead16f8490c87f1368eeee3c7fd0a0ba11ad543e9b0f466419d1ed46603c`;
  the source-image eleven-polynomial hash is
  `4a4be8a85beb6ef6bfa16961bccb695fef75c9d474108a3262ed7f04e0697bb6`.
  The source fixture explicitly has `roots_computed=false` and
  `signed_divisor_constructed=false`. The next obligation is an exact root
  solve over the bound degree-six field, followed by the supplied-root
  verifier; system qualification alone does not construct the map.
- Two exact large-prime Groebner formulations were constructed and exercised
  against that retained system. `src/p224_signed_root_groebner.py` derives the
  primitive element `a=z+u`, proves its degree-six relation, regenerates the
  ordered eleven-polynomial digest
  `4a4be8a85beb6ef6bfa16961bccb695fef75c9d474108a3262ed7f04e0697bb6`,
  and exports it to Singular as `(ZZ/p)[a]/(m(a))` without reducing the P-224
  prime. `src/p224_symmetric_divisor_groebner.py` replaces the ordered points
  by `U=X^3-s1*X^2+s2*X-s3` and `V=v0+v1*X+v2*X^2`, rewrites all good
  functions by exact trace identities, and uses
  `omega^2=v2^2*disc(U)` for saturation. On a known destination triple all
  eight rewritten good functions matched and all eleven equations vanished;
  its system digest is
  `2db0828967375a96c332041d75bc97b4b0c27882feae1fad292fa090c010e050`.
- Neither Groebner formulation produced a basis or root on this executor.
  The first ordered run was censored after 4,021 observed seconds and
  10,367,076 KiB peak observed RSS when the relocated Singular package was
  found not to load its installed `p_Procs_FieldGeneral.so`. A corrected
  ordered retry reproduced the same trajectory for 600 seconds and was
  censored at 4,434,276 KiB observed RSS. The S3-quotiented divisor run was
  censored after 1,133 observed seconds at 14,538,592 KiB observed RSS when
  available memory crossed below the declared 3 GiB safety boundary. Compact
  artifact `artifacts/p224_signed_root_groebner_attempts.json` binds both
  exported scripts, systems, exact field model, control, and censored resource
  observations. These are measured negative backend results only: no basis,
  source root, signed divisor, composition, or DLP speedup is claimed.
- A third exact backend keeps `F_(p^6)` as the coefficient field rather than
  an eighth polynomial variable: Julia 1.11.7, Nemo 0.57.2, and Groebner.jl
  0.10.12's generic-field F4 path. An exported known-root control on retained
  support indices `[0,3,11]` passed all eleven equations in this identical
  field encoding (system SHA-256
  `c30c08a654cccd5e93bb6bc9261be52dff64ce9b612ae3ea40d506093f2374b2`).
  The hash-bound source system then completed in 377.439 seconds at
  2,112,528 KiB peak observed RSS and returned the reduced basis `[1]`.
  Therefore the retained source `good` image has no preimage under the
  exported Tian system; this is not an exporter/coefficient failure. The
  current 8-by-8 bridge was fit and held out only on special bitangent-contact
  triples, so it is not established as the global destination bridge.
- Deterministic Nemo line intersections generated 32 ordinary points on the
  accepted P-224 quartic. Python re-import through the proved primitive-field
  isomorphism passed 32 direct quartic-incidence checks. Retained artifact
  `artifacts/p224_generic_quartic_points.json` is 58,000 bytes, SHA-256
  `56e425a455e5ef3e669fa43e78759ac65da6dd78cbd41574eccba8e99346f2bf`.
  The bridge builder now uses these generic points for P-224 training and
  held-out rows, records the row source and separate fit-pool count, and the
  signed-lift replay binds the new point artifact. The next admitted exact run
  refits the bridge on generic triples; the old bridge/source system is now a
  negative control, not accepted destination evidence.
- The exact generic-point bridge refit exited 0 after approximately 17
  minutes. It obtained rank 8 from eight generic triples and passed sixteen
  distinct generic held-out triples. The retained compact bridge is 50,883
  bytes, SHA-256
  `84e735cbe747a38d2948f810051eb6faaa921412f84bc07ea3f294376d768c84`;
  it records `row_point_source=generic-quartic-points-v1`, a 32-point fit
  pool, and the separate 54-point contact pool. Standing remains
  producer-unverified. The old special-contact bridge SHA-256
  `972c33b39cac3ced835ffdba10a47b97b7ebe986a183d4a16b599aa859c78a32`
  and its unit-ideal source result are retained only as negative controls.
  The next admitted run regenerates Tian's signed-lift system against this
  corrected generic bridge before any new source root claim.
- That corrected signed-lift replay has now exited 0. The retained compact
  system is 11,145 bytes, SHA-256
  `208b3acf4bac17eaf0d729e302764b128994c763836f05651e91390f46e4b901`;
  it binds bridge SHA-256
  `84e735cbe747a38d2948f810051eb6faaa921412f84bc07ea3f294376d768c84`,
  passed 304 exact equation/value checks, sixteen held-out perturbation
  rejections, and three saturation checks. Crucially, its source-image
  eleven-polynomial digest is still exactly
  `4a4be8a85beb6ef6bfa16961bccb695fef75c9d474108a3262ed7f04e0697bb6`.
  Thus generic interpolation confirms the same destination bridge but does
  not change the Julia `[1]` result. The next exact obligation is upstream:
  audit the quotient-Weil/theta-null normalization and coherent signed-root
  choices used to form the source Kummer image before attempting another
  expensive Groebner solve. No source divisor, composition, or speedup is
  claimed.
- The upstream audit found an executable normal-Weil basis mismatch:
  `normalized_theta_constants` multiplied each characteristic by the
  appropriate monomial in the six coherent square roots, while
  `quotient_weil_values` omitted that same monomial. The source Kummer image
  and destination bridge were therefore expressed in different normalized
  bases. The shared finite-field layer now resolves and applies the identical
  root factors in both paths. Twenty-three focused finite-field/bridge tests
  pass in 628.549 seconds, including an exact regression over the real P-224
  degree-six field and the selected-kernel fiber check. This is a code-level
  diagnosis only until the signed system is regenerated and its exact ideal
  is solved.
- The corrected signed-lift replay then exited 0 after its full generic-row
  qualification pass. The retained artifact is 11,142 bytes, SHA-256
  `f37529e5fccbf64cdc50e316e6a4669f49bc84648c30d0a65dbf2190308d39f1`;
  it again passed 304 exact equation/value checks, sixteen perturbed-image
  rejections, and three saturation checks. Its source-image system digest is
  now `72f74e6907f0b7bc7a7d55b9b1686064e78225093087690d4a8128f5ffa96832`,
  replacing the unit-ideal negative control `4a4be8a8...`. This establishes
  that the omitted root factors materially changed the exact ideal, but it
  does not establish nonemptiness; the next admitted run exports this exact
  digest to the validated Julia/Nemo/Groebner coefficient-field backend.
- The corrected hash-bound Julia export then passed its known-divisor control
  and the source solve completed in 445.053498 seconds with a 17-element
  non-unit degrevlex basis, SHA-256
  `be39d1d329d1326fe44c7ea02da809d2ab9019dfc28cfc5603820d5efe0aa177`.
  Peak RSS observed by periodic process samples was 1,836,732 KiB. This is the
  first exact evidence that the root-normalized source Tian ideal is nonempty;
  it also confirms that the historical `[1]` result diagnosed a normalization
  bug rather than failure of the accepted quartic/bridge. A divisor root has
  not yet been extracted. The next admitted run requests a lexicographic basis
  for triangularization, then feeds one exact root to the supplied verifier.
- A direct lexicographic F4 retry was censored after 1,200 observed seconds at
  2,667,512 KiB peak observed RSS; it remained CPU-bound but was inferior to
  quotient-algebra extraction from the completed basis. The multiplication
  algebra has exact dimension 12. Every tested separating characteristic
  polynomial factored as six irreducible quadratics over `F_(p^6)`. Passing
  to the unique quadratic extension split it into twelve distinct roots.
  All twelve tuples vanish on the 17-element basis and form exactly two
  descended divisor orbits with six point orderings each. Compact selected-
  root artifact `artifacts/p224_signed_root.json` is 13,919 bytes, SHA-256
  `460aad788b1e6242c8f192a1f27235dd0e3827ea80775fc4ace1a8de43096639`;
  the extraction transcript SHA-256 is
  `7dc1a3b11478c331dd4cdd59ff8df6b9f216bbf32efbd9c941b452abab5876c2`.
  The next exact obligation is replay through the original eleven equations,
  descended divisor construction, and destination Kummer re-encoding.
- That independent replay exited 0. Retained
  `artifacts/p224_signed_root_verification.json` is 5,615 bytes, SHA-256
  `9074f68286af4e7c2a04a3461a548303559cc8c3b4bc64960fb55686e7ebc82e`.
  It verifies all eleven original Tian equations, three quartic incidences,
  distinct noncollinear support, descent of the effective degree-three
  divisor to `F_(p^6)`, exact good-image recovery, exact destination Kummer
  re-encoding, and changed-`t` rejection. This completes an effective divisor
  lift for the fixed generic source fixture, but not its sign: the artifact
  retains `signed_orientation_verified=false`. Global map evaluation,
  exceptional charts, destination group arithmetic, and executable
  `pi^dagger*pi=[3]` remain open.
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

## Next steps

1. Push a fresh Git checkpoint for branch
   `codex/nist-p224-additive-ladder-20261130`, then require
   `scripts/checkpoint.sh gate` to pass.
2. Generate and test the coordinate-only source fixture artifact:

```sh
python3 experiments/nist-333-transfer-20261120/src/p224_additive_ladder.py fixtures \
  --out experiments/nist-333-transfer-20261120/artifacts/p224_additive_source_fixtures.json
python3 -m unittest experiments/nist-333-transfer-20261120/tests/test_p224_additive_ladder.py -v
```
3. Emit four hash-bound Julia systems into the reserved run directory:

```sh
python3 experiments/nist-333-transfer-20261120/src/p224_additive_ladder.py emit \
  --bridge experiments/nist-333-transfer-20261120/artifacts/p224_destination_weil_bridge.json \
  --fixtures experiments/nist-333-transfer-20261120/artifacts/p224_additive_source_fixtures.json \
  --run-dir /tmp/p224-additive-ladder-20261207 \
  --metadata-out experiments/nist-333-transfer-20261120/artifacts/p224_additive_tian_systems.json
```
4. For each slug `p`, `q`, `p_plus_q`, and `two_p`, run the emitted Julia
   program with `JULIA_DEPOT_PATH=/tmp/julia-p224/depot`, retain stdout/stderr
   as `<slug>.gb.log`, and then run
   `src/p224_basis_root_extract.jl <slug>.basis.txt` into
   `<slug>.roots.log`. Stop on nonzero exit, `[1]`, quotient dimension other
   than 12, root count other than 12, or anything other than two six-element
   divisor orbits.
5. Import all four roots through the original eleven equations and both
   Kummer/good-image encodings. Then execute exact Khuri--Makdisi sign
   selection and require `forward(P+Q)=forward(P)+forward(Q)` and
   `forward(2P)=2*forward(P)`, with the second chart and mutation controls.
6. Only after that fixture certificate passes, proceed to interpolation,
   exceptional-point coverage, the transpose, and executable
   `pi^dagger*pi=[3]`. P-256 remains a separate later path.

## Runs in flight

None. The first theta-regeneration attempt on 2026-11-30 used the pinned
Python 3.12.14 environment without `SYMPY_GROUND_TYPES=python` and exited 1
inside SymPy's FLINT conversion before theta construction. It wrote no output
artifact. This is the already-documented ground-type environment mismatch,
not mathematical evidence. The next admitted command adds the workflow-pinned
`SYMPY_GROUND_TYPES=python` setting and writes only to
`/tmp/p224-theta-bridge.Znlz5B/p224_finite_field_theta.json` before any retained
artifact is changed.

The corrected isolated retry exited 0 in 26.85 seconds and wrote
`/tmp/p224-theta-bridge.Znlz5B/p224_finite_field_theta.json`, SHA-256
`42969f9ca6455d7ddfc25902e3f578b511eef79f5d0f05992f23aaeb00b68eb0`.
It retained seven explicit Aronhold lines, passed all seven direct bitangent
checks, and reproduced every field of the prior artifact except elapsed time
and the newly added `curve` and `aronhold_lines` fields. Counts remain 27
kernel elements, 28 odd theta zeros, 36 nonzero even theta values, and 15
quartic terms. This is producer-unverified deterministic regeneration. The
next run writes the same producer output to the retained artifact path, after
this result is checkpointed.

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

## Executed destination group law, 2026-11-30

`src/p224_jacobian_km.py` now implements the maintained Khuri–Makdisi large
model directly over the retained P-224 `F_(p^6)` coefficient field. For the
canonical origin divisor `(u0,v0)`, the conic
`Y*Z-homogenize(v0,2)` intersects the quartic in that degree-three divisor and
a coprime degree-five residual. Thus `D3+R5` is an explicit effective
degree-eight representative of `[D3-D_origin]`; both its section space and the
zero/base space have rank 14 inside `V3` of dimension 22, with `V6` dimension
46.

The retained exact run completed with no process in flight. Artifact
`artifacts/p224_jacobian_km.json` is 2,720 bytes, SHA-256
`7ae8c8ce25af2fd15031b96b4cc091fb9efa41d3131eace2a34501092a154928`.
All checks pass: zero/self, point/self, point nonzero, generic point distinct
from its negative, left identity, inverse sum, and doubling rank. Measured
wall times in the pure-Python reference backend were 4.908188 s for context
construction, 1.024337 s for model setup, 205.047403 s for negation,
379.832687 s for doubling, 414.022387 s for inverse addition, 199.554475 s
for identity addition, and 1,874.264514 s total including six exact
divisor-class comparisons. These timings are construction diagnostics, not a
DLP or speedup benchmark. [pcc:unverified]

Four focused backend tests pass in 9.116 s. The result remains
producer-unverified and explicitly sets `signed_orientation_verified=false`
and `polarized_dual_composition_verified=false`. The source-side sign, second
Tian divisor orbit as group inverse, global interpolation, exceptional fibers,
transpose, retraction, and `pi^dagger*pi=[3]` are open. A fresh Git checkpoint
was pushed at
`snapshots/20261130T185546Z-0ef94616c5df/`, remote checkpoint commit
`4af2322098ebc8b3ede426318d9d152a39778476`.

After the ledger/protocol updates, the affected suite passed 35 tests in
602.950 seconds. The first full-suite replay found one stale handoff test: it
still required `MARKING_INPUT_UNAVAILABLE` even though the regenerated theta
artifact now retains all seven Aronhold lines. The test was corrected to
require `aronholdLines`, `descendedAronholdLines`, and the coordinate
round-trip markers and to reject both old unavailable markers; its focused
run passed in 0.049 seconds. The final complete replay passed 71 tests in
606.965 seconds with one expected skip for the optional `python-flint` backend
absent from the base runtime. No mathematical or artifact check failed.

The latest pre-test Git checkpoint is
`snapshots/20261130T194413Z-0ef94616c5df/`, remote checkpoint commit
`0bd7592888e6696aa4a3562d13ba7becb65a084a`.

## Signed-orientation continuation, 2026-11-30

The next exact question is whether the two six-permutation Tian root orbits
represent opposite classes in the accepted P-224 quartic Jacobian.  The
previous extraction inputs still exist locally as
`/tmp/p224_signed_root_corrected_basis.txt` (77,917 bytes) and
`/tmp/p224_signed_root_extraction.log` (61,118 bytes); their hashes are bound
by `artifacts/p224_signed_root.json`.  The retained generator reproduced that
artifact byte-for-byte at SHA-256 `460aad788b1e6242c8f192a1f27235dd0e3827ea80775fc4ace1a8de43096639`
and wrote the separate 13,141-byte
`artifacts/p224_signed_divisor_orbits.json` at SHA-256
`bbfcb01024feb450162a10105fc704f70d5d898556e0525ddb95f038731b3918`.
It retains one descended divisor representative and the six ordered-root
indices for each orbit without invalidating the earlier root verification.

The next admitted deterministic commands, after this checkpoint, are:

```sh
python3 experiments/nist-333-transfer-20261120/src/p224_signed_root_artifact.py \
  --bridge experiments/nist-333-transfer-20261120/artifacts/p224_destination_weil_bridge.json \
  --qualified-system experiments/nist-333-transfer-20261120/artifacts/p224_signed_lift_system.json \
  --basis /tmp/p224_signed_root_corrected_basis.txt \
  --transcript /tmp/p224_signed_root_extraction.log \
  --out /tmp/p224_signed_root_with_orbits.json
```

The admitted exact orientation command is now:

```sh
python3 experiments/nist-333-transfer-20261120/src/p224_signed_orientation.py \
  --progress \
  --out experiments/nist-333-transfer-20261120/artifacts/p224_signed_orientation.json
```

It will build both degree-eight
Khuri--Makdisi representatives with the same canonical origin and test
`class(orbit_2) = -class(orbit_1)`.  Controls are self-equality, each class
nonzero, a changed divisor coefficient rejection, and the existing root and
bridge hashes.  Stop on a changed pre-existing digest, a failed divisor
descent/incidence check, a rank other than 14, or a failed inverse equality.
Success verifies only the destination-group relation between the two orbits;
matching that sign to a source point and `pi^dagger*pi=[3]` remain separate.
[pcc:unverified]

The exact orientation run exited 0. It initialized the model in 0.815921 s,
replayed the selected-orbit negation in 193.261910 s, and proved exact class
equality with the second orbit in 130.487868 s. Total wall time was
334.243650 s. Every binding, incidence, rank, prior-matrix replay, and changed-
coefficient control passed. Retained
`artifacts/p224_signed_orientation.json` is 2,779 bytes with SHA-256
`d65b5be555ccd27f79015e1a6e1292bb14c9659a26d56d5c9dfce228c32456c6`.
This verifies the destination-group inverse relation and fixes the selected
fixture convention only. The next admitted run regenerates
`artifacts/p224_point_map_status.json` so the aggregate ledger consumes the
new certificate; its Kummer evaluation is expected to take about 15 minutes.
[pcc:unverified]

That aggregate replay exited 0 in 884.203564 seconds. It retained marking
count 28, bridge rank 8, generic divisor and destination group-law checks,
and now binds both new artifact hashes while reporting the signed inverse
relation true. The 4,582-byte
`artifacts/p224_point_map_status.json` has SHA-256
`054a6c31523ace8f116763fcf6a5f2e23fe4e2eff975c07b88f1010bb086d6ac`.
Executable dual composition remains false. Next regenerate the quick aggregate
and assessment JSON files, then run focused and complete test suites.

The aggregate and assessment generators exited 0. Eight focused orientation,
point-map, and Jacobian tests passed in 4.368 seconds. The prior hosted exact
replay had no assertion failure: GitHub canceled it at the workflow's 15-minute
job limit after setup plus the expanding exact suite. This branch raises only
`.github/workflows/nist-333-transfer.yml` to 30 minutes. The next admitted run
is the complete local NIST genus-three suite; one optional python-flint test is
expected to skip in the base interpreter.

The complete local suite passed 74 tests in 622.847 seconds with exactly that
one expected skip. Both long P-224 quotient Kummer/root-normalization tests,
the new two-orbit certificate, aggregate status, and all retained P-224/P-256
controls passed. No process is in flight. Next run static/JSON/prepush checks,
commit and push PR #2208, then inspect its hosted 30-minute replay.

## Additive-ladder continuation, 2026-12-07

Branch `codex/nist-p224-additive-ladder-20261130`, draft PR #2211, retained
checkpoint `snapshots/20261207T023837Z-4670d9517ad7/`.  Four exact Tian
systems for coordinate-only fixtures `P`, `Q`, `P_plus_Q`, and `two_P` were
solved with Julia 1.11.7, Nemo 0.57.2, and Groebner 0.10.12 in
`/tmp/p224-additive-ladder-20261207`.  The Groebner runs exited 0 with basis
length 17 and took 410.013029, 477.588233, 566.093676, and 520.017613 seconds,
respectively.  Every extracted quotient dimension and root count is 12.

Root extraction stdout and stderr must remain separate: merging them lets the
one-time generic-field warning split a `ROOT[7]` record, which the importer
correctly rejects.  The clean stdout transcript hashes are:

- `p.roots.log`: `f125f144928ec056c43a17df0de66d52f351a67999e275255fb945aa12b37d00`
- `q.roots.log`: `4f007e3b203f2e5cfa330356dec6ac2cdf417958c2303bff054074f238b8d809`
- `p_plus_q.roots.log`: `1941f0ba08abf22623341d68a10b7843cd9dc97f6e03ab15af720abccffeed66`
- `two_p.roots.log`: `d5b9a45888d90eafcefcd7b88d28f7f9a7652290f908873bb91e93c2ea3a5a7c`

The fail-closed importer then exited 0 after checking every one of the 48
roots against all 11 original equations, curve incidence, quadratic descent,
good-image re-encoding, destination Kummer re-encoding, and two distinct
six-permutation divisor orbits per fixture.  The retained artifact hashes are
`P=9f428e22deb85b793f998a1429451070496749a494cb1bb18cdb1056c3e0279e`,
`Q=717fb0f4fc169d4b8a3039422b6b97d55c6188f82fd0c96ee022d52b33af5f94`,
`P_plus_Q=ca0a994aaccc2c5120ece15ea413e5f079d41c20f256204b67e45d4b4e01dd59`,
and `two_P=2abd0bcc451e7e9a0ae825cd042a4095612f6a2dee4544edd5373041c83cfdd2`.
The two new additive-verifier mutation/scope tests pass.  Commit, push, and
checkpoint these inputs before running:

```sh
python3 experiments/nist-333-transfer-20261120/src/p224_additive_verify.py \
  --progress \
  --out experiments/nist-333-transfer-20261120/artifacts/p224_additive_ladder.json
```

That exact run retains the existing `P` sign convention, doubles it to select
the unique `two_P` divisor, and adds it to both `Q` signs to require exactly
one compatible `P_plus_Q` sign pair.  Stop on any input hash/check failure,
divisor incidence failure, rank other than 14, non-unique doubling match, or
non-unique additive sign pair.  Even on success this is a four-fixture generic
ladder, not global interpolation, exceptional-fiber coverage, a transpose,
`pi^dagger*pi=[3]`, or a complexity reduction. [pcc:unverified]

The exact additive destination run exited 0 and retained the 6,931-byte
`artifacts/p224_additive_ladder.json` at SHA-256
`741f9d6f852ff767716841e7800dc72a89eabe5524887882596d8c3abb5cd172`.
All eight effective divisors pass accepted-quartic incidence and rank-14
large-model encoding. Doubling `P` took 329.043479 s and matched exactly one
`two_P` sign. Adding `P` to the two `Q` signs took 326.540167 s and 320.082802
s; 678.914198 s of class-equality checks left exactly one compatible
`(Q,P_plus_Q)` pair. Total wall time was 1674.613709 s. All ten certificate
checks pass, while global map, exceptional-fiber, polarized-dual-composition,
and complexity-reduction flags remain false. Freeze and checkpoint this
artifact before regenerating the aggregate point-map, follow-on, and assessment
artifacts. [pcc:unverified]

The checkpointed aggregate replay exited 0 in 746.213770 s. The updated
5,458-byte `p224_point_map_status.json` has SHA-256
`0079bd48265b99fb5ae5a0f8a1a7994eac2ec7cd3c31eaf9c57e77ee0d5ae3a1`;
its original Kummer collision, three kernel-generator collapses, and transverse
control still pass, and it now hash-binds all ten additive-ladder checks.
`follow_on_status.json` and `assessment.json` were regenerated with no closed
owner item and executable dual composition still false. The source report,
requirements, protocols, attempt ledger, DOT/SVG/PNG, and `REPORT.pdf` now
describe four-fixture additivity while retaining the global/exceptional/
transpose blockers. Next run focused and complete tests, static/JSON/prepush
checks, then commit and push the integration update. [pcc:unverified]

The complete additive file passed 7 tests in 636.181 seconds. The full local
NIST genus-three suite then passed 81 tests in 1239.511 seconds with exactly
one expected skip for the optional `python-flint` exact-replay backend. No
mathematical, artifact-binding, scope, mutation, Kummer, P-224, or P-256
control failed. Next run repository static/prepush checks, commit this final
resume record, push/checkpoint, and inspect draft PR #2211. [pcc:unverified]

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
