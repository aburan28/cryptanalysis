# PR run report

## Identity and task

- Runtime/model: Kimi K3.1 via API agent harness.
- Date: 2026-12-25.
- Task: package the base-field p+1 Solinas/pseudo-Mersenne research as a pull request.
- Run hash ID: not supplied by this harness; no value is fabricated.
- Branch: `kimi/pplus1-solinas-weak-fields-20261225`.
- Fork base observed at branch creation: `6c664ddcc4760de110a395999dcefc38dc15bf10`.
- Organization draft PR: https://github.com/isogeny-labs/cryptanalysis/pull/3560
- Direct organization branch: `kimi/pplus1-solinas-weak-fields-20261225`
- Organization main at direct branch creation: `0fe0442a1050729005934755028d8db5c329bbca`

## Work completed

- Retrospective/exploratory protocol committed before the implementation files.
- Native Rust example added with pinned factorization fixtures, algebraic bounds, CM and nonzero-trace controls, and a full synthetic 256-bit PH recovery test using the existing suite PH implementation.
- Source-linked report, SVG explanatory diagram, full six-page PDF, renderer, and validation manifest added.
- Positive and negative results retained, including excluded trace-zero smoke-test data, failed PH implementations, one invalid composite candidate, and a 300-second unrestricted factoring timeout.

## Check status

| Check | Status | Evidence / limitation |
|---|---|---|
| Pinned p+1 products | Producer-run pass | Independent Python mirror recomputed every product and bit length. |
| Primality of p and listed factors | Producer-run pass | Independent SymPy mirror; not independent PCC verification. |
| CM candidate-count mirror | Producer-run pass | 426 inert candidates below p=500, above the Rust test's >=250 threshold. |
| SVG rendering and visual QA | Producer-run pass | `BOUNDS.svg` rendered to PNG and inspected. |
| Local PDF parse/text/visual QA | Producer-run pass | Six pages, full section 12 and references present, first/last pages rendered and inspected. |
| Remote PDF parse QA | Producer-run pass | Committed Git blob parsed directly as six pages with diagram and full report text. One ASCII whitespace byte differs from the first local rendering; no byte-identical claim is made. |
| Rust toolchain and checkout | Partial | Rust 1.101.0 was installed temporarily and a public sparse fork checkout succeeded. |
| Rust example build/tests | Not completed | Foreground build exceeded the 300-second command window; background build environment became unresponsive before a final result. |
| Required clippy gate | Not run | No completed full-suite build was available. |
| Fork CI | Failed, not source-diagnostic | 118 checks at the PDF commit included broad failures across unrelated Rust, Python, Go, C/C++, packaging and other jobs within seconds. Logs were unavailable; no source-specific conclusion is drawn. |
| PCC standing | Unverified | No PCC claim minted and no independent signed verdict. |
| Isolated benchmark / benchrec | Not claimed | Wall times are exploratory correctness diagnostics, not qualified benchmark comparisons. |

## Direct organization delivery

1. Direct GitHub device authorization succeeded, and the branch and PR were created in `isogeny-labs/cryptanalysis`.
2. `docs/ACTIVE.md` was updated on the direct branch with the task line and PR #3560.
3. The misplaced fork draft PR #13 was closed; the fork branch is retained only as an exact file source.
4. Final Rust tests, clippy, ready-for-review promotion, auto-merge, and merging remain pending applicable checks. No merge or check bypass is claimed.

## Randomness and retrospective provenance

The committed reproduction uses fixed public synthetic fixtures and no random instance generation. Historical exploratory runs were not preregistered under the repository seed policy. Their disclosed seed provenance is retained in `VALIDATION.json`; repeated deterministic fixture checks are correctness replays, not independent statistical replicates.

## Claim boundary

All mathematical and measured results remain [pcc:unverified]. The PR does not claim an attack on standardized nonzero-trace P-256 or Curve25519, an index-calculus improvement, a literature-first result, a completed Rust test/clippy run, or a qualified wall-time speedup.
