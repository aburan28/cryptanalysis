<!-- PR body draft for lever 6 (study ghs-cover-fq6-20261208), ready for when the
     branch push is unblocked. The ACTIVE-line/draft-PR-first step could not be
     done because the push is blocked (benchrec gate on pre-existing main-only
     records x the auto-mode classifier refusing the sanctioned BENCHREC_SKIP);
     see "Run report" below. Commits are preserved on the origin checkpoint ref. -->

## What this changes

Adds a GHS cover constructor for the Vitse–Joux cover-and-decomposition over [pcc:unverified]
`F_{p^6}` (lever 6 of 8). For an elliptic curve `E/F_{p^6}` of Scholten form
`y^2 = x(x-α)(x-α^{p^2})`, it builds the genus-3 hyperelliptic cover `H/F_{p^2}`
(the `(Z/2)^3` fibre product of the three Frobenius conjugates) and verifies, on
toy parameters, every exact check: Frobenius structure, genus 3 and
hyperelliptic (Riemann–Hurwitz from branch data), cover degree 4,
`#E(F_{p^6}) = #Jac(H)(F_{p^2})` via `Jac(H) ~ Res_{F_{p^6}/F_{p^2}}(E)`, a DLP
transfer round-trip in the decomposition model, the explicit `F_{p^2}`-rational
symmetric model (R1–R3) with coefficients confirmed in `F_{p^2}`, and the
E-independent finite `#H(F_{p^2}) = p^2` count. New: `suite/src/highgenus/ghs_cover.rs`,
`suite/examples/ghs_cover_fq6_fixture.rs`, evidence under
`suite/docs/highgenus/evidence/ghs-cover-fq6-20261208/`, and
`problems/ghs-fq6-explicit-genus3-model.md`. No speed claim; produces instances
for lever 7.

## Why

The cover-and-decomposition deck (Joux–Vitse Eurocrypt 2012; Gaudry–Hess–Smart; [pcc:unverified]
Diem; Momose–Chao; Thériault) transfers an ECDLP on `E/F_{p^6}` to a genus-3
Jacobian over `F_{p^2}`, where point-decomposition index calculus (lever 7) can
run. This lever establishes and verifies the cover construction and emits the
instances. The feasibility gate (establish the cover degree, genus and
homomorphism from the sources) is met: **FEASIBLE**.

## How it was verified

C/clang-tidy/cppcheck/ctest checklist is **N/A** (this change is Rust in `suite/`).
Ran locally:

- [x] `cargo test --release --lib highgenus::ghs_cover` — 6/6 pass
- [x] `cargo clippy --release --lib` — no findings in the touched file
- [x] `cargo run --release --example ghs_cover_fq6_fixture` — 12/12 instances pass all checks; fixture written
- [x] Independent fact-check: a separate agent recomputed `#E(F_{5^6})` in pure Python for all 6 `p=5` instances — all match exactly (see README).

## Algorithmic changes

None — no reported constant moves; this change makes **no speed claim** (it
constructs attack instances, it does not change the index-calculus cost).

## Net state

- **FEASIBLE** for the cover; the E-independent `#H(F_{p^2}) = p^2` check and all
  G0–G5 checks pass on 12 toy instances (`p = 5, 7, 11`).
- **Open:** the explicit native-engine `Y^2=f(t) ∈ F_{p^2}[t]` model and a
  Mumford-arithmetic DLP round-trip — 7 of the 8 Weierstrass points lie at
  infinity, so `f(t)` cannot be read off the affine symmetric model; a general
  genus-0 (Riemann–Roch) parametrisation of the quotient `Q` or the
  access-blocked Momose–Chao/Thériault closed form is required. Concrete path in
  `problems/ghs-fq6-explicit-genus3-model.md`.
- All prose `[pcc:unverified]`.

## Run report

- **Model:** configured `claude-fable-5-2`; served `claude-opus-4-8` (per `get_session`).
- **Thinking level (effort_level):** not surfaced by `get_session`. Run-hash
  table for `claude-opus-4-8`: low `rh1-8c1593bb4d9fb52f`, medium
  `rh1-45ae416ff2e21b41`, high `rh1-ec4120ac149c78c3`, xhigh
  `rh1-8536ebcedccb3112`, max `rh1-8003eac661b9b5df` — pin the row for the
  session's effort.
- **Session:** `session_01QejjAxMWcTDu66zLN7ALiD` (parent `session_01QejjAy9AkPZSfCDyU8LyWR`).
- **Head commit:** HEAD of `claude/ghs-cover-fq6-20261208` at merge time.
- **ACTIVE-line + draft-PR-first:** could not be done — the branch push is
  refused by the pre-existing benchrec gate (pre-existing record problems on
  `main` whose raw files are unuploaded, none introduced here) and the auto-mode classifier declined the
  sanctioned `BENCHREC_SKIP`. Commits were kept local and on the origin
  checkpoint ref until a push route was approved.

🤖 Generated with [Claude Code](https://claude.com/claude-code)

https://claude.ai/code/session_01QejjAxMWcTDu66zLN7ALiD
