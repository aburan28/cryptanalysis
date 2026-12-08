# Formal Verification & Monograph Suite (`formal_and_monograph/`)

This directory houses the machine-checked proofs, cryptographic verification scripts, JSON proof certificates, and typeset academic monograph for the **Complex Multiplication Notions of Smoothness on NIST P-256** pure-index-calculus campaign.

## Directory Layout

- `proofs/`
  - [`verify_cm_z3.py`](proofs/verify_cm_z3.py): Z3 5.3.3 (`QF_NRA` + `QF_LRA`) proof script (`19/19` checks: `15 UNSAT` theorems + `4 SAT` tightness boundary witnesses) and automated cross-verification runner for `verify_cm_pari.gp`.
  - [`verify_cm_pari.gp`](proofs/verify_cm_pari.gp): PARI/GP 2.17.3 symbolic polynomial & live 256/512-bit NIST P-256 verification suite (`30/30` zero-residual checks).
  - [`cm_certificates.json`](proofs/cm_certificates.json): Machine-generated receipt recording all `49/49` live assertions across Core Theorems 1–10.
- `formal/`
  - [`lakefile.toml`](formal/lakefile.toml), [`lean-toolchain`](formal/lean-toolchain), [`P256CMSmoothness.lean`](formal/P256CMSmoothness.lean), and [`CHECK.md`](formal/CHECK.md): Source-bound zero-`sorry` Lean 4 package (`20` theorem declarations across `CubicKummerDescent.lean`, `WittAndEndomorphisms.lean`, `CMExponentBarriers.lean`, and `EllipticUnitsAndMOV.lean`).
- `paper/`
  - `p256_cm_smoothness_monograph.typ` & `p256_cm_smoothness_monograph.typ`: Self-contained typeset research monograph synthesizing the 6-family taxonomy of CM smoothness notions on NIST P-256, Core Theorems 1–10, real 256/512-bit P-256 arithmetic audits, and pure-IC scaling benchmarks across Tracks 1–5.
