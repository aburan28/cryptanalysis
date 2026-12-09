# Generic symmetric cryptanalysis — work-package status note

**Provenance:** the plan document this file was named for
(`docs/plans/2026-11-21-generic-symmetric-cryptanalysis.md`, dated
2026-11-21) was **never committed** — `git log --all --` on this path is
empty. Two module headers cite it as their work-package source:

- `suite/src/cryptanalysis/sym_ir/mod.rs:1-8` — "Work package WP0 ...
  (section 2.1)": a structural intermediate representation describing a block
  cipher, permutation or hash compression function as a list of rounds, each a
  list of layers (S-box layer, GF(2)-linear layer, bit permutation, ARX word
  operations, round-key addition, constant addition), plus a round-key
  schedule.
- `suite/src/cryptanalysis/sym_techniques/mod.rs:1-8` — "work packages
  WP1–WP5 ... section 2.2": the technique library — the applicability rules,
  the common `Technique` trait and the `TechniqueResult` row shared by every
  technique.

This note is the honest reconstruction: it records what those citations tell
us the work packages were and their realized state as of 2026-12-07. It is
**not** a recovered original — the plan text is gone, and nothing here should
be read as quoting it.

## Realized state (2026-12-07)

| WP | Scope (from the citations) | State |
|----|----------------------------|-------|
| WP0 | `sym_ir` structural IR + checked primitive descriptions | Implemented — 22 checked primitive descriptions (`sym_ir/mod.rs`, `sym_ir/primitives/`) |
| WP1–WP5 | Technique library: common `Technique` trait, `TechniqueResult`, applicability rules, registered techniques | Implemented — 19 `TechniqueId` variants (`sym_techniques/mod.rs`), 16 registered in `wp_techniques()` (`sym_techniques/panel.rs`); per-technique modules under `sym_techniques/` (trails, integral, arx, hash sub-libraries; algebraic/XSL added 2026-12-08) |
| WP1–WP5 | Technique library: common `Technique` trait, `TechniqueResult`, applicability rules, registered techniques | Implemented — 19 `TechniqueId` variants (`sym_techniques/mod.rs:44-84`), 16 registered in `wp_techniques()` (`sym_techniques/panel.rs:1499-1518`); per-technique modules under `sym_techniques/` (trails, integral, arx, slide, hash sub-libraries) |

## Known remaining gaps (recorded so this pointer is not read as "complete")

Recorded in `docs/DEFERRED.md` D-9 and in the feature-expansion backlog:

- Technique panel gaps: slide, distance,
  cube/interpolation, conditional-differential, rotation-symmetric, bounce,
  invariant-subspace, generic truncated-differential. (Algebraic/linearisation
  (XSL) landed 2026-12-08 as `sym_techniques/algebraic.rs` — the structural
  degree-bound screen, `TechniqueId::AlgebraicXsl`; slide landed separately in
  #2518.)
- Cipher registry coverage: **complete** — every cipher module in
  `suite/src/symmetric/` is a registered `sym_ir` Primitive (PRs #2502–#2531,
  pending merge; the 5 non-cipher modules — `aes_cbc`, `cmac`, `pmac`,
  `visualize`, `mod` — are modes/MACs/utilities, outside the registry's
  block-cipher scope).
- Technique panel gaps: distance, algebraic/linearisation (XSL),
  cube/interpolation, conditional-differential, rotation-symmetric, bounce,
  invariant-subspace, generic truncated-differential. (Slide landed
  2026-12-08: `sym_techniques/slide.rs` + `TechniqueId::Slide`.)
- Cipher registry coverage: `cipher_registry.rs` registers ~35 of the 47
  implemented ciphers in `suite/src/symmetric/`.
- The AES-specific deferred attacks (MILP/SAT trail search, Demirci-Selçuk
  7R MITM, mixture-differential distinguisher) are `docs/DEFERRED.md`
  D-1..D-3.

## Maintenance rule

Any new citation of this file must resolve to a section here; when a work
package's scope changes, update the table rather than re-citing an uncommitted
plan (the failure mode this note exists to end).