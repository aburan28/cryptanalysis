# Deferred work ledger (`docs/DEFERRED.md`)

This ledger records cryptanalysis capabilities that are **deliberately not
implemented** (or only partially implemented), where the decision is recorded
in a module doc comment pointing here. It exists because six `src/` doc
comments and two module headers cite this file and
`docs/plans/2026-11-21-generic-symmetric-cryptanalysis.md`, and neither file
was ever committed (`git log --all -- docs/DEFERRED.md` is empty): the
citations were written against a ledger that never landed. This ledger was
**reconstructed on 2026-12-07** from the surviving citations, with each item's
current state re-verified against `suite/src/` at that date.

Rules for this file:

- Every citation of `docs/DEFERRED.md` in `src/` must resolve to an entry
  here (by item id or by name).
- Each entry records: the item, the citing source, the current state
  (re-verified, not assumed), and what unblocking it would require.
- When an item is implemented, it is **not deleted** — its state is updated to
  "implemented" with a pointer, so the historical citation stays resolvable
  and the ledger shows what was deferred and when it landed.

## Items

### D-1 — MILP/SAT-based AES trail search

- **Cited by:** `suite/src/cryptanalysis/aes/mod.rs` ("Isn't: an MILP/SAT-based
  trail search, ...").
- **Current state (2026-12-07): partial.** `aes/milp.rs` implements a MILP
  bound for reduced AES (beyond 4 rounds it returns `u32::MAX` with an
  explicit "would call out to a MILP solver" note at `milp.rs:185`); the
  generic trail machinery exists in `cryptanalysis/sym_techniques/trails/`
  (`milp.rs`, `sat.rs`, `weighted.rs`, `pattern_split.rs`, `sbox_cnf.rs`) over
  the `sym_ir` structural IR. What is deferred is the AES-specific automated
  trail search over larger round counts, driven by an external MILP/SAT
  solver.
- **Unblocking requires:** a solver integration decision (the suite links no
  solver; M4GB is a separate pinned build for Groebner work) plus the
  larger-state bookkeeping the `aes/mod.rs` comment warns about.

### D-2 — 7-round Demirci-Selçuk meet-in-the-middle

- **Cited by:** `suite/src/cryptanalysis/aes/mod.rs`.
- **Current state (2026-12-07): not implemented.** `aes/mitm.rs` is the
  delta-set 2-round MITM; the 7-round Demirci-Selçuk structure (precomputed
  table + filtered subspace) is absent.
- **Unblocking requires:** the Demirci-Selçuk 2009 structure with its
  precomputation tables — large-state bookkeeping dwarfing the rest of the
  module, as the citation says.

### D-3 — Mixture-differential distinguisher / full 4-round subspace-trail attack

- **Cited by:** `suite/src/cryptanalysis/aes/mod.rs` and
  `suite/src/cryptanalysis/aes/mixture.rs:59-65`.
- **Current state (2026-12-07): partial.** `mixture.rs` implements the
  algebraic foundation (mixture construction + pairwise-difference identity
  verification) plus a structural check for the column-confined-swap case
  that starts subspace-trail cryptanalysis. The full 4-round subspace
  distinguisher (~2^32 data) is deferred.
- **Unblocking requires:** the ~2^32-structure data generation and the
  subspace-trail search over the verified mixture identities.

### D-4 — Biclique cryptanalysis of full-round AES (BKR 2011)

- **Cited by:** `suite/src/cryptanalysis/aes/mod.rs` (listed under "Isn't").
- **Current state (2026-12-07): IMPLEMENTED — the citation is stale.**
  `aes/biclique.rs` implements the Bogdanov-Khovratovich-Rechberger (ASIACRYPT
  2011) biclique attack covering all rounds of AES (2^126.1 for AES-128). The
  `aes/mod.rs` "isn't" list was corrected in this PR (2026-12-07). The entry
  stays in the ledger so the historical citation resolves and the record shows
  what was deferred and when it landed.

### D-5 — Full 5-round impossible-differential attack

- **Cited by:** `suite/src/cryptanalysis/aes/impossible.rs:66-75`.
- **Current state (2026-12-07): partial.** `impossible.rs` runs the *one-byte*
  version of the 5-round key-byte elimination (`key_byte_eliminations_5_round`)
  over a small parameter range, sufficient to demonstrate the mechanism at
  runnable scale. The full attack as stated in the literature (~2^91
  operations: 2^32 guesses, ~2^16 plaintext structure) is deferred.
- **Unblocking requires:** the full 2^32-guess × 2^16-structure sweep — a
  resource-scale question, not a technique question.

### D-6 — Square attack 5-round and 6-round extensions

- **Cited by:** `suite/src/cryptanalysis/aes/square.rs:65-71`.
- **Current state (2026-12-07): partial.** The 3-round integral and 4-round
  key recovery are implemented. The 5-round extension (2^32 structure varying
  one column, embedded Λ-sets after the first round, ≈2^39 work) and the
  6-round variant (additionally guessing a column of the first round key) are
  deferred — "well documented and the structure is the same; what gets harder
  is bookkeeping, not technique".
- **Unblocking requires:** the extra-round bookkeeping (Λ-set detection across
  the additional column-varying round).

### D-7 — Rønjom 2017 5-round yoyo key recovery

- **Cited by:** `suite/src/cryptanalysis/aes/yoyo.rs:60-67`.
- **Current state (2026-12-07): partial.** The yoyo 3-round distinguisher and
  the `yoyo_breaks_at_4_rounds` companion test are implemented. Building a key
  recovery on top (Rønjom 2017's 5-round result — layering byte-position
  filters across many yoyo iterations) is deferred.
- **Unblocking requires:** the byte-position filter layering over the yoyo
  iteration budget.

### D-8 — Constant-time Curve25519 backend

- **Cited by:** `suite/src/ecc/curve25519.rs:15-22` (the citation names this
  item explicitly: "constant-time Curve25519 backend").
- **Current state (2026-12-07): not implemented.** The Curve25519 module uses
  `BigUint` arithmetic, which is not constant-time at the limb level;
  correctness is checked against RFC 7748 / RFC 8032 KATs. The P-256 /
  secp256k1 backends use a constant-time U256; the same treatment for
  Curve25519 is deferred.
- **Unblocking requires:** a field-51 limb-level constant-time backend for
  Curve25519 mirroring the existing U256 pattern.

### D-9 — Generic symmetric cryptanalysis work packages (WP0–WP5)

- **Cited by:** `suite/src/cryptanalysis/sym_techniques/mod.rs:1-8` (WP1–WP5,
  section 2.2) and `suite/src/cryptanalysis/sym_ir/mod.rs:1-8` (WP0,
  section 2.1), both citing
  `docs/plans/2026-11-21-generic-symmetric-cryptanalysis.md`.
- **Current state (2026-12-09): largely realized; the plan document itself
  was never committed.** WP0 (`sym_ir`: structural IR of block ciphers /
  permutations / hash compression functions as rounds of S-box, GF(2)-linear,
  bit-permutation, ARX, round-key and constant layers) is implemented; every
  cipher module in `suite/src/symmetric/` has a checked primitive description
  (PRs #2502–#2531, merged 2026-12-08/09). WP1–WP5 (the technique library:
  the common `Technique` trait, `TechniqueResult` rows, applicability rules,
  and the registered techniques) are implemented with 22 `TechniqueId`
  variants (`sym_techniques/mod.rs`), 19 registered in `wp_techniques()`
  (`sym_techniques/panel.rs`; slide #2518, algebraic/XSL #2535,
  truncated-differential, and invariant-subspace landed 2026-12-08/09). The
  original plan text was
  never committed, so
  `docs/plans/2026-11-21-generic-symmetric-cryptanalysis.md` now exists as an
  honest status note reconstructing the work packages from the module
  docstrings — not as a recovered original.
- **Remaining gaps** (recorded so the plan pointer is not read as "complete";
  per-gap design analysis 2026-12-09, so a future session need not re-derive
  it): the technique panel lacks distance, cube/interpolation,
  conditional-differential, rotation-symmetric and bounce techniques
  (invariant-subspace landed 2026-12-09: `sym_techniques/invariant_subspace.rs`
  — the exact diffusion fixed-point kernels (permutation cycle spaces,
  `ker(M + Id)`; the Leander–Minaud–Rønjom EUROCRYPT 2015 structure) + the
  cell-local S-box difference-invariant subspaces (width ≤ 2, exhaustive);
  the full-cipher coset search is future work).
  - **distance** — the definition is ambiguous (correlation distance? trail
    distance? the plan text is lost); the owner's input is needed to pin the
    intended family before a lane can be designed.
  - **cube/interpolation** (Dinur–Shamir 2009) — cube sum over input bits →
    superpoly in the remaining variables; a low-degree/constant superpoly is
    the attack signal. Obstruction: cube attacks are instance-specific
    (reduced-round targets; full-round Trivium/Grain resist), and the
    `Primitive` abstraction (one block-function application, external key
    placement) does not naturally carry the keystream/IV structure classical
    cube attacks target. Design decisions: the stream-cipher mapping under
    the block-function convention + a budgeted superpoly-estimation strategy.
  - **conditional-differential** (Knutsson et al.) — differences holding
    conditioned on input/key bits; classical uses are Feistel-branch
    specific. Obstruction: no standard generic formalisation of "conditional
    difference pattern" over the IR exists; the condition-mask search is
    exponential in the state width.
  - **rotation-symmetric** — detecting rotation-symmetric round structure
    (layers commuting with a fixed rotation) is a clean structural check, but
    it overlaps the existing `ArxRotational`/`ArxRx` lanes; the intended
    distinction (plan text lost) is unclear.
  - **bounce** (Contini et al., multi-bit fixpoints) — an attack on
    wide-pipeline iterated hashes; it needs the Davies–Meyer iteration
    context + message-injection structure the `Primitive` abstraction (one
    compression-function application) does not carry. The existing
    `md_generic` lane covers the generic Merkle–Damgård attacks.
  The cipher registry is **complete** (every
  `suite/src/symmetric/` cipher module registered; the 5 non-cipher modules —
  `aes_cbc`, `cmac`, `pmac`, `visualize`, `mod` — are modes/MACs/utilities,
  outside the registry's block-cipher scope). Tracked as feature-expansion
  work, not deferrals of the plan's core vocabulary.

## Cross-references

- Stale-claim fixes made alongside this reconstruction (2026-12-07):
  `README.md` "Not implemented" list (Cheon `d | p+1` is implemented —
  `ca_cheon_solve_p_plus_1`, `src/cheon.c:614,639`), `README.md` wide-layer
  bindings claim (`wide.rs` / `wide256.go` / `wide.py` all exist), and
  `docs/ALGORITHMS.md` (same Cheon correction).
- The `aes/mod.rs` "isn't" list now matches this ledger: MILP/SAT trail
  search (D-1), Demirci-Selçuk 7R MITM (D-2) and the mixture-differential
  distinguisher (D-3) remain; the biclique (D-4) is implemented.