# The `sym_ir` vocabulary cannot host three `symmetric/` ciphers (Blowfish, RC4, AEGIS)

- **Status:** `open`
- **Kind:** implementation gap (vocabulary), three instances; one candidate proved obstruction (RC4's data-dependent addressing) pending the prototype
- **Affected work:** the cipher-registry coverage goal — "every cipher in `suite/src/symmetric/` described as a `sym_ir::Primitive` matching the reference exactly" (the 2026-12-08 registry sweep, `docs/session-logs/2026-12-08.md`; the ACTIVE thread it closes)
- **Next action owner:** unassigned (OpenCode session picks it up on the next registry-coverage pass)
- **Last updated:** 2026-12-08

## Problem

The 2026-12-08 registry sweep described 28 ciphers from `suite/src/symmetric/` as
`sym_ir` Primitives (one cipher per PR, KAT-gated against the reference), but three
ciphers cannot yet be expressed because the IR vocabulary lacks the operation their
structure needs:

1. **Blowfish** (`symmetric::blowfish`) — the key schedule fills four 256-entry
   32-bit S-box tables (plus `P`) that live in registers and are then read by every
   round. `sym_ir`'s `Sbox`/`SboxLookup` (#2496) read *static* tables fixed at
   primitive-construction time; a lookup whose table is state (or schedule output)
   is not expressible. The key setup itself (fixed-pattern key XOR + iterated
   encryption of an all-zero block) is ordinary Arx; the gap is table-as-state plus
   an indexed lookup into it.
2. **RC4** (`symmetric::rc4`) — the KSA computes `j = (j + S[i] + key[i mod k]) mod
   256` and then performs a *conditional swap* `swap(S[i], S[j])` where `j` is a
   state value. This needs data-dependent addressing (random-access semantics over
   256 registers) and a mux/conditional-swap op; the fixed-structure Arx IR has
   neither, and a 256-way address decode per step is not a bounded op count.
3. **AEGIS** (`symmetric::aegis`) — the round function multiplies in `GF(2^64)`
   (carryless polynomial multiplication), a third multiplication op class beyond
   `ArxOp::Mul` (mod `2^w`, #2520) and `ArxOp::MulMod65537` (mod the prime, #2512);
   and AEGIS is an AEAD (initializeBlock + keyed permutation over an 8×64-bit
   state) while the registry is block-cipher shaped. The keyed-permutation primitive
   shape (the Salsa20/Trivium/Grain block convention) is plausible; the `GF(2^64)`
   multiply op is the hard gap.

Until one of these ops lands, the acceptance criterion "every `symmetric/` cipher is
a registered Primitive" holds only up to the vocabulary — the sweep's verdicts are
recorded in the session log and the #2512/#2520 PR bodies (which named RC6's
`b*(2b+1)` and Blowfish's "separate register-resident-table need" as the walls).

## Evidence and uncertainty

- **Observed:** the 2026-12-08 sweep landed 28 primitives with KAT gates (RC5, CAST5,
  XTEA, TEA, SAFER-K-64, Twofish, 3DES, Lucifer, Salsa20, ThreeFish-256/512/1024,
  IDEA, RC6, Trivium, Grain v1, MARS, plus the earlier FEAL-8 … SEED family); the
  three ciphers above have no primitive and no draft attempt. The extension→primitive
  pattern is proven twice: `MulMod65537` (#2512) → IDEA (#2516), `Mul` (#2520) → RC6
  (#2521) — each an IR extension PR stacked on its predecessor, each unblocking one
  cipher with the reference-matching KAT discipline.
- **Derived or proved:** not established. RC4's gap is *suspected* to be a proved
  obstruction (data-dependent addressing has no bounded fixed-structure encoding),
  but no proof or failed prototype exists yet — the sweep only recorded the verdict.
- **Suspected explanation:** for Blowfish and AEGIS the gaps are ordinary vocabulary
  extensions (the Mul/MulMod65537 pattern); for RC4 the addressing may be
  fundamental. What would distinguish: a Blowfish `SboxLookup`-from-state prototype
  and an AEGIS `MulGF2_64` op each compiling clean through the technique lanes
  (the #2512/#2520 blast-radius checklist: machine/rotational/cnf/division_property),
  vs RC4 requiring an unbounded op family.
- **Missing capability:** (a) a state-resident S-box lookup op (Blowfish); (b) a
  mux/conditional op *and* a data-dependent addressing story (RC4); (c) a
  `GF(2^64)` carryless-multiply op (AEGIS). None exists in `sym_ir`.
- **What this evidence does not establish:** that the three ciphers are unreachable —
  only that the *current* vocabulary cannot host them. A Blowfish primitive with
  tables materialized by the schedule (state ≈ 4·256·32 + 32 bits) might sidestep
  (a) without a new op; that variant has not been tried.

## What would unblock it

- [ ] **Blowfish:** a state-resident S-box lookup (either a new op reading its table
      from schedule/cipher state, or a schedule-materialized-tables encoding within
      the existing vocabulary) + a `symmetric::blowfish`-matching Primitive with the
      reference's KATs. Acceptance: the primitive's 1000-pair fidelity gate passes
      and the registry arm resolves.
- [ ] **RC4:** either a mux/conditional op plus a bounded data-dependent addressing
      encoding that hosts the KSA swap, or an explicit proved-obstruction verdict
      recorded here (with the proof or the failed-prototype evidence) closing the
      cipher as IR-hostile. Acceptance: one of the two, stated in this entry.
- [ ] **AEGIS:** a `GF(2^64)` carryless-multiply op (same blast-radius checklist as
      #2512/#2520) + a primitive-shape decision for an AEAD under the block
      convention. Acceptance: an AEGIS Primitive matching the reference, or an
      explicit scope decision recorded here.

These conditions are sufficient (each closes its cipher's gap or records the
obstruction) but not necessary (an alternative encoding might host a cipher without
its nominal op). Meeting them would establish full `symmetric/` registry coverage
modulo the records written here; the technique-panel coverage remains governed by
the separate lost-plan gap list (session log, 2026-12-08).

## Next discriminating step

- **Action or proof obligation:** prototype the Blowfish state-resident lookup first
  (cheapest of the three, ordinary-extension pattern, and it tests whether tables can
  live in schedule state at all — the answer shapes the RC4/AEGIS verdicts too).
- **Inputs and controls:** `symmetric::blowfish` as the reference; the #2512/#2520
  blast-radius checklist (machine build-time rejection, rotational Unsupported flag,
  cnf `unreachable!()`, division_property Unsupported) as the compile-driven gate;
  the 1000-pair fidelity + KAT discipline as the correctness control.
- **Execution limits and stop condition:** a scratch branch, no merge; if the op
  cannot be made compile-safe across the lanes or the state blowup is prohibitive
  (> ~40 Kbit of schedule state for the tables), record the verdict here and stop —
  do not grow the IR speculatively.