# Xedni affine-coset proof map

The executable seven- and ten-coefficient xedni lift optimizer validates every
input direction before searching. For each exact point-incidence row `B`, it requires
`B D_i = 0`; when a modulus `q > 0` is supplied, it also requires every
coefficient of `D_i` to have remainder zero modulo `q`. It then applies LLL
to the direction list. Its candidate loop forms `u* + sum_i c_i D_i` from the
resulting list for arbitrary integer coefficients, including those chosen by
Babai and the bounded neighborhood search.

[`XedniAffineCoset.lean`](XedniAffineCoset.lean) defines finite integer vectors,
the exact dot product, the affine candidate, and the list of coefficient and
direction pairs produced by the loop's `zip`. Its central theorem
`XedniAffineCoset.candidate_preserves` states, for **every** direction satisfying
the exact row and residue hypotheses and every integer search coefficient,
that all incidence dot products equal
their values at `u*` and that every candidate coefficient differs from `u*`
by zero remainder modulo `q`. The theorem `direction_span_closed` proves that
arbitrary integral combinations of such directions still satisfy both
hypotheses, the algebraic fact needed for an LLL basis change. The helper
`candidate_preserves_divisibility` states the equivalent divisibility form.
The proof covers both coefficient dimensions because `n` is quantified and the
Rust validator checks dimensions before constructing candidates.
[pcc:unverified]

## Reproduce

The theorem is a standalone Lean `Init` module at the repository's pinned
`leanprover/lean4:v4.34.1`. From the repository root:

```sh
python3 research/xedni_lift_optimizer_20261101/lean/check.py
```

The [receipt](receipt.json) pins this Lean source, `lean-toolchain`,
`suite/src/cryptanalysis/xedni_lift.rs`, including the additive chord-origin
recovery helpers that do not alter the affine-coset optimizer, and its LLL
basis implementation `suite/src/cryptanalysis/lattice.rs` by SHA-256. The checker runs Lean and
compares all three `#print axioms` lines with the receipt. The accepted axioms are
`propext` and `Quot.sound`; `sorryAx`, custom research axioms, and unverified
native evaluation are absent. The dedicated GitHub Actions job reruns the
same check on PRs and on relevant `main` changes.
[pcc:unverified]

## Scope of the bridge

The theorems establish the affine-coset invariant and closure under integer
basis changes. The Rust bridge is conditional on its post-LLL basis being
integral combinations of validated input directions. This module does not
prove the Rust parser, the validator's control flow, the LLL implementation
and its output-span invariant, Babai, the discriminant formula, the ranking
rule, or the later `certify` call. Those are separate source and implementation
obligations. The frozen p=67 diagnostic in the parent report
still has no run rows because its checkpoint upload gate failed; this proof
does not turn that unexecuted comparison into a measured result.
[pcc:unverified]

## Re-pin 2026-11-29 (source hashes only; Lean source, toolchain and axioms unchanged)

Owner-approved re-pin (session 2026-11-29, PR tracking the RSA leads 2–4 follow-up batch).

- `rust_sha256` `7b9ed94f…` → `fa3b7382…`. The `proof-and-source-binding` check
  had been red on `main` since run #50 (2026-11-22, the merge of PR #1779):
  `suite/src/cryptanalysis/xedni_lift.rs` on `main` no longer matched the
  receipt. Against the last green `main` commit (`6c89b38f`, run #47) the file
  differs by +1,136 lines and one removed doc-comment line, all in the additive
  chord-origin and panel helpers described above; the affine-coset optimizer and
  its three `lll_reduce_hp` call sites are unchanged.
- `lattice_sha256` `0687b6c0…` → `7a1d81e1…`. PR #2111 parameterised the
  fixed-point Gram–Schmidt by precision and added an optional unimodular
  transform tracker, `lll_compress`, `is_lll_reduced` and `gram_determinant`;
  `lll_reduce_hp` keeps its signature, its 2048-bit default precision and its
  algorithm, and the P-384/P-521 HNP fixtures pass. `direction_span_closed` and
  `candidate_preserves` quantify over every integral combination of validated
  directions, so they do not depend on which reduced basis LLL returns. Known
  caveat recorded separately: `problems/lll-reduce-hp-silent-ok.md`.
- `source_commit` → the `main` commit holding both files at these hashes.
  CI re-runs Lean and the axiom audit on the PR. [pcc:unverified]

## Re-pin 2026-11-30 (lattice.rs only; Lean source, toolchain, xedni_lift.rs and axioms unchanged)

Owner-approved ("all in parallel", 2026-11-30, after an explicit re-pin request list).

- `lattice_sha256` `7a1d81e1…` → `622078bf…`. PR #2148 added an exit postcondition to
  `lll_reduce` and `lll_reduce_hp`: both now run the exact integer `is_lll_reduced` check and
  return `Err` instead of `Ok` with an unreduced basis (`problems/lll-reduce-hp-silent-ok.md`).
  Signatures, algorithms and the 2048-bit default precision are unchanged; the library suite
  passes (3,628 tests). `direction_span_closed` and `candidate_preserves` quantify over every
  integral combination of validated directions, so they do not depend on which reduced basis LLL
  returns; the only behavioural difference for `xedni_lift.rs`'s three `lll_reduce_hp` call
  sites is that an unreduced result now surfaces as `Err` (they already propagate it with `?`).
- `source_commit` → the `main` commit holding these hashes. CI re-runs Lean and the axiom audit. [pcc:unverified]
