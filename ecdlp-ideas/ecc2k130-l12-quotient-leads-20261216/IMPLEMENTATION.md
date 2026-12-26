# ECC2K-130 regularized quotient implementation

Status: implemented and focused validation complete. This is a finite
correctness milestone, **not** a solution of ECC2K-130, an analytic sphere
evaluator, or a claim to break the `L[1/2]` barrier. All test outcomes below
are producer-run and `[pcc:unverified]` until independently verified.

## Implemented

- `suite/src/cryptanalysis/zhang_binary_net.rs`: coordinate-input rank-two
  binary elliptic nets on `y^2+xy=x^3+a x^2+b`, signed `BigInt` indices,
  confluent-determinant small indices, parity reduction for large indices,
  regularized `X_v`, odd `C_(b,v)` off and on zeros, and single-link `Omega`.
- `suite/src/cryptanalysis/zhang_binary_sphere.rs`: independent exact-shell
  enumeration, indicator sums, top-down recovery, least residue, and final
  point replay. The same module exports the enumerator to the weighted path.
- `suite/examples/zhang_binary_net.rs`: public-coordinate CLI control. It
  prints `W_v`, neighbors, `X_v`, `Omega`, and whether the index represents a
  relation; it does not read or recover a challenge logarithm.
- `lean/OddSubgroup.lean`: an odd natural annihilator kills every exponent-two
  element. This explains why an off-relation `x(R_v)=0` cannot occur in the
  odd challenge subgroup: `x=0` is 2-torsion on these binary models.

At a net zero the evaluator does **not** divide by `W_v`: it uses
`X_v=-W_(v+e)W_(v-e)` and `C_(b,v)=b X_v^((b^2-1)/2)`. Off a zero it uses
`W_(bv)/W_v`. The search weight is `Omega`, not `X_v` alone.

## Evidence

| Control | Outcome | Evidence |
|---|---|---|
| GF(16) signed net sweep, `X` identities, quotient multiplicativity, Ward identity, `Omega` support | PASS | `evidence/gf16-quotient-tests.txt` |
| ECC2K-130 `(r,0)`, `(0,r)`, `(r,r)` unit fixtures | PASS | `evidence/zhang-binary-tests.txt` |
| ECC2-131 `(r,0)`, `(0,r)`, `(r,r)` unit fixtures | PASS | `evidence/zhang-binary-tests.txt` |
| ECC2K-130 public CLI zero | PASS: `W=0`, `X!=0`, `Omega!=0` | `evidence/ecc2k130-zero.txt` |
| ECC2-131 public CLI zero | PASS: `W=0`, `X!=0`, `Omega!=0` | `evidence/ecc2-131-zero.txt` |
| Exact shell counts, zero/empty shells | PASS | `evidence/sphere-tests.txt` |
| Independent small-scalar sphere recovery and `[i]P=Q` replay | PASS | `evidence/sphere-tests.txt` |
| Odd-annihilator theorem | Lean build passed; only `propext` | `evidence/odd-subgroup-lean.txt`, `evidence/odd-subgroup-axioms.txt` |
| Direct `Omega`-weighted sphere recovery | PASS; matches independent oracle and point replay | `evidence/weighted-sphere-tests.txt` |
| Complete focused suite | PASS: 7 tests, 0 failures | `evidence/zhang-binary-tests-final.txt` |
| Clippy on new Zhang files | No diagnostics in new files; full command exits nonzero on 40–41 unrelated existing errors | `evidence/clippy.txt`, `evidence/clippy-zhang-scope.txt` |

An initial GF(16) fixture mistakenly repeated the leading `z^4` term in
`low_terms`, degenerating the modulus. That failed run is retained as
`evidence/zhang-binary-tests-invalid-gf16.txt`; it was stopped and corrected
to `z^4+z+1`. A later proposed off-relation `x=0` fixture was removed when
the odd-subgroup argument showed it was impossible, rather than weakening
the implementation.

## Scope limits and next obligations

- The implementation covers the two binary challenge models and admissible
  columns with distinct nonzero abscissae. Coincident columns are rejected;
  the general shift construction and arbitrary long-Weierstrass coverage are
  not implemented.
- Weighted sphere recovery is exhaustive and is a correctness reference. The
  complete Section-4 order/log schedule and non-enumerative analytic
  evaluator are not implemented.
- No lifted truncated-series ring, Weil/shell denominator constructor,
  interpolation/signed-CRT pipeline, nodal Tate evaluator, or lattice Gaussian
  evaluator is present yet. No performance or full-challenge recovery result
  is claimed.
- Next: finish weighted controls, then measure Weil/shell denominators and
  build the lifted series/interpolation milestone before nodal Tate or
  Gaussian work.

Reproduce the core checks with:

```sh
cd suite
exp build -- cargo test --release --lib cryptanalysis::zhang_binary_ -- --nocapture
exp build -- cargo run --release --example zhang_binary_net -- --curve ecc2k130
exp build -- cargo run --release --example zhang_binary_net -- --curve ecc2-131
```
