# Bounded-height integer lifts do not supply a six-sum oracle

## Decision

The proposed no-wrap height window cannot provide the missing near-linear
six-summand oracle for general ordinary full-prime-order curves. It has a
deterministic target-eligibility ceiling that makes even one eligible source
cost `Omega(r^(5/6))` uniform tests in expectation on full-order families,
even if each test is unrealistically priced at one Fp operation. On the
frozen four-curve toy panel, no eligible
base point occurred in any no-wrap window. This is a scoped negative for
bounded-height *canonical integer-coordinate lifts*, not a lower bound for
other implicit oracles or a rational point lift to `E(Q)`. [pcc:unverified]

## Exact relation and cost boundary

The seven columns of `(1,x,y,x^2,xy,x^3,x^2y)` at distinct affine points
`R=-T,B1,...,B6` are dependent over `Fp` iff their full-point sum is `O`.
The determinant's integer coordinate lift has at most `7!=5040` monomials,
each of total degree 12. If all fourteen signed coordinates are bounded by
`H` and `5040 H^12<p`, its absolute value is below `p`: modular zero then
means exact integer zero. This removes modular wrap in a *single determinant*;
it does not find the unknown six-subset. The usual explicit all-subset route
still visits `Theta(N^6)=Theta(r)` candidates at `N=Theta(r^(1/6))`, while
guarded 3+3 costs `Theta(N^3)=Theta(r^(1/2))` setup and memory. [pcc:unverified]

More decisively, there are at most `(2H+1)^2=O(p^(1/6))` nonidentity points
in this coordinate window. A nonzero public multiplier of a fixed target is
uniform over the prime subgroup, so the chance that a natural target enters
the window is at most `O(p^(1/6)/r)`. On full-order families `r~p`, this is
`O(r^(-5/6))`. Finding even one eligible target therefore needs
`Omega(r^(5/6))` uniform tests in expectation, already beyond the desired
cube-root budget. If each eligible source gave at most one independent row,
`Theta(r^(1/6))` rows would need `Omega(r)` tests; the one-hit obstruction
does not depend on that extra row-multiplicity assumption. Base construction, rejected
targets, point multiplication, linear algebra, descent and verification only
increase that cost. For smaller subgroups, this theorem is stated in its
`O(p^(1/6)/r)` form and no universal `r` exponent is inferred. [pcc:unverified]

## Frozen screen

The [protocol](PROTOCOL.md) and [coordinate-input harness](harness.py) were
pushed before outcomes. The [candidate freeze](candidate-freeze.json) at
`2026-12-22T12:31:17.143981Z` pins uncompressed SHA-256
`5e4b38044d0d18427e5949269563a6d13a47a32a0965595606d8a3ed5712965b`.
The [raw candidate](candidate.json.gz) retains 256 public-multiplier source
points per rung, all rejected searches and the complete M/S/A/I,
Legendre/square-root ledger. The four already-audited ordinary toy curves and
coordinate-only Q values were reused as a component falsifier; no
growing-size or end-to-end performance inference is made. A [deterministic
repeat](candidate-repeat.json.gz) matched every discrete source, window,
support and Fp counter; its [timed receipt](repeat-command.json) is a
repeatability check, not an independent replicate. [pcc:unverified]

| r | no-wrap H | no-wrap base | relaxed H | relaxed base | relaxed true six-sums/256 | relaxed eligible targets/256 | corrected source Fp ops/probe |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4,073 | 0 | 0 | 65 | 6 | 0 | 3 | 372.6 |
| 65,831 | 1 | 0 | 339 | 14 | 4 | 0 | 832.4 |
| 131,009 | 1 | 0 | 512 | 6 | 0 | 0 | 963.7 |
| 524,497 | 1 | 0 | 1,087 | 8 | 0 | 0 | 1,209.8 |

No no-wrap source was eligible or useful: measured useful `p_rel=0/256` at
every rung, so the measured `cost_per_trial/p_rel` is undefined/infinite,
not an asymptotic estimate. Relaxing H yielded bases of 6, 14, 6 and 8
points, but violates `5040 H^12<p`. Two true six-sum controls in those
relaxed windows had nonzero integer determinants of 102 and 141 bits,
respectively, each divisible by `p`; modular wrap is material. The remaining
controls were coincident or at infinity and were excluded from the distinct
affine determinant identity. [pcc:unverified]

The candidate's original source counter omitted the one field subtraction
used to negate each nonzero source point. The [independent audit](audit.py)
records the dated additive correction of 256 Fp additions per rung (one per
probe); the table and [audit receipt](audit.json) use corrected means. The
auditor separately brute-enumerated every signed coordinate pair, rebuilt
every relaxed six-sum support, replayed all 1,024 source points and exact
window/truth flags, verified two integer-determinant controls, and checked
each reused cold rho log by a separate direct group law. Auditor support
census is excluded from candidate setup, which would only worsen a cold
solver's cost. [pcc:unverified]

The [same-Q cold rho receipt](rho-reference.json), copied byte-for-byte from
PR #3312, recovered and verified all four logs for 26,394; 116,913; 546,145;
and 6,990,283 underlying Fp operations. Its exact byte hash is in the audit
receipt. These Q values were known from the earlier study, so this is a
matched correctness control rather than a fresh held-out performance arm.
The candidate produced no DLP solve, no useful relation row and no certified
rank; no sparse linear algebra or descent followed. Peak RSS and phase
counters are retained in the raw files. FactorDB returned status `P` with
fid equal to each panel p/r integer at 2026-12-22 12:28:09 UTC; rechecked
before publication. [pcc:unverified]

The broader cold single-target `O(r^(1/3+o(1)))` target remains open. Any
successful replacement still needs exact relation semantics, useful
independent rank, fresh family-disjoint arbitrary targets, complete cold
costs, and matched strongest direct, IC and rho controls. [pcc:unverified]
