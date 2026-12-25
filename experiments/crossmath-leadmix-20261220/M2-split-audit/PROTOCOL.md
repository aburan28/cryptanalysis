# M2 — Serre-Tate splitting audit of local lifts (closes the p-adic lift lanes)

**Lead**: Mythos v3 Lead 2 (answers/mythos-v3.md; claude-mythos-5-1) — SPLIT-AUDIT
**Fields mixed**: formal groups / p-adic Hodge theory (the splitting E_0(Z_p) =
E_1(Z_p) + T for p not dividing N; Serre-Tate canonical lift as the splitting of
the p-divisible group) x class field theory (T generates the ray class field of
conductor N over the CM field; Shimura reciprocity makes "DLP on T" the Artin-
symbol search — exponential) x elliptic divisibility sequences (Ward/Stange nets;
the audit is phrased in their terms).
**Status**: `open` — pre-registered, not run

## Claim

The projection onto T is computable: T(P-hat) = [M]P-hat with M = N*(N^-1 mod p^n),
and T(kP-hat) = k*T(P-hat) exactly (prime-to-p torsion reduces injectively). Every
lane-relevant local invariant factors through the E_1-component: (i) Coleman's
extended elliptic log kills T, so the integral depends only on the formal
components; (ii) the Bernardi/MTT local height extended by lambda_p(Q) := N^-2
lambda_p([N]Q) satisfies lambda_p((c,t)) = lambda_p(c); (iii) Serre-Tate
coordinates are invariants of the CURVE, not the point. For an arbitrary lift the
formal component is a free choice; for the torsion lift it is 0. Hence no local
lift invariant depends on k unless p | N (Smart's attack). Positive content: the
only p-adic loophole is a_p == 1 mod p, and the Hasse invariant (Cartier operator
on H^0(Omega)) only detects a_p == 0 — so "Cartier defect" is the wrong instrument
for the wrong exception.

## Cheapest discriminating test

Toy ordinary curve, p ~ 2^20, N prime != p; naive Weierstrass lift and the
canonical lift (Satoh iteration to precision p^8). For 10^3 random (P, k): compute
T(P-hat), check T(R-hat) = [k]T(P-hat) mod p^8; evaluate the lab's EDS height,
Coleman integral and "E^nat coordinates" on (a) P-hat, (b) P-hat + c for random
c in E_1, (c) T(P-hat). Regress each against k. Cost: minutes, zero new code
beyond glue. Expected signal: (a)-(b) differences depend only on c; (c)
identically 0 (heights, logs) to precision p^-8; regression coefficient on k = 0.

## Pre-registered falsifier

A nonzero k-coefficient (above p^-8 noise) for any of the three invariants on a
non-anomalous toy curve. If none appears, the three lanes close; the anomalous
subfamily is already Smart.

## Merge map

Closes: quasi-quadratic p-adic height (EDS), Coleman = E^nat coordinates, and
constrains the Cartier-defect-vs-zeta lane to the a_p == 0 detection role. The
anomalous subfamily (p | N) remains open and is already Smart.

## Prior-art check

Refuted, not duplicated: LEAD-TRF-cm-canonical-lift-heights (CM height-shrinking
question — different quantity), IDEA-20261109-5dd4ab (Teichmuller lift degrees —
different). Prior batch: gn lane L-SPLIT is an atlas-level scope lemma ("all
lift-based logarithms vanish on the lift of E(F_p); recovery 1/n"), not a
mechanism and not proved; this lead proves the splitting rigorously and adds the
decisive experiment plus the positive content (the a_p == 1 mod p loophole and the
Cartier mis-instrument observation). Deuring/Serre-Tate lifts appear in the prior
batch only as point-counting references.

## Cost and hardware

Minutes; `exp compute`. Rust-first: Satoh iteration and the formal log exist or
are small additions to the suite; the splitting theorem is a Lean candidate
(formal groups over Z_p are in Mathlib-adjacent territory — record the exact
missing definitions if the formalization is partial).

## Launch

1. Pick the toy ordinary curve (ecdb lookup first).
2. Implement the torsion projection and the three-invariant regression.
3. Apply the falsifier; close or reopen the three lanes.

## Artifacts and evidence

- `answers/mythos-v3.md` §Lead 2.
- RESULT.md (pending — create when run).
