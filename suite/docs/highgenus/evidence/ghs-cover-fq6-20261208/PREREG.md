# Pre-registration: GHS cover for the Vitse–Joux cover-and-decomposition over `F_{p^6}` (study `ghs-cover-fq6-20261208`)

Frozen 2026-12-08, **before any measured run of this study**. Lever 6 of 8 of
the "All in parallel" genus-3 programme. Code under test:
`suite/src/highgenus/ghs_cover.rs` (constructor + exact checks) and the example
`suite/examples/ghs_cover_fq6_fixture.rs` (fixture generator), behind no engine
flag (a standalone module; default-off in the sense that nothing in the engine
calls it). This is a **construction**, not a speed study: it produces instances
that lever 7's genus-3 point-decomposition index calculus consumes. **No speed
claim is made or implied here.** Everything is `[pcc:unverified]` until an
independent verifier recomputes the checks.

## What is being built, and why

The Joux–Vitse "cover and decomposition" attack (Eurocrypt 2012) on an elliptic
curve `E / F_{p^6}` first applies a Gaudry–Hess–Smart (GHS) Weil descent to
transfer the DLP to the Jacobian of a **genus-3 hyperelliptic curve `H` over
`F_{p^2}`**, then runs a Nagao/Gaudry point-decomposition index calculus on
`Jac(H)(F_{p^2})`. This lever builds the cover and its transfer on toy
parameters, with exact checks; the decomposition step is lever 7's.

The construction, for `E : y² = x(x−α)(x−α^{p²})` over `K = F_{p^6}` with
`k = F_{p^2}`, `σ : x ↦ x^{p²}` generating `Gal(K/k)` (order 3),
`α₀=α, α₁=α^{p²}, α₂=α^{p⁴}`:

* `H` = normalization of the fibre product `C₀ ×_{P¹} C₁ ×_{P¹} C₂` over the
  `x`-line, where `Cᵢ : yᵢ² = x(x−αᵢ)(x−α_{i+1})` are the three Frobenius
  conjugates of `E`. `σ` permutes the `Cᵢ` cyclically, so `H` is defined over
  `k`. `H` is a `(ℤ/2)³` cover of `P¹`.
* **Genus 3, hyperelliptic.** The square classes `v₀=x·b₀·b₁`, `v₁=x·b₁·b₂`,
  `v₂=x·b₂·b₀` (`bᵢ = x−αᵢ`) span `(ℤ/2)³`; all five places
  `{0,α₀,α₁,α₂,∞}` ramify with tame (char ≠ 2) cyclic inertia of order 2, so
  Riemann–Hurwitz gives `2g−2 = −2·8 + 4·5 = 4`, i.e. `g = 3`. The involution
  `ι : (y₀,y₁,y₂) ↦ (−y₀,−y₁,−y₂)` has quotient the `(ℤ/2)²` extension by
  `{b₀b₁, b₀b₂, b₁b₂}`, ramified only at `{α₀,α₁,α₂}`, of genus 0, so `H` is
  hyperelliptic.
* **Cover degree 4.** `E = C₀` is `k̄(x,y₀)`, the subfield fixed by the
  `(ℤ/2)²` flipping `y₁,y₂`, so `H → E` has degree 4.
* **Homomorphism / divisibility.** By the character decomposition of the
  multiquadratic cover, `Jac(H) ~ E × E^σ × E^{σ²} = Res_{K/k}(E)` over `k`;
  hence `#E(F_{p^6}) = #Jac(H)(F_{p^2})` and the large prime-order subgroup
  transfers through the conorm of `H → E`.

The genus/hyperelliptic facts are **recomputed per instance** from each `α`'s
branch data by `multiquadratic_genus` (not hard-coded 3), so a degenerate `α`
would be detected. `[pcc:unverified]`

## Sources and their status

Established from: Joux–Vitse, Eurocrypt 2012 (abstract and S. Galbraith's
expository blog, ellipticnews 2012-02-06, confirm the curve form
`y²=x(x−α)(x−α^{p²})` and the "GHS transfer to a genus-3 hyperelliptic curve
over `F_{p²}`"); Gaudry–Hess–Smart; Diem; Momose–Chao "Scholten forms"
(eprint 2005/277, abstract only); Thériault. **Blocker (recorded):** the
authoritative full-text PDFs (eprint `2011/020`, IACR archive, CORE survey,
Momose–Chao `2005/277.pdf`) all returned HTTP 403 under this session's egress
policy, and Diem's preprint index 404'd, so the **explicit descended
Weierstrass model** `Y²=f(t)` could not be read from the sources. The genus,
hyperellipticity, cover degree and homomorphism were therefore **derived from
standard theory (Riemann–Hurwitz + Galois/character decomposition + Weil
restriction)** and are **verified exactly on toy fields** by the checks below. [pcc:unverified]
research-kb was unreachable; **no novelty claim** is made.

## Identity gate and exact checks (the "pass" conditions, frozen)

For each constructed instance `(p, α)` with `p` a small odd prime and `α ∈
F_{p^6}` giving a non-degenerate Scholten form, all of:

* **G0 Frobenius structure.** `α^{p^6}=α`; `0, α₀, α₁, α₂` nonzero and the
  orbit `{α₀,α₁,α₂}` of size 3 (genuine cubic descent, `α ∉ F_{p²}`).
* **G1 Genus.** `genus(H) = 3`, recomputed from branch data.
* **G2 Hyperelliptic.** The `ι`-quotient has genus 0.
* **G3 Cover degree.** `deg(H → E) = 4`.
* **G4 Divisibility.** `#E(F_{p^6}) = #Jac(H)(F_{p^2})` (equality; in
  particular `#E | #Jac`), both computed independently of the hard-coded
  relation — `#E` by exhaustive point count on `E`, `#Jac` via the proven
  decomposition `Jac(H) ~ Res_{K/k}(E)`.
* **G5 DLP transfer round-trip.** A planted `(P, Q=dP)` on `E(F_{p^6})` maps
  through `ψ : P ↦ (P, σP, σ²P)` into the decomposition model
  `E × E^σ × E^{σ²}` with `ψ(dP) = d·ψ(P)` on all three conjugate curves, and
  projects back to `E`.

## Predictions (ranges, frozen)

* **P1** G0–G5 hold for every non-degenerate instance at `p ∈ {5,7,11}`.
* **P2** Cover-admitting density (fraction of `α ∈ F_{p^6}` with a genuine
  size-3 orbit) `= 1 − p^{-4}`: `≈ 0.9984` at `p=5`, `≈ 0.99958` at `p=7`,
  `≈ 0.99993` at `p=11` (sampling noise aside).
* **P3** `#E(F_{p^6})` lies in the dimension-3 Hasse–Weil–Weil band around
  `(p²)³+1`.
* **P4** Constructor cost grows as `O(p^6)` (dominated by the exhaustive
  `#E` point count), monotone in `p`.

## Kill criteria

* **K1** Any of G0–G5 fails for a non-degenerate instance → report the failure
  as a defect of the construction (not a pass); investigate whether the
  derivation or the code is wrong.
* **K2** Infeasibility: if the cover's degree, genus or homomorphism could not
  be established at all (neither from sources nor from derivation+verification)
  → state infeasibility and stop the lever, recording the negative; **do not
  substitute** a different (e.g. the quadratic genus-2 `F_{p^2}`) cover.

## Scope and disclosures

* Toy / synthetic public parameters only (`p` a small odd prime; full
  `F_{p^6}` point counts are `O(p^6)`). Measured at `p ∈ {5,7,11}`.
* **Deferred (named obstruction).** The explicit descended Weierstrass model
  `Y²=f(t) ∈ F_{p²}[t]` of degree 7/8, and a Mumford-arithmetic DLP round-trip
  on the genus-3 Jacobian of that model, are **not** produced: the
  desingularisation at the ramified/∞ places is subtle and its authoritative
  closed form (Momose–Chao / Thériault) was access-blocked. The DLP transfer
  (G5) is therefore verified in the proven decomposition model [pcc:unverified]
  `∏ E^{σ^i}`, not by Mumford arithmetic on an explicit `H`.
* **Density caveat.** P2 is the density **within** the Scholten family
  (parametrised by `α`). The density of *arbitrary* curves `E/F_{p^6}`
  (random `(A,B)`) isomorphic to a Scholten form is the sparse Momose–Chao
  density (needs a rational 2-torsion point and the two nonzero roots
  `σ`-conjugate) and is not measured here; a random-`(A,B)` sweep is a
  follow-up.
* No asymptotic or speed claim. This lever produces instances; the attack cost
  is lever 7's to measure.
