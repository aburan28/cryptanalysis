# Explicit descended Weierstrass model of the GHS genus-3 cover over `F_{p^2}`

- **Status:** `open` (construction verified abstractly; explicit model deferred)
- **Kind:** implementation gap + access/tool limit
- **Affected work:** lever 6 study `ghs-cover-fq6-20261208`
  (`suite/docs/highgenus/evidence/ghs-cover-fq6-20261208/`,
  `suite/src/highgenus/ghs_cover.rs`); consumed by lever 7 (genus-3 point
  decomposition over `F_{p^2}`)
- **Next action owner:** unassigned
- **Last updated:** 2026-12-09

## Problem

We can build and verify the GHS cover of `E : y²=x(x−α)(x−α^{p²})` over
`F_{p^6}` — genus 3, hyperelliptic, cover degree 4, `Jac(H) ~ Res_{F_{p^6}/F_{p^2}}(E)`,
`#E(F_{p^6}) = #Jac(H)(F_{p^2})` — but we do **not** yet emit the explicit
hyperelliptic Weierstrass model `Y²=f(t)` with `f ∈ F_{p^2}[t]` of degree 7/8
that lever 7's *native* hyperelliptic index-calculus engine (`ca-ic hec`,
`--model` supplied-curve path) would load and attack directly, and we do not do
a DLP round-trip by Mumford arithmetic on that model. The abstract transfer
(G5) is verified only in the decomposition model `∏ E^{σ^i}`.

Why blocked: the descent requires desingularising the `(ℤ/2)³` fibre product at
its ramified/∞ places to reach the canonical `Y²=f(t)` form; doing this by hand
is error-prone exactly at those places (the hyperelliptic involution's 8
Weierstrass points are not all affine). The authoritative closed form
(Momose–Chao "Scholten forms" eprint 2005/277; Thériault) was access-blocked:
the eprint/IACR/CORE full-text PDFs returned HTTP 403 under this session's
egress policy, and Diem's preprint index 404'd.

## Evidence and uncertainty

- **Observed:** `suite/src/highgenus/ghs_cover.rs` + `fixtures.json`: 12 toy
  instances (`p=5,7,11`) pass G0–G5; genus 3 and hyperellipticity recomputed
  per instance by Riemann–Hurwitz; `#E(F_{p^6}) = #Jac(H)(F_{p^2})`.
  `[pcc:unverified]`
- **Derived or proved:** genus 3, hyperelliptic, cover degree 4, and
  `Jac(H) ~ Res_{F_{p^6}/F_{p^2}}(E)` from Riemann–Hurwitz on the `(ℤ/2)³`
  cover plus the character decomposition (3 genus-1 + 4 genus-0 pieces). The
  explicit `f(t)` is **not established**.
- **Suspected explanation:** the model is a classical Scholten/Momose–Chao
  construction; a correct closed form exists in the (blocked) sources.
- **Missing capability:** the explicit `F_{p^2}[t]` model, or an in-code
  desingularisation verified by matching the model's point counts to
  `#E(F_{p^6})`.
- **What this evidence does not establish:** that lever 7's native engine can
  run on these instances as-is (it needs the explicit model); and the
  divisibility check, computed via the decomposition identity, is not an
  independent recomputation from an explicit `H`.

## What would unblock it

- [ ] An explicit `Y²=f(t)`, `f ∈ F_{p^2}[t]` of degree 7/8, built from
  `(p, α)`, whose point counts over `F_{p^2}, F_{p^4}, F_{p^6}` give an
  L-polynomial with `#Jac(F_{p^2}) = #E(F_{p^6})` on every toy instance
  (independent of the decomposition identity).
- [ ] A DLP round-trip `E(F_{p^6}) → Jac(H)(F_{p^2}) → d` by Cantor/Mumford
  arithmetic on that model.

Meeting both would make the fixtures directly consumable by lever 7's native
hyperelliptic engine and would turn the divisibility check into an independent
recomputation. Access to the Momose–Chao / Thériault closed form (via an
authenticated route or a supplied PDF) would be the fastest unblocker.

## Concrete code-checkable route found (2026-12-09, not yet implemented)

The explicit model need NOT come from the blocked sources: it is derivable in
`k = F_{p²}` coordinates from the σ-invariant elementary symmetric functions of
`(y₀,y₁,y₂)`. With `gᵢ(x)=x(x−αᵢ)(x−α_{i+1})`, `N(x)=∏(x−αᵢ)` and the
power-sum/elementary-symmetric identities, `H` satisfies (all coefficients in
`F_{p²}`, being symmetric in the Frobenius orbit):

- **R1** `e₁² − 2e₂ = G₂(x)`, `G₂ = Σ gᵢ` (deg 3)
- **R2** `e₂² − 2e₁e₃ = G₂b(x)`, `G₂b = Σ_{i<j} gᵢgⱼ` (deg 6)
- **R3** `e₃² = ∏ gᵢ = x³ N(x)²` (deg 9)

where `e₁=Σyᵢ` (the ι-odd hyperelliptic coordinate `Y`), `e₂=Σyᵢyⱼ` (ι-even),
`e₃=∏yᵢ` (ι-odd). Eliminating `e₂,e₃` (`e₂=(e₁²−G₂)/2` from R1; then R2,R3)
gives an explicit k-rational plane model `Φ(x,Y)=0`, and the ι-quotient is the
genus-0 curve

- **Q** `((e₂²−G₂b)/2)² = (G₂ + 2e₂)·x³ N(x)²`  in `(x, e₂)`, `e₂=(Y²−G₂)/2`.

A rational parametrisation `t` of `Q` (genus 0, has the k-point `x=α₀,…`→its
image) then turns `Y² = G₂(x)+2e₂` into the hyperelliptic `Y²=f(t)`.

## What would unblock it (updated)

- [ ] Implement R1–R3 over `F_{p²}` from `α` (symmetric functions `s₁,s₂,s₃`
  of the orbit are in `F_{p²}`), count `#H(F_{p²})` from the symmetric model
  with correct singular/∞ corrections, and check it equals the value predicted
  by the `Res_{K/k}(E)` L-polynomial (computed from `E`'s `F_{p^6}` Frobenius).
  Note: a full L-poly check needs `#H` over `F_{p⁴}` too, which is
  `O(p⁸)` by brute force — infeasible for toy `p`; use the predicted L-poly
  from `E` instead and check only `#H(F_{p²})`.
- [ ] Parametrise `Q` rationally over `F_{p²}` → `t`, emit `Y²=f(t)`, and run a
  Mumford-arithmetic planted-DLP round-trip on `Jac(H)(F_{p²})`.

## Next discriminating step

- **Action:** implement R1–R3 and the `#H(F_{p²})`-vs-predicted check first
  (small, self-contained); only then the `Q` parametrisation and Mumford
  round-trip.
- **Inputs and controls:** the toy instances in `fixtures.json`; control is
  `#E(F_{p^6})` and the `Res(E)` L-polynomial computed from `E`.
- **Stop condition:** `#H(F_{p²})` from the explicit model matches the
  predicted value on `p=5,7` → the explicit k-rational model is confirmed; a
  mismatch is a defect to debug, not a pass.
- **Recheck trigger:** the R1–R3 check coded, or source access restored.

## Status note (2026-12-09)

A code-checkable route exists (above) but was **not implemented or verified
this session**; this is recorded as the concrete path forward, **not** as a
completed or partial claim that the explicit model has been produced. The
abstract construction (genus 3, hyperelliptic, cover degree 4,
`#E = #Jac` via the decomposition) is the only part verified this session.

## Resolution and history

- 2026-12-09: opened. Abstract construction verified; explicit model deferred.
