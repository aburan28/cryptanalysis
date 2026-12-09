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

## Next discriminating step

- **Action:** either obtain the Momose–Chao/Thériault closed form, or implement
  the genus-0 `ι`-quotient rational parametrisation `t` in code and compute `f`
  by clearing `Y²=x·s²` to a polynomial, then verify by point-count matching.
- **Inputs and controls:** the toy instances already in `fixtures.json`; the
  control is `#E(F_{p^6})` computed directly on `E`.
- **Stop condition:** a model whose point counts match on `p=5,7` is success;
  a mismatch is a defect to debug, not a pass.
- **Recheck trigger:** source access restored, or the parametrisation coded.

## Resolution and history

- 2026-12-09: opened. Abstract construction verified; explicit model deferred.
