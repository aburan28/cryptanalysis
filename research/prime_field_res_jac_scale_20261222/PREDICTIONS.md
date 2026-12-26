# RES-JAC-SCALE-N3-N5-20261222 — Pre-registered Predictions

All numeric estimates below are pre-run expectations `[pcc:unverified]`.

## P1 — `n = 3` Slice Density Scaling (`(a_1, a_2) = (0, 0)`)

By equidistribution of Frobenius traces in `USp(6)` (Sato–Tate heuristic),
`(a_1, a_2)` spreads over a region of area `Θ(q^{3/2})`, so naively each
constraint cuts density by `O(q^{-1/2})` to `O(q^{-1})`, while under the
point-count uniformity heuristic on `P(C)` the slice density decays as
`O(q^{-2})` (specifically `q = 5: ~4.0%`, `q = 7: ~2.0%`, `q = 11: ~0.83%`,
`q = 13: ~0.59%` `[pcc:unverified]`).

- **Predicted:** Plane-quartic `(a_1, a_2) = (0, 0)` slice density at `q = 13`
  is `<= 1.0%` (`<= 0.01`) `[pcc:unverified]`.

## P2 — Odd-`q` Hyperelliptic Even-`t_E` Parity Law

In PR `#3286`, odd-`q` genus-3 hyperelliptic curves only hit even `t_E`
`[pcc:unverified]`. However, Galois factorization pattern `(5, 3)` on the
8 Weierstrass points yields trivial `J(C)[2](F_q)` and odd `W_3 = 3`, which
allows odd `t_E` in principle (`#J(C)(F_q) = q^3 + 1 - t_E` odd).

- **Prediction (null hypothesis to falsify):** Odd-`q` hyperelliptic curves at
  `q = 11` and `q = 13` continue to hit `0` odd ordinary non-subfield `t_E`
  values `[pcc:unverified]`. If any odd `t_E` hit occurs (especially via a
  degree-`(5, 3)` factorization pattern), the parity falsifier triggers cleanly
  with an explicit witness curve!

## P3 — Plane Quartic Parity Coverage

- **Predicted:** Smooth plane quartics hit BOTH even and odd ordinary
  non-subfield `t_E` values at `q = 5, 7, 11, 13` `[pcc:unverified]`.

## P4 — `n = 5` Sparsity Collapse (`(a_1, a_2, a_3, a_4) = (0, 0, 0, 0)`)

For `Res_{F_{q^5}/F_q}(E)`, four simultaneous trace constraints must vanish.

- **Predicted:** Observed `(a_1, a_2, a_3, a_4) = (0, 0, 0, 0)` slice density
  is on the order of `q^{-4}` (or lower): `< 10%` at `q = 2` and `< 3%` at
  `q = 3` `[pcc:unverified]`.
