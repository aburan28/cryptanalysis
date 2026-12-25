# PREDICTIONS: ODD-CHAR-SMITH-QUARTIC-20261222

Frozen before implementation and measurement (Commit 1).

## P1 — Split Ciani `V_4`-Quartic Obstruction (Family A)
- `L_{Q_A}(T) = L_{E_1}(T) L_{E_2}(T) L_{E_3}(T)` holds with `0` violations across all tested smooth curves.
- Because `L_{Q_A}(T)` always factors into three quadratics over `Z[T]`, Family A realizes **`0`** ordinary non-subfield `Res_{F_{q^3}/F_q}(E)` `L`-polynomials `1 - t_E T^3 + q^3 T^6` (unless `t_E` happens to be a subfield trace `s^3 - 3 q s` or splits over `Z`).

## P2 — `C_3`-Twisted Ciani `F_{q^3}`-Descent (Family B)
- `L_{Q_B}(T) = 1 - t_{E_1} T^3 + q^3 T^6` holds with `0` violations across all tested smooth curves (`q ∈ {5, 7, 11}`).
- Family B realizes **`>= 10.0%`** of distinct ordinary non-subfield `Res_{F_{q^3}/F_q}(E)` traces at `q ∈ {5, 7, 11}` (likely restricted by `2 | #E_1(F_{q^3})` from the rational 2-torsion point induced by `(y, w) ↦ (-y, w)`).

## P3 — `S_3`-Symmetric Subfield Slice (Family C)
- All smooth Family C curves (`α, β ∈ F_q`) have `t_{E_1} = s^3 - 3 q s` for some integer `s` with `|s| <= 2 sqrt(q)`, i.e. **`0`** non-subfield traces.

## P4 — Cold Blind DLP Recovery (Family B, `q ∈ {11, 13, 17, 19}`)
- `plane_quartic_ic` recovers `[x]G == Q` on `100%` of blind Stream A and Stream A' targets (plus planted control).
- Asymptotically, `Q_B(F_q)` has size `Θ(q)` while Pollard rho on `E_1(F_{q^3})` costs `Θ(q^{3/2})`. At small primes (`q = 11, 13`), relation collection overhead may exceed rho; by `q = 19` (`q^{3/2} ≈ 83`), we predict `plane_quartic_ic` will either beat rho or show a clearly falling `ic_ops / rho_ops` ratio with `q`.
