# Protocol: Decoder Transport Across Curve Models and a 2-Isogeny Class (`L10-DECODER-TRANSPORT-20261220`)

- **Study ID:** `L10-DECODER-TRANSPORT-20261220`
- **Branch:** `research/prime-l10-decoder-transport-20261220`
- **Standing:** Public synthetic toy curves only (`p in {131071, 262147}`, cofactor `4 * r` with prime `r`). Every empirical count and ratio carries `[pcc:unverified]`. No `PCC-*` identifier is minted.

## 1. Research question

Fixing the smooth set `S_3` on elliptic curves over `F_p` (`p in {131071, 262147}`, group order `4 * r` with large prime `r`) that simultaneously admit Short Weierstrass, Montgomery, and complete Twisted Edwards models, and transporting targets across a chain of three `2`-isogenous curves `E_0 -> E_1 -> E_2` via explicit Velu `2`-isogenies, does changing the curve model or moving to a `2`-isogenous curve cut charged `m = 3` meet-in-the-middle (MITM) decomposition cost (in both group operations and field multiplications, additions, and inversions) by `>= 2x`?

## 2. Curves, models, and 2-isogeny chain

For each prime `p in {131071, 262147}` (`p = 3 mod 4`), we select two independent curves (`curve_idx in {0, 1}`) in Montgomery form `M_0: B y^2 = x^3 + A x^2 + x` with `B = -1 mod p`, `a_E = (A + 2) / B` a quadratic residue in `F_p`, `d_E = (A - 2) / B` a quadratic non-residue in `F_p`, and `#M_0(F_p) = 4 * r` with `r` prime:

- `p = 131071`: `A = 46` (`r = 32797`) and `A = 64` (`r = 32713`), `|S_3| = 64`.
- `p = 262147`: `A = 31` (`r = 65423`) and `A = 66` (`r = 65563`), `|S_3| = 80`.

Because `a_E` is a square and `d_E` is a non-square in `F_p`, the twisted Edwards addition law on `T_0: a_E u^2 + v^2 = 1 + d_E u^2 v^2` is complete (exception-free) on `T_0(F_p)`, and the birational maps `W_0 <-> M_0 <-> T_0` are total group isomorphisms on `F_p`-rational points:

1. **Montgomery to Short Weierstrass (`M_0 -> W_0`):**
   `a_0 = (3 - A^2) / (3 B^2)`, `b_0 = (2 A^3 - 9 A) / (27 B^3)`, `(x, y) -> (x / B + A / (3 B), y / B)`.
2. **Montgomery to Twisted Edwards (`M_0 -> T_0`):**
   `a_E = (A + 2) / B`, `d_E = (A - 2) / B`, `O -> (0, 1)`, `(0, 0) -> (0, -1)`, `(x, y) -> (x / y, (x - 1) / (x + 1))`.
3. **Explicit Velu 2-isogeny chain (`E_0 -> E_1 -> E_2`):**
   - `phi_0: E_0 -> E_1` has kernel `{O, (x_0, 0)}` where `(x_0, 0)` is the image of `(0, 0) in M_0`.
   - Let `P_4 in E_0` be the image of the order-4 point `(1, sqrt(a_E)) in M_0`. Its image `T_1 = phi_0(P_4)` is a non-backtracking `F_p`-rational 2-torsion point on `E_1`.
   - `phi_1: E_1 -> E_2` is the Velu 2-isogeny with kernel `{O, T_1}`. All three `j`-invariants `j(E_0), j(E_1), j(E_2)` are checked pairwise distinct, and because `gcd(2, r) = 1`, `phi_0` and `phi_1` restrict to group isomorphisms on the prime-order subgroup `G_r` `[pcc:unverified]`.

## 3. Experimental arms and cost accounting

On each `(p, curve_idx)`, we fix a generator `G` of `G_r`, a deterministic seeded smooth set `S_3 = {P_0, ..., P_{B-1}} subset G_r`, and `256` deterministic seeded targets `Q_0, ..., Q_{255} in G_r`. All five arms run the identical `m = 3` MITM decoder (build the `B (B + 1) / 2` pair table `P_i + P_j`, then for each target `Q` probe `Q - P_k` for `k = 0..B-1` until the first match or exhaustion):

1. **`sw_e0` (baseline):** Short Weierstrass `E_0` (affine addition: `3M + 6A + 1I`).
2. **`mont_e0`:** Montgomery `M_0` (`B = -1`, affine addition: `3M + 7A + 1I`), using `S_3` and targets transported via `W_0 -> M_0`.
3. **`ed_e0`:** Twisted Edwards `T_0` (complete affine addition with 2-way Montgomery batch inversion: `12M + 4A + 1I`), using `S_3` and targets transported via `W_0 -> M_0 -> T_0`.
4. **`sw_e1`:** Short Weierstrass `E_1`, using `S_3` and targets transported via `phi_0`.
5. **`sw_e2`:** Short Weierstrass `E_2`, using `S_3` and targets transported via `phi_1 o phi_0`.

Every arm charges exact counts `(group_ops, muls, adds, invs)` across the full decode (pair-table build, target transport, and online probes), plus the integer weighted field-operation cost:
`weighted_fops = 10 * muls + adds + 200 * invs`
(representing `1 inv = 20 mul`, matching Fermat inversion at 17-18 bits, and `1 add = 0.1 mul`).

## 4. Controls

- **Homomorphism verification:** Unit tests verify `phi(P + Q) == phi(P) + phi(Q)` on `100%` of point pairs of a small cofactor-`4r` curve (`p = 107`) for `W <-> M <-> E` and for the Velu 2-isogeny chain `E_0 -> E_1 -> E_2`, and on `100%` of `S_3 x S_3` pairs for every measured curve (`0` failures required).
- **Exact decomposition parity:** Every target `Q` must yield the exact same hit/miss status and triple indices `(i, j, k)` across all five arms, with `P_i + P_j + P_k == Q` checked in each arm (`0` mismatches required) `[pcc:unverified]`.
- **A/A control:** Two independent cofactor-`4r` curves per prime (`curve_idx in {0, 1}`), plus a disjoint-seed target batch on `sw_e0` for the Otto harness negative control.

## 5. Decision rule

- **Closed (no `>= 2x` transport gain):** P1 and P2 hold on every `(p, curve_idx)`, all controls pass, `otto audit` passes, and `lean/DecoderTransport.lean` compiles with `0 sorry` and standard axioms only.
- **Open lead (falsifier fired):** Any curve model or 2-isogenous curve achieves `>= 2.0x` reduction (ratio `<= 0.50`) in charged `weighted_fops` end-to-end with all controls passing; halt and report as an open lead.

## 6. Lean 4 obligation

`lean/DecoderTransport.lean` (core Lean 4, zero external dependencies, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only): establish identically over any commutative ring with invertible `3` and `B` that the Montgomery-to-Short-Weierstrass birational map `(x, y) -> (x / B + A / (3 B), y / B)` maps every point satisfying `B y^2 = x^3 + A x^2 + x` onto the Short Weierstrass curve `Y^2 = X^3 + a X + b` with `a = (3 - A^2) / (3 B^2)` and `b = (2 A^3 - 9 A) / (27 B^3)` `[pcc:unverified]`.
