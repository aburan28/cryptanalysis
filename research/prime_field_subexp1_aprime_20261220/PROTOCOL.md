# Protocol: Straight-Line Program Complexity with Free Frobenius, Power, and Legendre Gates on `E(F_p)` (`SUBEXP1-A-20261220`)

- **Study ID:** `SUBEXP1-A-20261220`
- **Branch:** `research/prime-subexp1-aprime-20261220`
- **Origin:** `SUBEXP-1 remainder` (replacing geometric degree with straight-line-program (SLP) complexity equipped with free Frobenius and power/Legendre gates for approximate-homomorphism / vanishing-morphism maps on `E(F_p)`).
- **Standing:** Public synthetic toy curves only (`p in {1009, 4099, 16411}`). Every empirical count, rate, and summary carries `[pcc:unverified]`. No `PCC-*` identifier is minted (no coordinate-input ECDLP solver is built).

## 1. Research question

Low-degree polynomial and rational maps on ordinary prime-order elliptic curves `E(F_p)` cannot approximate additive homomorphisms `E(F_p) -> (F_p, +)` (or `(Z/rZ, +)`). However, algebraic geometric degree is not the same as computational complexity:
1. Over `F_p` itself, the `p`-th power Frobenius gate `x -> x^p` has geometric degree `p`, yet by Fermat's Little Theorem `x^p = x` for all `x in F_p`, so it is semantically the identity wire on `F_p`-rational inputs.
2. General power gates `x -> x^e` (`e in [2, p-2]`) and the Legendre gate `x -> x^{(p-1)/2}` have large geometric degree (up to `p - 2`) yet small SLP complexity `O(log p)` field multiplications.
3. On an anomalous curve `#E(F_p) = p` (positive control), Smart's `p`-adic lift computes an exact additive homomorphism `E(F_p) -> (F_p, +)` in `O(log p)` ring operations over `Z/p^2 Z`.

We test systematically whether low-SLP-complexity maps `f: E(F_p) -> F_p` (built from `T <= 8` arithmetic + Frobenius + power/Legendre gates across four structured families) can approximate an additive homomorphism `f(P + Q) = f(P) + f(Q) mod p` (and `mod r`) with agreement rate `>= 5%` (vs `1/p` random baseline) on ordinary prime-order curves `r = #E(F_p) != p`, contrasted with Smart's exact `O(log p)`-operation homomorphism on an anomalous curve `#E(F_p) = p`.

## 2. Curve selection and SLP families

### 2.1 Ordinary prime-order curves (`r != p`)
For each prime `p in {1009, 4099, 16411}`, deterministic seeded scan selects two independent ordinary prime-order short-Weierstrass curves `E: y^2 = x^3 + A x + B` over `F_p` (`4 A^3 + 27 B^2 != 0 mod p`, `r = #E(F_p)` prime, `r != p`) for A/A control (`target_set in {0, 1}`).

### 2.2 Anomalous positive-control curve (`#E(F_p) = p`)
For `p = 1009`, deterministic scan selects an anomalous curve `E_anom: y^2 = x^3 + A x + B` over `F_p` with `#E_anom(F_p) = p = 1009`, together with a non-canonical lift `\tilde{E}: y^2 = x^3 + \tilde{A} x + \tilde{B}` over `Z/p^2 Z` (`[p]\tilde{G} != O mod p^2`). Smart's map `phi(P) = (-X * Y^{-1} mod p^2) / p mod p` on `[p]\tilde{P} = (X : Y : Z)` is evaluated via complete projective formulas in `O(log p)` operations.

### 2.3 SLP model and four tested families (`T <= 8` gates)
Inputs for an affine point `P = (x, y) in E(F_p)` are wires `w_0 = x`, `w_1 = y`, `w_2 = 1` (with `O -> 0`). Gates are drawn from `{Add, Sub, Mul, AddConst, MulConst, Inv, Frob, Pow(e), Legendre}`, with `Frob(w) := w^p mod p` computed explicitly via modular exponentiation. To prevent trivial small-image collision artifacts (e.g., a 2-valued `{0, 1}` indicator has independent collision rate `3/8 = 37.5%` even for a uniformly random bit), every candidate SLP in Families A-D is required to be non-degenerate (`|Im(f)| >= min(p / 4, 128)` on a 512-point probe). We also measure the matched independent-draw baseline `indep_rate(f) = P_{X,Y,Z}(f(X) + f(Y) == f(Z))` alongside raw `agree_rate(f) = P_{P,Q}(f(P + Q) == f(P) + f(Q))` on `N = 10,000` seeded random pairs `(P, Q)` (`P, Q, P+Q != O`), for both `mod p` and `mod r`.

1. **Family A (`random-slp-pow-frob`, 256 SLPs per curve):** random SLPs of length `T in {4, 6, 8}` over all gate types including `Frob`, `Pow(e)`, and `Legendre`.
2. **Family B (`poly-slp`, 128 SLPs per curve):** low-complexity polynomial and rational SLPs of length `T <= 8` (`x, y, x^2, y^2, x y, x/y, (a x + b)/(c y + d)` and Horner chains).
3. **Family C (`legendre-weighted-slp`, 128 SLPs per curve):** Legendre-weighted SLPs of length `T <= 8` combining `L(u) = u^{(p-1)/2} mod p` with affine/rational coordinate weights (`c_1 x + c_2 y L(x + a) + ...`).
4. **Family D (`frobenius-twist-slp`, 128 SLPs per curve):** Frobenius-substituted and trace-zero-twist SLPs (`Frob(x), Frob(y), x^{(p+1)/2}, y L(x+a)`) of length `T <= 8`, paired with an exact Frobenius-identity check verifying `0` output differences when replacing every `Frob(w)` gate with `w`.

## 3. Controls

- **Positive control (Smart's `p`-adic lift on anomalous curve `#E(F_1009) = 1009`):** must achieve `100.0%` (`10,000 / 10,000`) additive agreement `phi(P + Q) == phi(P) + phi(Q) mod p` and non-constant image (`|Im(phi)| = p`) in `O(log p)` operations `[pcc:unverified]`.
- **Frobenius identity control:** replacing every `Frob(w)` gate (`w^p mod p`) with the identity wire `w` must yield `0` mismatches across all evaluated points and curves `[pcc:unverified]`.
- **A/A control:** two independent seeded ordinary prime-order curves (`target_set = 0, 1`) per prime `p in {1009, 4099, 16411}` `[pcc:unverified]`.
- **Low-entropy confounder control:** an explicit 2-valued `{0, 1}` Legendre indicator `(L(x) + 1)/2` is logged separately to verify that its ~`37.5%` raw agreement matches its independent-draw baseline (`|agree_rate - indep_rate| <= 2%`), confirming zero group-structure signal `[pcc:unverified]`.

## 4. Decision rule

- **Closure for tested SLP families:** on all ordinary prime-order curves (`r != p`), every tested non-degenerate `T <= 8` SLP has `mod p` additive agreement within `[0, 3/p]` (and well below `5%`), `0` non-constant exact homomorphisms exist, the anomalous Smart positive control achieves `100.0%` agreement, the Frobenius identity control records `0` mismatches, and `SubexpSlp.lean` compiles with `0 sorry` and standard axioms only `[pcc:unverified]`.
- **Open breakthrough lead (falsifier fired):** any non-degenerate `T <= 8` SLP on an ordinary prime-order curve (`r != p`) achieves `>= 5%` additive agreement (`mod p` or `mod r`, with positive excess over independent baseline) on two primes; stop and flag as an OPEN BREAKTHROUGH LEAD `[pcc:unverified]`.

## 5. Lean 4 obligation

`lean/SubexpSlp.lean` (core Lean 4 `v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only):
1. Any homomorphism from a finite cyclic/order-`r` group (element satisfying `r * x = 0` in an additive group or `g^r = 1`) into `(Z/pZ, +)` with `gcd(r, p) = 1` is identically zero.
2. On `F_p` (`ZMod p` / `Fin p` with prime `p`), Fermat's Little Theorem `x^p = x` makes the `p`-th power Frobenius gate `frobGate x := x^p mod p` semantically identical to the identity wire on all `F_p`-rational inputs.
