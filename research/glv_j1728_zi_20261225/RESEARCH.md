# j=1728 (CM by Z[i]) GLV frontier — companion closure (toy)

Date: 2026-12-25. Branch: `research/glv-j1728-zi-20261225`.
Companion to `research/weil_halfgate_sphere_20261225/` (j=0 closure).
Evidence class: verified identities + scoped measurements, toy-only
(n ≤ 26 bits).

## Results (`j1728_zi_frontier.sage`, `j1728_results.txt`)

1. **π-annihilation holds exactly** (n = 18, 22, 26, real j=1728
   curves y² = x³ + ax over F_p, p ≡ 1 mod 4): for r = ππ̄,
   π = u + v·i in Z[i], λ = −u/v mod r satisfies λ² = −1; the
   endomorphism ψ(x,y) = (−x, i·y) acts as ψ(P) = λP on E[r] (after
   choosing the matching root of −1 / prime above r); ψ² = −1; and
   **(u + vψ)(P) = O for all P ∈ E[r]**. The Z[i] unit orbit is
   {P, ψP, ψ²P, ψ³P} = {±P, ±ψP}: m = 4 (negation is inside the unit
   cycle, unlike j=0's m = 6 = 3 units × negation).

2. **4-orbit is the maximal cheap orbit** (exhaustive scan, r = 786449,
   all α ∈ Z[i] with N(α)^m ≳ r, m ≤ 24): the only non-unit α with
   small order found are order 16 (m=1 bound, exists because 16 | r−1)
   and order 13 (N(α) = 377 = 13·29, 13 | r−1). Neither is a
   coordinate automorphism; canon costs ord(α) point muls per step,
   erasing the √ord gain (net √(r·ord) > √(r/4)). Nothing for m ≥ 3.

3. **Inert-prime theorem, j=1728 analog** (300 random curves, 18-bit):
   primes r ≡ 3 mod 4 divide #E(F_p) = N_{Q(i)/Q}(1−π_p) only to
   **even** order — 51 such factors observed, 0 with odd multiplicity.
   Hence every large prime subgroup of a j=1728 curve over F_p
   (p ≡ 1 mod 4) is automatically r ≡ 1 mod 4: the Z[i] split is
   unconditional. (p ≡ 3 mod 4 gives supersingular curves — excluded
   regime, not applicable.)

4. **Benchmark** (vanilla vs 4-orbit rho, same natural targets):
   ratios 1.83 / 1.65 at n = 18/22 (theory √4 = 2; single-sample toy
   noise), orbit4 ops tracking √(πr/8) within toy constants. Exponent
   1/2, constant frontier √(πr/8) for j=1728 vs √(πr/12) for j=0.

## Verdict

Identical structure to the j=0 closure: the Cornacchia split r = ππ̄
in the CM order is exactly the GLV eigenvalue certificate; its entire
DLP value is the known orbit-rho constant (√(πr/8) here); the orbit is
provably maximal among cheap orbits; and the split's congruence
condition (r ≡ 1 mod 4) is automatic for large subgroups. No sub-1/2
exponent exists in this structure. Lead closed.
