# Weil "half-gate" 2D-sphere isolation — scoped negative (toy)

Date: 2026-12-25. Branch: `research/weil-halfgate-sphere-20261225`.
Evidence class: **scoped negative, toy-only** (r up to 48 bits). Not a
growing-size security statement; see "What would rescue it" below.

## Claim under test

Split the prime subgroup order as a norm in Z[ζ₃],

    r = π·π̄,   π = u + v·ζ₃,   |u|,|v| ≈ √r   (requires r ≡ 1 mod 3),

then use a character-twisted Weil "2-half gate"

    W_{Mv} = ζ₃^{1−D_v} · J(v) · W_v

to "isolate" π inside a 2D sphere, with the complexity model
Y^d ≈ 2^{n/2} ⇒ min_α (3/α + α/2) = √6, i.e. a hoped-for exponent
1/√6 ≈ 0.408 < 1/2 (Pollard rho).

## What was measured (`sphere_isolation_toy.py`, `results.txt`)

1. **Split step works and is cheap.** Cornacchia in Z[ζ₃]
   (Tonelli–Shanks for √(−3) mod r, then half-GCD on the lattice
   u ≡ −t·v (mod r), t²+t+1 ≡ 0) recovers a valid signed π for every
   prime r ≡ 1 mod 3 tested (n = 24…48 bits). Cost: one modular sqrt —
   negligible against everything else. Density caveat: only r ≡ 1 mod 3
   splits (≈ all subgroup orders of j=0/CM-by-Z[ζ₃] curves; ~1/2 of
   arbitrary primes).

2. **The 2D sphere contains Θ(r) candidates — this kills the claim as
   stated.** Exact counts of #{(u,v) ∈ ℤ² : u²−uv+v² ≤ r} for n ≤ 32 and
   the provable area asymptotic 2π/√3 · r beyond give

       sphere(r)/r = 3.628 = 2π/√3   (constant across all n),
       log₂(sphere)/n → 1.0          (fitted 1.02–1.05 over n=24…48).

   So any isolation procedure that evaluates a per-candidate gate pays
   Ω(r · gate_cost) — strictly worse than rho's O(r^{1/2}) group ops.
   A single Jacobi-symbol evaluation (the J(v) factor) already costs
   ~2–5 µs; multiplied by Θ(r) candidates this is hopeless even at toy
   sizes, and the *exponent* (not the constant) is what fails.

3. **The √6 optimization does not apply to this geometry.**
   min_α (3/α + α/2) = √6 is a two-list birthday tradeoff. A birthday
   split of a Θ(r)-sized candidate set still needs Θ(r^{1/2}) work per
   side; it cannot yield r^{1/√6}. The premise Y^d ≈ 2^{n/2} with d = 2
   gives Y ≈ 2^{n/4} per list and total work ≥ 2^{n/2} — rho's exponent,
   not below it.

## Verdict

**Falsified as stated.** The norm split r = ππ̄ is real and cheap, but
"2D sphere isolation" of π among Θ(r) lattice points via a
per-candidate Weil/Jacobi gate has exponent 1, not 1/√6. No sub-rho
mechanism is present. Logged to the negative-results ledger: *"Weil
half-gate sphere isolation — fails at candidate-count step; sphere =
(2π/√3)·r points; exponent 1."*

## What would rescue it (not pursued; would need a new mechanism)

- A **global sieve** over the sphere whose total cost is sublinear in
  the sphere size (analogous to how NFS sieves a whole region per
  relation) — the formula W_{Mv} = ζ₃^{1−D_v}J(v)W_v as given is a
  pointwise phase, not a sieve.
- A **d > 2 generalization** where Y^d ≈ 2^{n/2} with Y ≈ 2^{n/(2d)}
  and an actual d-list matching algorithm (rep-method style). In 2D no
  such structure exists.
- Restriction to a **measure-zero subclass** of targets — excluded by
  the natural-arbitrary-target rule for performance claims.

## Reproduce

    python3 sphere_isolation_toy.py     # prints results.txt content
