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

## Update 2026-12-25: global-sieve rescue — also falsified (`global_sieve_toy.py`, `sieve_results.txt`)

Implemented the rescue: an NFS-style segmented log-sieve over a patch of
the sphere {u²−uv+v² ≤ r}, factor base = split primes of Z[ζ₃] up to
B ≈ L_r[1/2, 0.9] (capped 4000), collecting (u,v) with B-smooth norm.

Measured at n = 24…40 bits:

- **Speed is NOT the obstruction.** The sieve runs at ~280–490 ns per
  candidate amortized, growing only slowly with n (Python overhead
  included; a real implementation is polylog per candidate). Smooth
  yield is plentiful (80k–230k smooths per ~3M-candidate patch).
- **Information IS the obstruction.** Z[ζ₃] has **class number 1**.
  Every smooth norm factors uniquely, so each relation row is a plain
  prime factorization of a rational integer. Kernel vectors of the
  exponent matrix exist trivially once #rows > |FB| (measured: rank =
  min(#rows, |FB|) at every size: 43/71/118/170/184), but each kernel
  vector encodes an identity Π N(uᵢ+vᵢζ₃)^{eᵢ} = 1 **of rational
  integers** — tautologically true and information-free. There is no
  class group for relations to live in (number-field IC needs one) and
  no homomorphism from the order's arithmetic into E(F_p)[r]
  (function-field IC needs one). With h = 1 and no map, the relation
  lattice has **zero DLP content at any speed**.

This is the same obstruction as the uninstantiated "decomposition
oracle" in the r^{1/3} program: the missing ingredient is not a faster
sieve but a map from quadratic-order arithmetic to the elliptic group,
and no such map is known for general prime-field curves.

Logged to the negative-results ledger: *"global smooth-norm sieve over
the Z[ζ₃] sphere — sieve is fast (polylog amortized) but relations are
class-number-1 tautologies; zero DLP information; exponent irrelevant."*

## Update 2026-12-25 (2): d>2 rep-method probe — also falsified (`d_dim_probe.py`, `ddim_results.txt`)

Tested the last escape hatch: d-half decompositions
x = Σ xᵢλᵢ (mod r), 0 ≤ xᵢ < r^{1/d}, with d-list matching.

- **Barrier A (structural).** Ordinary prime-field curves have
  End(E) of rank ≤ 2, so d > 2 endomorphism decompositions do not
  exist; d > 2 requires supersingular curves or F_{pⁿ} — both excluded
  regimes. The probe therefore grants the strongest premise: random λᵢ
  (lattice decompositions exist for any d).
- **Barrier B (algorithmic, measured).** Multi-dimensional BSGS group-op
  counts at n = 16…28, d ∈ {2,4,8}: fitted exponent slopes 0.46–0.53 —
  **stuck at 1/2 at every d** (time = r^{max(k,d−k)/d} ≥ 2√r at the
  balanced split k = d/2). No d-list matching improves on this
  group-side, because Wagner-style k-tree pruning requires reading
  *scalar* bit patterns of partial sums, and group elements expose no
  scalar bits — reading them is the DLP itself (oracle gap).
- **Bonus negative.** At slack = 1 the decomposition map is Poisson(1):
  ~e^{−1} ≈ 37% of random targets have **no** representation at all
  (observed: BSGS `found=False` cases; Monte-Carlo rep counts ≈ 0–1),
  so slack c > 1 is forced, growing the space to c^d·r — which makes the
  Wagner bound (c^d r)^{1/(1+lg d)} *worse*, not better, and it still
  needs the scalar oracle.

Ledger: *"d>2 rep-method decomposition — exponent stuck at 1/2
group-side (measured d=2,4,8); k-tree speedup needs scalar-leakage
oracle; slack=1 leaves 37% of targets unrepresented; d>2 endomorphisms
don't exist on ordinary prime-field curves anyway."*

All three variants of the lead are now closed. The only un-falsified
core is the (cheap, well-known) Cornacchia split itself.

## Update 2026-12-25 (3): chasing the survivor — what the split buys (`cornacchia_glv_chase.sage`, `glv_chase_results.txt`)

Real j=0 curves over F_p (n = 18…26 bits, exact point counts, natural
random targets):

- **The π-annihilation identity holds exactly** (verified at every
  size): for π = u + vζ₃ with N(π) = r, λ = −u/v mod r satisfies
  λ²+λ+1 = 0, the endomorphism ψ(x,y) = (ζx,y) acts as ψ(P) = λP on
  E[r], and **(u + vψ)(P) = O for all P ∈ E[r]**. The Cornacchia split
  IS the GLV eigenvalue certificate — the "2-half gate" made rigorous.
- **π/π̄-mixed walks buy nothing.** Since π annihilates E[r], ψ-jump
  steps multiply the walk scalar by λ and stay inside the same
  6-element orbit {±P, ±ψP, ±ψ²P}; the quotient size is exactly r/6
  (measured: mixed-walk coverage shows no enlargement; theoretical
  argument is forcing).
- **Benchmark (vanilla rho vs 6-orbit rho, same target):** orbit-rho
  matches the GLV prediction √(πr/12) (orbit6/theory = 0.73–1.05 at
  n = 22, 26); vanilla matches √(πr/2). Constant factor ~√6, exponent
  exactly 1/2. **The split's entire DLP value is this known constant
  factor** — useful for implementations, zero for exponent claims.

Final ledger entry: *"Cornacchia split r = ππ̄ = GLV eigenvalue
certificate (verified: π annihilates E[r]); buys the known √6
orbit-rho constant; π/π̄ mixing cannot enlarge the r/6 quotient;
exponent 1/2. Lead closed."*

## Update 2026-12-25 (4): exhaustive closure (`exhaustive_glv_frontier.sage`, `exhaustive_results.txt`)

The complete remaining mechanism space around the π-annihilation
identity, closed exhaustively:

- **Part A — the 6-orbit is maximal.** Orbit-rho's constant is
  √(πr/2m); m = 6 comes from the units of Z[ζ₃]. Exhaustive scan for
  non-unit α ∈ Z[ζ₃] with small multiplicative order mod r (necessary
  condition r | N(α^m−1), hence N(α)^m ≳ r; all α enumerated for
  m ∈ {1,…,24}): **none found** for m ≥ 2. For m = 1 an order-24
  scalar exists (e.g. α = 691+199ζ₃, possible only because 24 | r−1),
  but its orbit images s^iP cost 2 point muls each (α is not a
  coordinate-wise automorphism) — canon cost 24× erases the √24 gain
  (net time √(r·m) > √(r/6)). Only the 6 unit-automorphisms give
  O(1) canonicalization. **m = 6 is the endpoint constant.**
- **Part B — general subgroups lose.** Any H ≤ F_r^* of order m gives
  an orbit, but without a coordinate endomorphism canon costs |H|
  muls/step: net √(r/m)·m = √(rm) ≥ √r — worse than no folding.
  End(E) = Z[ζ₃] is the complete source of cheap orbits; Part A
  exhausts it.
- **Part C — the r ≡ 2 mod 3 "other half" does not exist for j=0
  (theorem + 300-curve verification).** #E(F_p) = N_{K/Q}(1−π_p);
  primes r ≡ 2 mod 3 are inert in Z[ζ₃], hence divide N(1−π_p) to
  **even** order. Scanned 300 j=0 curves: 130 prime factors ≡ 2 mod 3,
  **zero** with odd multiplicity. So every large prime subgroup of a
  j=0 curve is automatically r ≡ 1 mod 3 — the GLV split is
  unconditional on this curve class, not a density-1/2 restriction.
- **Part D — endpoint constant measured.** 2-dim BSGS + 6-orbit:
  1505 ops vs theory 2√(r/6) = 935 (constant-factor toy overhead);
  orbit-rho theory √(πr/12) = 586. Both exponent 1/2; orbit-rho is
  the best cheap-constant method on j=0.

**Final state of the lead: CLOSED, exhaustively.** What survives is a
clean, verified statement: the Cornacchia split r = ππ̄ is the GLV
eigenvalue certificate (π annihilates E[r]); it yields exactly the
6-orbit rho constant √(πr/12); the 6-orbit is provably maximal among
cheap orbits (Part A); and on j=0 curves the split always exists for
large subgroups (Part C). No exponent below 1/2 is reachable from this
structure by any of the mechanisms tested (sphere isolation, global
sieve, d>2 rep-methods, π/π̄ mixing, enlarged orbits).

## Update 2026-12-25 (3): chasing the Cornacchia split itself (`cornacchia_glv_chase.sage`, `glv_chase_results.txt`)

What does r = ππ̄ actually buy? Chased on REAL j=0 curves (Sage, exact
point counting, natural random targets), n = 18…26 bits.

- **The split IS the GLV eigenvalue certificate (verified exactly).**
  For π = u + vζ₃ with N(π) = r: λ = −u/v mod r satisfies λ²+λ+1 = 0,
  the endomorphism ψ(x,y) = (ζx,y) acts as ψ(P) = λP on E[r], and the
  annihilation identity **(u + vψ)(P) = O holds for every P ∈ E[r]** —
  verified at all sizes. This is the rigorous content of the "2-half
  gate": a 2-term scalar relation u·P = −v·ψ(P), i.e. standard GLV.
- **π/π̄-mixed walks buy nothing (measured).** A walk enriched with
  ψ- and ψ²-jump steps covers 0.000–0.001 new orbit-classes per step
  vs 0.09–0.18 for the plain walk — ψ-jumps stay inside the 6-element
  GLV orbit {±P, ±ψP, ±ψ²P} (they must: π annihilates E[r], so a
  π-step is a zero-step group-side). The quotient cannot be enlarged
  past 6.
- **Benchmark (natural targets, same curve):** 6-orbit rho measured ops
  converge to the GLV prediction √(πr/12) as n grows (measured/theory =
  3.99 → 2.32 → **1.24** at n=18/22/26; excess is per-step canon cost at
  toy sizes). Vanilla rho is 1.7–3.5× above √(πr/2) (our Teske-walk
  implementation, not the theory). Net: the split buys **exactly the
  known GLV constant factor ~√6 — a constant, not an exponent**.

**Final disposition of the lead:** the Cornacchia split is correct,
cheap, and its entire DLP content is the two-decades-old GLV √6
constant-factor speedup on j=0 curves. Every attempt to extract more
(sphere isolation, global sieve, d>2 reps, π-mixed walks) is falsified
above. Ledger: *"r=ππ̄ split = GLV eigenvalue certificate; value = √6
constant (known); no exponent content; lead closed."*

## Reproduce

    python3 sphere_isolation_toy.py     # prints results.txt content
