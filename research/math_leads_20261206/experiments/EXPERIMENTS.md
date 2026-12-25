# math_leads_20261206 — experiment batch 1 (preregistration)

Exploratory first-blood batch for the `research/math_leads_20261206/` lead
index. Ten experiments, each the first locally decisive measurement named by its
lead's own Experiment field. All are pure PARI/Sage computations on public
synthetic parameters (p = 2^31 - 1, y^2 = x^3 - 3x + 21, n = 2147487637, or
small surrogates); none touches the measured pipeline or any deployed system.

Protocol: run each script `batch1/E<n>.sage` with a wall-clock timeout of
15 minutes; record raw stdout under `results/E<n>.log`; write the gate
verdicts (SUPPORT / KILL / INCONCLUSIVE, per the lead's own gates) to
`RESULTS.md`. These runs are labelled exploratory: protocol and results are
published together in this pull request. No selection or speed claim is made
from a single run; a lead is only advanced or killed when its own gate or kill
threshold is met.

| # | Lead (id) | Experiment | Gate |
|---|-----------|------------|------|
| E1 | `rad-imaginary-quadratic-deep-rad-m51-1` | Ray class group Cl_𝔫(O) of the curve's own order, 𝔫=(π−1), Norm 𝔫 = n | record \|Cl_𝔫\| structure; SUPPORT if a Z/n quotient appears (transfer target exists), KILL if the ray class group is coprime to n |
| E2 | `w3-imaginary-quadratic-ii-3` | Class group of Z + n²O via quadclassunit(D·n²) | SUPPORT if the class number formula holds and a Z/n subquotient is present |
| E3 | `w3-quaternion-ii-1` | Cl(Z[π]) structure and exponent vs n−1 | record cyc/size/exponent; SUPPORT if exponent divides n−1 (character-theoretic FFT viable) |
| E4 | `w3-quaternion-ii-6` | Embedding spectrum: factor 952669163, conductor, Kronecker symbols, smallest ramified q | record the spectrum; SUPPORT if a ramified q ≡ −1 mod n-like mirror exists cheaply |
| E5 | `w3-imaginary-quadratic-ii-1` | E/Q: y² = x³ − 3x + 21 conductor, rank, generators, torsion (Heegner reservoir prereq) | SUPPORT if rank ≥ 1 with proven generator (known-log reservoir nonempty) |
| E6 | `rad-novel-smoothness-rad-m52-4` | Z[ζ₃₁] setup verification (p ≡ 1 mod 31, ord_p(2)=31, (p,ζ−2) degree 1, gcd(n,p−1)=1) + 0/1-lift norm smoothness vs random-integer control | SUPPORT if 0/1-lift norms are measurably smoother (largest-prime-factor ratio) than the control |
| E7 | `rad-novel-smoothness-rad-m52-3` | j(E) mod p, #E(F_p) = n, gcd(n, p−1), power-residue setup | record; SUPPORT if the power-residue smoothness set has density > the pair-sum baseline |
| E8 | `rad-difference-algebra-models-rad-m51-3` | Ore-ring F_{p²}{τ} ≅ M₂(F_p) representation kill (span dimension) | KILL if the span dimension is 1 (no compression), as the lead predicts |
| E9 | `rad-imaginary-quadratic-deep-rad-m52-2` | Small-analogue ray-class transfer at p ~ 2^12 with a small CM order | SUPPORT if E[π−1] ≅ F_p as O/(π−1)-module in the analogue |
| E10 | `math-summation-variety-geometry-m51-1` | Néron–Severi/Kum(E×E) quick check: ellcard, t, factor t²−4p | record; SUPPORT if the scalar-identity claim reproduces |
