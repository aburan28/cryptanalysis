# math_leads_20261206 — experiment batch 1 results

Exploratory runs of `EXPERIMENTS.md` (Sage/PARI, public synthetic
parameters, single runs, no speed claim). Verdicts use each lead's own gate or
kill threshold. All claims in this file are unverified assertions
[pcc:unverified].

| # | Verdict | What was measured |
|---|---------|-------------------|
| E1 | **KILL** (ray-class transfer target absent) | Cl_𝔫(O_K) for 𝔫=(π−1): cyc = [6225566656764, 2], order 12 451 133 313 528 = h·(n−1)/4. **gcd(order, n) = 1**: there is no Z/n quotient, so the ray-class group is not a transfer target for the order-n subgroup as the lead's gate required. (D/n) = 1 (n splits); Norm(π−1) = n confirmed. |
| E2 | **KILL** (Z/n subquotient absent; formula confirmed) | Cl(Z+n²O): order 49 804 533 254 112 = 23192·(n−1) exactly — the class number formula holds, but the extra factor is (n−1), coprime to n; the additive Z/n subquotient the lead wanted is not present. |
| E3 | **INCONCLUSIVE (gate fails)** | Cl(Z[π]) has order 23192, cyc [11596, 2], exponent 11596 = 2²·13·223. n−1 = 2²·3·7·25565329 does not contain 13 or 223, so the exponent does not divide n−1: character-theoretic FFT elimination needs a field extension, not just characters over Z/n. |
| E4 | **RECORDED** | Conductor of Z[π] in O_K is 3 (D = 9·D_K, D_K = −952669163 = −773·1232431, both fundamental-part primes ramified). Kronecker (D/3) = 0 (3 is the conductor, ramified). Smallest ramified prime of K is 773 — far from a q ≡ −1 mod n mirror; the Deuring-avatar gate stays open, unpriced. |
| E5 | **KILL** (reservoir empty) | E/Q: y² = x³ − 3x + 21 has conductor 188784, **rank 0** (both mwrank proof=False and analytic rank agree), trivial torsion. The rational known-log reservoir the Heegner lead wanted is empty; its own gate (rank ≥ 1 with generator) fails. |
| E6 | **KILL** (not smoother) | Setup verified (p ≡ 1 mod 31, ord_p(2) = 31, (p, ζ−2) degree 1, gcd(n, p−1) = 1). But 0/1-lift norms into Z[ζ₃₁] over 200 samples are **less** smooth than the random-integer control (median log(lpf)/log(norm) 0.691 vs 0.598). The Mersenne-cyclotomic smoothness premise fails its gate. |
| E7 | **SUPPORT (setup only)** | j(E) = 1390704497 (ordinary, not special), #E(F_p) = n confirmed, gcd(n, p−1) = 1, p−1 = 2·3²·7·11·31·151·331, QR density among x-coordinates 0.4995. The power-residue smoothness density question is still open; only the prerequisites hold. |
| E8 | **KILL (as designed)** | The F_p-span of {x(P)} over the 751-point factor base is 1-dimensional: the Ore/M₂(F_p) picture stores x(P) in F_p itself, no compression. The lead priced itself to kill; the kill is confirmed. |
| E9 | **SUPPORT (analogue)** | Small analogue found: D_K = −43, p = 4703, t = 137, E: y² = x³ − 3x + 8 has #E = 4567 (prime, cyclic), End(E) the maximal order of disc −43, and E(F_p) = ker(π−1) with Norm(π−1) = #E. The module-structure claim E[π−1] ≅ F_p holds in the analogue; the p = 2^31 − 1 instantiation stays open. |
| E10 | **SUPPORT (basics)** | #E(F_p) = n prime, t = −3989, D = t²−4p = −9·952669163, E ordinary, j-invariant recorded. The Néron–Severi/Kummer prerequisites reproduce. |

## Batch-1 net effect on the lead index

- Killed by their own gates: the ray-class Z/n transfer (E1), the Z+n²O
  subquotient (E2), the rational Heegner/Mordell–Weil known-log reservoir (E5),
  and the cyclotomic 0/1-lift smoothness (E6). The Ore-ring representation was
  killed exactly as priced (E8).
- Still alive with support or open gates: the small-analogue ray-class
  transfer E[π−1] ≅ F_p (E9 — the strongest positive signal of the batch), the
  power-residue setup (E7), the Cl(Z[π])-FFT with extension (E3 — needs
  characters over an extension, not a kill), and the recorded embedding
  spectrum (E4).

Raw logs: `results/E*.log`. Scripts: `batch1/E*.sage`.
