# PREDICTIONS — ODD-GHS-AND-HUMBERT-G5-20261222

Pre-registered before running any code (Commit 1).

1. **P1 (Odd-char GHS genus floor at $n = 3$):** Across random ordinary curves $E/\mathbb{F}_{q^3}$ with Galois-orbit-size-3 $j$-invariant, the generic full Kummer pullback genus is $g \ge 5$ (even for full `(1,1,1)` 2-torsion, $|\mathcal{B}| = 6 \implies g = 5$; for `(1,2)` and `(3)`, $|\mathcal{B}| \in \{8, 10\} \implies g \in \{9, 13\}$). The density of general ordinary curves admitting a $g \le 3$ GHS Kummer pullback cover is expected to be `< 5%` (well below `50%`).
2. **P2 (Odd-char GHS genus floor at $n = 5$):** Across random ordinary curves $E/\mathbb{F}_{q^5}$, the full Kummer pullback genus stays strictly above $5$ (`g >= 33` for the full $2^5$-cover; quadratic norm cover `g >= 7`), so no `> 50%` density family attains $g \le 5$.
3. **P3 (Exponent crossover arithmetic):** At $n = 3$, $E_{\mathrm{IC}}(g, 3) = 2 - 2/g < 3/2$ holds iff $g \le 3$ ($g = 3 \implies 4/3 < 3/2$; $g = 4 \implies 3/2 = 3/2$; $g = 5 \implies 8/5 > 3/2$). At $n = 5$, $2 - 2/g < 5/2$ holds for all $g \ge 1$ asymptotically, but the $g$-dependent relation-collection overhead prevents practical crossover at small $q$.
4. **P4 (Twisted-Humbert $g = 5$ Kani–Rosen identity):** Every constructed $V_4$-cover $C: y_1^2 = f_1(x),\; y_2^2 = f_2(x)$ over $\mathbb{F}_q$ with disjoint separable degree-4 polynomials satisfies $a_1(C) = a_1(C_1) + a_1(C_2) + a_1(C_3)$ identically (`100%` of instances).
5. **P5 (FPM comparison on $\mathbb{F}_{q^4}$):** At $q \in \{13, 17, 19\}$, cold `cyclefree_pollard_rho` over $E(\mathbb{F}_{q^4})$ beats the twisted-Humbert genus-5 cover IC in exact $\mathbb{F}_q$ `FPM` by a large margin (expected `> 10x`), so the pre-registered falsifier is **not triggered**.
6. **P6 (A/A control):** The two independent seed streams at $q = 13$ agree within `15%` on median `FPM` ratios.
