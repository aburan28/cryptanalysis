# PREDICTIONS — FP6-JV-WALK-AND-TESKE-20261222

All predictions are frozen before implementation and measurement. No empirical claims are asserted here; every quantitative threshold is a preregistered hypothesis tagged `[pcc:unverified]`.

## P1 — Random Weak-Class Rarity
Since $|\mathbb{F}_{p^2}| / |\mathbb{F}_{p^6}| = p^{-4}$ (`1/2401` at `p=7`, `1/14641` at `p=11`, `1/28561` at `p=13`, `1/83521` at `p=17`), random ordinary full-$2$-torsion $\mathbb{F}_{p^6}$ curves will rarely lie in a `2`-isogeny class containing a $j \in \mathbb{F}_{p^2}$ weak curve (`< 5%` hit rate in the random census across all tested primes) `[pcc:unverified]`.

## P2 — `2`-Isogeny Walk Distances (Teske Trapdoor Hypothesis)
Across complete `2`-isogeny components rooted at ordinary full-$2$-torsion weak curves $j_0 \in \mathbb{F}_{p^2}$, `2`-volcano heights over $\mathbb{F}_{p^6}$ are expected to be small for small primes `p in {7, 11, 13, 17}`, so we predict the median $d_{\mathrm{walk}}$ is in `[1, 4]` and `>= 10%` at `d_walk > 4` will be **false** unless deep `2`-volcanoes occur frequently at `p in {13, 17}` `[pcc:unverified]`.

## P3 — Public Walk Cost vs Cover-Side Sieve Cost
Evaluating `Phi_2(j, Y)` root-finding + Vélu `2`-isogeny chain push takes $O(d_{\mathrm{walk}} \cdot \mathrm{poly}(\log p))$ `FPM`, which is expected to remain below `10%` of the cold JV sieve `FPM` once `p >= 11`, though at `p = 7` (tiny subgroup) it could be comparable `[pcc:unverified]`.

## P4 — Cold JV Sieve + LA vs `cyclefree_pollard_rho`
With an honest cold factor-base scan + exact `2`-sum relation collector + `2`-core `col_G`-pivot linear algebra charging every `F_p` multiplication, we predict `cyclefree_pollard_rho` will have lower total `FPM` than cold `walk + JV sieve + LA` at `p >= 11` (i.e., ratio `jv_total_fpm / rho_fpm > 1.0`), because generic `2`-sum index calculus does not achieve the asymptotic `O(p^2)` genus-3 cover speedup over $\sqrt{r}$ rho at these small toy sizes `[pcc:unverified]`.

## P5 — Exact Blind Recovery & Controls
All solved instances (main weak-class targets, `d_walk = 0` planted control, and A/A replicates) will achieve `100%` exact blind recovery `[x_recovered]G == Q` on the original curve $E$, and A/A replicate ratios will lie close to `1.0` `[pcc:unverified]`.
