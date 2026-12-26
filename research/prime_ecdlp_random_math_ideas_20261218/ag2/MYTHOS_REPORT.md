# Prime-field ECDLP idea-assessment report — assigned entries 10–18

**Scope statement.** The message supplies nine entries (numbered 10–18, arXiv 2612.26317 … 2612.26956). Exactly nine cards follow, in the supplied order. No cards are fabricated for numbers 1–9 or 19–71, which were not supplied. Nothing below was obtained by browsing; all citations of prior art are from training knowledge and are listed at the end as "relied upon", not "verified this session". No experiments were run; every prediction is tagged [pcc:unverified].

## 0. Standing instance, baselines, and conventions (shared by all cards)

- **Instance.** $E: y^2=x^3+ax+b$ over $\mathbb F_p$, $p\ge 5$ prime; $P\in E(\mathbb F_p)$ of prime order $\ell\approx p$; $Q=kP$ unknown $k$. Standing non-degeneracy: $\ell\ne p$ (non-anomalous), embedding degree large (no MOV/Frey–Rück), $j\notin\{0,1728\}$ unless stated. **Verification of any claimed scalar:** accept $k$ iff $[k]P=Q$ (one scalar multiplication, $\approx 1.5\log_2 k$ group operations; constant-cost certificate). [pcc:unverified]
- **Generic baseline (same target).** Pollard rho: expected $\sqrt{\pi\ell/2}\approx1.25\sqrt{\ell}$ group operations; $\approx0.886\sqrt{\ell}$ with the negation map (Bernstein–Lange–Schwabe heuristics); memory $O(1)$ with distinguished points; linear parallel speedup. Automorphism speedup $\sqrt{|\mathrm{Aut}(E)|}\le\sqrt6$ only for $j\in\{0,1728\}$.
- **Best relevant IC baseline over prime fields.** Summation-polynomial (Semaev) index calculus with a polynomially-defined factor base, as in Petit–Kosters–Messeng (PKC 2016, "PKM"); its reported heuristic cost is not below rho for any parameter range; Semaev's 2015 sub-exponential claim has no accepted analysis. Hence rho is the practical bar and PKM the structural comparator.
- **Toy instances for confirm-scope runs (public, reproducible).** $p\in\{10007,\ 1000003\}$ with $a=1$ and $b$ searched upward until $\#E(\mathbb F_p)$ is prime (the search is part of the replay certificate); optional scaling sanity on the public Certicom ECCp-79 curve. Every experiment uses a seeded PRNG, logs $(p,a,b,P,k,Q,\text{trial data})$ as JSON, and cross-checks group arithmetic with two independent implementations (affine with inversion vs. Jacobian projective).
- **Cost accounting rule.** Setup, online, memory, failed trials, verification, and descent are reported separately; no stage figure is presented as end-to-end.

**Headline.** All nine entries are **NO-GO** for prime-field ECDLP. Each card isolates the precise obstruction, states the theorem/bridge that would be needed, and gives the cheapest check confirming the no-go scope. Two obstructions are sharp enough to be worth formalising (cards 11 and 18) because they close recurring "lifting/transport" temptations.

---

## Card 10 — arXiv:2612.26317 — *Irreducible log Calabi–Yau pairs* — **NO-GO**

**1. Status.** NO-GO (pair-level invariants are blind to exponential-coefficient relations in $E(\mathbb F_p)$).

**2. Ingredient and prior-art boundary.** Used: (i) the notion of an *irreducible* log CY pair $(X,D)$ with reduced boundary, defined through the pair (holonomy/decomposition of $T_X(-\log D)$, $\pi_1(X\setminus D)$, rational connectedness); (ii) behaviour under finite (quasi-étale) covers; (iii) the example of a Fano $X$ with $\pi_1(X\setminus D)=1$ and $T_X(-\log D)$ not polystable. Boundary: the irreducibility dichotomy and polystability arguments are complex-analytic (Kähler–Einstein/cone metrics, Bochner principle); slope stability of $T_X(-\log D)$ is definable over any field, but no statement in the paper is point-dependent. The only dimension-1 log CY pairs with reduced boundary are $(E,0)$ and $(\mathbb P^1,0+\infty)$, i.e. precisely the two DLP groups (cf. Winkelmann's characterisation of trivial logarithmic tangent bundles by semi-abelian complements) — a suggestive but empty coincidence.

**3. Construction attempted and missing bridge.** The only way to inject $Q$ by coordinates is to mark points on the boundary: $(X_n,\tilde E)$ with $X_n=\mathrm{Bl}_{O,P,Q,R_1,\dots}\mathbb P^2$, $\tilde E$ the strict transform; $K_{X_n}+\tilde E\sim0$, so these are log CY pairs with reduced boundary. Pair-invariants of $(X_n,\tilde E)$ (negative curves, reducible fibres when $n=9$, stability of $T_{X_n}(-\log\tilde E)$) detect exactly the *low-degree* linear relations among the marked points on $E$: three points collinear $\Leftrightarrow P_i+P_j+P_k=O$; six on a conic $\Leftrightarrow\sum=O$; these are testable directly from coordinates. The relation $Q=kP$ corresponds to an effective class $dH-(\ell-k)e_P-e_Q-m_Oe_O$ in $\mathrm{Pic}(X_3)$ with $3d=\ell-k+1+m_O$, i.e. a plane curve of degree $d\approx\ell/3\approx p/3$ — a linear system of exponential degree whose non-emptiness is a non-expected phenomenon (expected dimension negative) detectable only by computing $h^0$ of a line bundle of degree $\Theta(p)$. The finite-cover ingredient fares no better: the cyclic triple cover $w^3=f(x,y,z)$ of $(\mathbb P^2,E)$ is a cubic surface whose 27 lines lie over the 9 flex tangents, i.e. over $E[3]$ — torsion data, independent of the DLP subgroup. **Missing bridge:** a theorem that an isomorphism-class invariant of a marked log CY pair, computable in $\mathrm{poly}(\log p)$, is sensitive to a relation of coefficient $\Theta(p)$. Since translations act transitively on $E(\mathbb F_p)$ and all pair invariants are $\mathrm{Aut}$-invariants of bounded-degree geometry, no such theorem is in sight; it would need a new "exponential-degree Riemann–Roch shortcut".

**4. Hypothesis / null.** H1 (hypothetical): some pair invariant of $(X_3,\tilde E)$ is a non-constant, cheaply computable function of $k$. H0: every poly-time pair invariant is constant on the set of instances $(P,Q=kP)$ with fixed $(E,P)$. Prediction: H0, by the transitivity argument [pcc:unverified]. Published: Winkelmann (semi-abelian complements), blow-up/pencil geometry of nine points (classical); nothing new claimed.

**5. Charged cost.** No mechanism, hence no online cost. Confirm-scope check is a literature/definition read (1–2 h, zero compute). Same-target rho: $0.886\sqrt{\ell}$. IC comparator PKM: not competitive. No stage figure is end-to-end.

**6. Smallest confirming check.** Read the paper's definition of irreducibility and verify it is a property of the pair up to isomorphism (trivially true if it is phrased via $T_X(-\log D)$ and $\pi_1$). Optional 10-line Rust check on $p=10007$: for fixed $(E,P)$ and 200 random $k$, compute the only coordinate-level pair data available cheaply (collinearity/conic incidences among $O,P,Q$ and up to 6 auxiliaries) and confirm zero mutual information with $k$. Kill criterion for H1: none needed; support gate for H0: MI $<10^{-3}$ bits. Cap: 1 CPU-minute. Certificate: JSON trial log.

**7. Lean 4.** Obligation (easy): translations act transitively on `WeierstrassCurve.Affine.Point` (`∀ P R, ∃ T, T + P = R`). The hardest *missing* lemma for anyone pursuing the bridge: a formal definition of $T_X(-\log D)$ and slope stability (absent from Mathlib to my knowledge), plus Riemann–Roch on surfaces.

**8. Dedup.** Distinct from PKM/Xedni/Coppersmith/isogeny/higher-genus/digit/PDP; the only overlap is with the pencil-of-cubics geometry of card 18 (Xedni-adjacent), which is independently closed there.

---

## Card 11 — arXiv:2612.26371 — *Categorical motivic integration* — **NO-GO**

**1. Status.** NO-GO (coprime-order splitting of jet/arc groups kills all lift information whenever $p\nmid\#E(\mathbb F_p)$).

**2. Ingredient and prior-art boundary.** Used: arc spaces $L(X)=X(k[[t]])$, jet schemes $J_m(X)=X(k[t]/t^{m+1})$, truncation maps, and the (derived) change-of-variables formula for proper birational morphisms, valid over every perfect field — so the framework *is* available over $\mathbb F_p$. For a smooth group scheme $E/\mathbb F_p$, $J_m(E)(\mathbb F_p)=E(\mathbb F_p[t]/t^{m+1})$ is a finite abelian group and truncation is a homomorphism with kernel $\hat E(t\mathbb F_p[t]/t^{m+1})$ of order $p^m$. The temptation is the equal-characteristic analogue of the Smart–Semaev–Satoh–Araki attack ($p$-adic arcs $E(\mathbb Z_p)$ plus the formal logarithm).

**3. Construction attempted and missing bridge.** Pseudocode of the would-be attack: lift $P,Q$ to $\tilde P,\tilde Q\in E_t(\mathbb F_p[[t]])$ for a (possibly non-constant) deformation $E_t$ with $E_0=E$ (Hensel), form $[\ell]\tilde P,[\ell]\tilde Q\in\ker(\mathrm{red})$, apply the first-order jet homomorphism $\lambda_1:\ker(\mathrm{red})\to\hat E(t\mathbb F_p[t]/t^2)\cong(\mathbb F_p,+)$, output $k=\lambda_1([\ell]\tilde Q)/\lambda_1([\ell]\tilde P)$. **Obstruction (theorem).** Let $0\to K\to E_t(\mathbb F_p[t]/t^{m+1})\to E(\mathbb F_p)\to0$ with $K$ a $p$-group of order $p^m$ and $E(\mathbb F_p)$ of order $\ell$ coprime to $p$. By Schur–Zassenhaus (abelian case: elementary) the extension splits *uniquely*: the complement is the set of elements of order dividing $\ell$, computable as $s(P)=[u]\tilde P$ with $u\equiv1\ (\ell)$, $u\equiv0\ (p^m)$. Hence $E_t(\mathbb F_p[t]/t^{m+1})\cong E(\mathbb F_p)\times K$ canonically for every deformation (constant or not), and every additive-valued homomorphism $\lambda$ satisfies $\lambda\circ s=0$ (no nonzero hom from order $\ell$ to exponent $p$). Thus $\lambda(\tilde P)=\lambda(T_P)$ depends only on the lift ambiguity $T_P\in K$; and $\lambda_1([\ell]T)=\ell\lambda_1(T)$ ranges over all of $\mathbb F_p$ because $\ell$ is a unit mod $p$. Zero information. The same splitting holds in mixed characteristic: for $\ell\ne p$, $E[\ell](\mathbb Z_p)\xrightarrow{\sim}E[\ell](\mathbb F_p)$ (étale torsion), so $E(\mathbb Z_p)\supseteq E(\mathbb Z_p)[\ell]\oplus\hat E(p\mathbb Z_p)$ splits canonically and $\log_{\hat E}$ vanishes on the torsion complement. The anomalous case $\ell=p$ is exactly the non-coprime, non-split case; in Buium's $\delta$-character language the order-2 character restricted to $\hat E(p\mathbb Z_p)$ is $(N/p)\log_{\hat E}$, so lift ambiguity dies mod $p$ iff $p\mid N$. **Missing bridge:** a jet/arc-type group over $E(\mathbb F_p)$ whose reduction sequence is non-split with $p\nmid\ell$ — impossible for abelian extensions of coprime orders. The bridge is a false theorem.

**4. Hypothesis / null.** H1: some truncated-jet functional of lifts leaks $k$ for $\ell\ne p$. H0: the splitting theorem above; MI$=0$ exactly. Prediction: H0 [pcc:unverified only as to the experiment; the mathematics is a proof]. Published: Smart 1999, Semaev 1998, Satoh–Araki 1998 (anomalous attack), Buium 1995 ($\delta$-characters). New here only the explicit "every deformation, every precision" formulation.

**5. Charged cost.** No mechanism. Confirm-scope run: setup $O(p)$ to find a prime-order toy curve; online $10^4$ trials × $O(\log\ell)$ operations in $\mathbb F_p[t]/t^3$ (≈ 3 coordinate multiplications per field op); memory $O(1)$; failed trials: none (deterministic); verification $[k]P=Q$ per trial. Total ≪ 1 s. Rho same-target ($\ell\approx10^4$): ≈ 90 group ops. PKM: not competitive.

**6. Confirm-scope experiment (Rust).** Implement projective group law over $R=\mathbb F_p[t]/t^3$ (u64 coefficients, $p=10007$). Use both the constant family and the Legendre deformation $\lambda_0+t$. For each trial: random $k$, $Q=kP$, random lifts $\tilde P=c(P)+T_P$, $\tilde Q=c(Q)+T_Q$ (random $T\in K$), compute $\lambda_1([\ell]\tilde P),\lambda_1([\ell]\tilde Q)$, and also the canonical complement $s(P),s(Q)$. Support gate for H0: (a) $s(Q)=[k]s(P)$ in $E(R)$ for all trials; (b) empirical MI between $(\lambda_1([\ell]\tilde P),\lambda_1([\ell]\tilde Q))$ and $k$ below $10^{-3}$ bits. Kill criterion for H0 (i.e. a bug or a real effect): any trial with $s(Q)\ne[k]s(P)$ or MI $>0.05$ bits. Cap: 1 CPU-minute, 10 MB. Replay: seed + JSON log; independent affine re-check of $[k]P=Q$.

**7. Lean 4.** Obligations: (L1) for a ring hom $\phi:R\to S$, `Point.map φ` is a group hom and `red ∘ c = id` for the constant section (Mathlib has `WeierstrassCurve.Affine.Point.map`/base change with `map_add`, to my knowledge); (L2) uniqueness of complements for abelian extensions of coprime finite orders (Mathlib: `Subgroup.exists_right_complement'_of_coprime`; uniqueness in the abelian case via the order-dividing-$\ell$ characterisation); (L3) no nonzero hom from a group of order $\ell$ into a group of exponent $p$ (`orderOf_dvd` lemmas). Hardest missing lemma (not needed for the no-go): the formal group law of $E$ and its logarithm — absent from Mathlib.

**8. Dedup.** Advances the **isogeny/anomalous (Smart–Semaev–Satoh–Araki)** lead negatively: closes the "equal-characteristic/arc-space lift" variant with a formalisable splitting theorem.

---

## Card 12 — arXiv:2612.26560 — *Kuznetsov's conjecture on jumping lines for $V_5$* — **NO-GO**

**1. Status.** NO-GO (the net-of-quadrics dictionary re-embeds $E$ equivariantly; its rank/jumping stratifications are constant on $E(\mathbb F_p)$).

**2. Ingredient and prior-art boundary.** Used: Kuznetsov's correspondence instantons $\leftrightarrow$ congruence classes of symmetric nets $\gamma\in A\otimes S^2H^*$ ($\dim A=3$) with fibrewise injectivity and $\mathrm{rk}(\hat\gamma)=4n+2$; the rank-exclusion technique for singular nets; the Bürgin–Draisma null-cone criterion; the explicit family $E_Z$ indexed by reduced 4-point divisors $Z$ on an $\mathrm{SL}_2$-invariant conic with jumping lines exactly at $Z$. Boundary: complex ($\mathrm{SL}_2(\mathbb C)$, $MI_7(V_5)$); the linear algebra of nets of quadrics and symmetric determinantal representations is characteristic-free for $p\ne2$. The ECDLP-adjacent object is the discriminant of a net of *conics* ($\dim H=3$): a plane cubic.

**3. Construction attempted and missing bridge.** Classical dictionary (Dixon; Beauville, *Determinantal hypersurfaces*): symmetric determinantal representations $E=\{\det(xM_1+yM_2+zM_3)=0\}$ of a smooth plane cubic correspond to non-trivial 2-torsion points $T$ (ineffective theta characteristics in genus 1); over $\mathbb F_p$ one needs $T\in E(\mathbb F_p)[2]$, i.e. $2\mid\#E(\mathbb F_p)$. A point $P$ enters only through its coordinates: $M(P)=xM_1+yM_2+zM_3$ is a rank-2 symmetric matrix (rank-1 members would make the discriminant singular), i.e. a line pair with singular point $s(P)=\ker M(P)$. The map $s:E\to\mathbb P(H)$ is the Steinerian re-embedding, a projective transformation composed with translation by $a$ with $3a=T$ (over $\bar{\mathbb F}_p$); the paper's rank/jumping stratification, transported to this setting, is $\mathrm{GL}(A)\times\mathrm{GL}(H)$-invariant and constant ($\mathrm{rk}=2$) on $E(\mathbb F_p)$. The only residual point-dependent datum is whether the line pair splits over $\mathbb F_p$: $\chi(P)=\big(\tfrac{-\mathrm{disc}\,M(P)}{p}\big)\in\{\pm1\}$, a density-1/2 pseudo-random bit that cannot be a homomorphism ($\ell$ odd) and is useless as a factor base. A factor base $\{P: s(P)_1/s(P)_0\in V\}$ is the translate of an $x$-coordinate-type factor base and is PKM-equivalent (the "rank condition on $\hat\gamma$" becomes a Sylvester/resultant condition, which is what summation polynomials already are). **Missing bridge:** a $(\text{net},\text{point})$ invariant additive on $E(\mathbb F_p)$ with structured target, or a determinantal decomposition oracle cheaper than resultant-based summation polynomials; no such statement follows from rank exclusion or null-cone criteria, which concern GL-orbits, not group structure. Also the prime-order cryptographic case has no rational 2-torsion, so the representation does not even exist over $\mathbb F_p$.

**4. Hypothesis / null.** H1: a net-of-conics invariant of $P$ (rank, splitting, Steinerian coordinates) yields a factor base/relation finder with cost below PKM. H0: all such invariants are translates of coordinate conditions or constant. Prediction: H0 [pcc:unverified]. Published: Dixon/Beauville dictionary; Dolgachev's treatment of nets of conics; PKM. Nothing new.

**5. Charged cost.** No mechanism. Confirm-scope run: setup $O(p)$ enumeration of $E(\mathbb F_p)$ for $p=10007$ with a rational 2-torsion point (choose $b$ accordingly; no longer prime order — itself the first obstruction), construction of $(M_1,M_2,M_3)$ by solving a linear system, online $O(p)$ evaluations of $s(P)$ and $\chi(P)$, memory $O(p)$, no failed trials, verification by fitting the projective transformation and translation. < 1 s.

**6. Confirm-scope experiment (Rust).** (a) Verify $\mathrm{rk}\,M(P)=2$ for all $P\in E(\mathbb F_p)$ (support gate: 100%). (b) Fit $s=\pi\circ\tau_a$ over $\mathbb F_{p^k}$, $k\le 6$, confirm $3a=T$. (c) MI between $\chi(P)$ and $\log_G P$ for a generator $G$ of the odd part: gate $<10^{-3}$ bits. Kill criterion for H0: a non-constant rank or MI $>0.05$. Cap: 1 CPU-minute. Certificate: matrices $M_i$, fitted $(\pi,a)$, JSON log.

**7. Lean 4.** Obligations: (L1) a singular symmetric $3\times3$ matrix has rank $\le2$ and corank-$\ge2$ points are singular points of the discriminant cubic (Jacobian criterion; doable with Mathlib matrices but tedious); (L2) no nonzero hom $\mathbb Z/\ell\to\mathbb Z/2$ for odd $\ell$ (trivial). Hardest missing lemma: Beauville's correspondence (theta characteristics $\leftrightarrow$ symmetric determinantal representations) over arbitrary fields.

**8. Dedup.** **PKM-equivalent, closed**: a translated coordinate factor base; no advance over PKM/PDP.

---

## Card 13 — arXiv:2612.26722 — *Lorentzian polynomials from tautological intersections on moduli spaces of curves* — **NO-GO**

**1. Status.** NO-GO (instance-independent constants; the would-be analogue on decompositions lacks M-convex support).

**2. Ingredient and prior-art boundary.** Used: the theorem that exponential generating polynomials of mixed $\psi$–$\kappa$–$\lambda$ intersection numbers on $\overline{\mathcal M}_{g,n}$ are Lorentzian (Brändén–Huh class: homogeneous, M-convex support, Hessian signature $(+,-,\dots,-)$), hence log-concave "seesaw" sequences; the CLT for normalised seesaw terms; the equivalence of a maximal-term conjecture with $q-p=o(\sqrt p)$ for consecutive primes. Boundary: intersection numbers are universal rationals (field-independent constants computable by Witten–Kontsevich-type recursions); Lorentzian-ness is real-analytic; the prime-gap statement is open asymptotic number theory (stronger than Legendre).

**3. Construction attempted and missing bridge.** The only ECDLP object with a comparable shape is the decomposition generating polynomial $g_Q(x)=\sum_{S\subset F,\ |S|=m,\ \sum S=Q}x^S$ over a factor base $F$ (PKM-style $F=\{P: x(P)<B\}$), where $Q$ enters by coordinates through the summation condition; Lorentzian/complete log-concavity would give rapidly mixing local random walks on decompositions (Anari–Liu–Oveis Gharan–Vinzant-type sampling) and concentration bounds. Obstruction: (i) the paper's polynomials carry no instance data; (ii) the support of $g_Q$ (zero-sum $m$-subsets) violates the exchange axiom (two decompositions $\{P_1,P_2\},\{P_3,P_4\}$ of $Q$ need not be connected by single swaps), so it is not M-convex and Lorentzian theory does not apply; (iii) even with mixing, a walk needs one decomposition to start from — the PDP itself; (iv) prime gaps near $p$ have no known bearing on DLP in a fixed group. **Missing bridge:** a theorem giving the decomposition support of a *structured* factor base a matroidal/M-convex structure, or a Lorentzian-type rigorous lower bound on $\Pr[\text{decomposition exists}]$ that beats the geometric (Diem-style) estimates. Neither follows from tautological-class positivity. [pcc:unverified]

**4. Hypothesis / null.** H1: $m\mapsto r_m(Q)$ (number of $m$-multisets of $F$ summing to $Q$) is log-concave and supports are M-convex for interval factor bases. H0: both fail generically. Prediction: H0 [pcc:unverified]. Published: Brändén–Huh; PKM; nothing new.

**5. Charged cost.** No mechanism. Confirm-scope run: setup $O(p)$; online DP over the group $O(m\,\ell\,|F|)$ with $|F|\approx\sqrt p$, $m\le6$: $\approx6\cdot10^4\cdot10^2=6\cdot10^6$ additions for $p=10007$; memory $O(\ell)$; no failed trials; no verification needed beyond DP consistency ($\sum_Q r_m(Q)=\binom{|F|+m-1}{m}$).

**6. Confirm-scope experiment (Rust).** Compute $r_m(Q)$ for $m=1..6$ and 100 random $Q$; test log-concavity $r_m^2\ge r_{m-1}r_{m+1}$ and exchange property on $m=2$ supports. Support gate for H0: failure rate $>50\%$ of $Q$. Kill criterion for H0: $<5\%$ failures (would merit a second look). Cap: 1 CPU-minute, 1 MB.

**7. Lean 4.** Obligation: define M-convexity for finite supports and exhibit, by `decide`, a concrete zero-sum family in $\mathbb Z/7$ violating exchange. Hardest missing lemma: none deep; Lorentzian polynomials are absent from Mathlib.

**8. Dedup.** Distinct (no existing lead on log-concavity/positivity); nearest neighbour is **PDP** (counting decompositions), to which it adds nothing.

---

## Card 14 — arXiv:2612.26741 — *Homotopy realization of hyperplane arrangements in stability manifolds of projective varieties* — **NO-GO**

**1. Status.** NO-GO (stability conditions factor through numerical K-theory, which kills $\mathrm{Pic}^0(E)\cong E(\mathbb F_p)$).

**2. Ingredient and prior-art boundary.** Used: realisation of the universal abelian cover of the complement of a finite essential central arrangement as a retract of a connected component of a linear section of $\mathrm{Stab}(X)$ ($\dim X\ge3$, $3\le\kappa\le d$); nontrivial homotopy groups in every degree. Boundary: complex-only (Bridgeland stability manifolds as complex manifolds, homotopy types, covers); no finite-field content. The ECDLP-adjacent fact is Bridgeland's $\mathrm{Stab}(E)\cong\mathbb C\times\widetilde{\mathcal H}$ for elliptic curves with central charge $Z=-\deg+i\,\mathrm{rk}$.

**3. Construction attempted and missing bridge.** A point $Q$ would enter via the line bundle $\mathcal O(Q-O)$ and a hypothetical phase/wall structure on $D^b(E)$ distinguishing $\mathcal O(Q-O)$ from $\mathcal O(P-O)^{\otimes k}$. Obstruction (theorem, valid over any field for numerical stability conditions): $Z$ factors through $N(E)=\mathbb Z^2$ (rank, degree), so $Z[\mathcal O(Q-O)]=Z[\mathcal O]$; all line bundles are $\sigma$-stable for every $\sigma$; no walls separate points. The hyperplane-arrangement realisation concerns the topology of $\mathrm{Stab}(X)$ for high-dimensional $X$, with no algorithmic analogue over $\mathbb F_p$ (no topology on $M_B$-type finite sets). **Missing bridge:** a stability-type structure on $K_0(E)$ (not $N(E)$) whose walls are indexed by cosets of subgroups of $E(\mathbb F_p)$; the required central charge would be a computable character $E(\mathbb F_p)\to\mathbb C^*$, which exists computably only through pairings into $\mu_\ell\subset\mathbb F_{p^k}^*$ — the MOV/Frey–Rück situation (small embedding degree), already a lead.

**4. Hypothesis / null.** H1: some stability/wall datum on $D^b(E)$ is non-constant on $\{\mathcal O(Q-O)\}$. H0: all numerical stability data are constant. Prediction: H0 (proof, not experiment). Published: Bridgeland 2007, Macrì (curves); nothing new.

**5. Charged cost.** No mechanism; literature check only (≤ 1 h). Rho/PKM baselines as in §0.

**6. Confirm-scope check.** Literature: Bridgeland 2007, Thm on $\mathrm{Stab}(E)$ and the numerical hypothesis in the definition; confirm that the paper's constructions are numerical. No computation.

**7. Lean 4.** Nothing formalisable in current Mathlib (no stability conditions). Hardest missing lemma: "every stability condition on $D^b(E)$ is numerical".

**8. Dedup.** Distinct; its missing bridge coincides with the **isogeny/pairing (MOV)** lead.

---

## Card 15 — arXiv:2612.26816 — *Trace coordinates at Infinity and the geometric $P=W$ conjecture* — **NO-GO**

**1. Status.** NO-GO (transcendental, genus $\ge2$, complex-only; the finite-field shadow of "trace coordinates" is the MOV/XTR situation).

**2. Ingredient and prior-art boundary.** Used: for $X$ of genus $g\ge2$ and $G=\mathrm{SL}_n,\mathrm{GL}_n$, traces in the standard representation form holomorphic coordinates at infinity of $M_B$ near cyclic directions; the comparison map between the sphere at infinity of the Hitchin base and the dual boundary complex is controlled by trace growth; logarithmic limits of Hitchin fibres have dimension equal to the rank of the relation lattice among real periods. Boundary: complex-only (nonabelian Hodge), asymptotic (behaviour at infinity), genus $\ge2$.

**3. Construction attempted and missing bridge.** $E(\mathbb F_p)$ is not a matrix group over $\mathbb F_p$; it enters a "character variety" only via the Weil/Tate pairing $E[\ell]\to\mu_\ell\subset\mathbb F_{p^k}^*$ (embedding degree $k$), after which "trace coordinates" are the LUC/XTR compression of torus elements: $Q$ enters by its pairing value $\zeta_Q$ and its trace $\mathrm{Tr}_{\mathbb F_{p^k}/\mathbb F_{p^{k/2}}}(\zeta_Q)$; $k$ is verified by Lucas-sequence recurrences. Obstruction: (i) Balasubramanian–Koblitz: random curves have huge embedding degree; (ii) for small $k$ the DLP in trace coordinates is equivalent to the torus DLP (XTR/LUC security analyses), best attacked by NFS in $\mathbb F_{p^k}$ — the existing MOV lead; (iii) there is no "infinity" in the finite set $M_B(\mathbb F_q)$ and no finite-field comparison map (nonabelian Hodge is transcendental; the only arithmetic shadow is Hausel–Rodriguez-Villegas point counting). **Missing bridge:** an $\mathbb F_p$-rational nonabelian-Hodge-type correspondence turning $E(\mathbb F_p)$ into a torus with computable logarithms without extension fields — no such theorem exists, and the ℓ-adic/crystalline analogues produce Frobenius traces (point counting), not logarithms. [pcc:unverified]

**4. Hypothesis / null.** H1: trace-type coordinates give a representation of $E(\mathbb F_p)$ in which logs are easier than in $E$. H0: any such representation is the pairing embedding with DLP-equivalent compression. Prediction: H0 (published: MOV 1993, Frey–Rück 1994, Lenstra–Verheul 2000). Nothing new.

**5. Charged cost.** No mechanism; literature check (≤ 1 h). Baselines §0.

**6. Confirm-scope check.** Literature only (MOV/Frey–Rück, Balasubramanian–Koblitz, XTR). Optional Rust sanity: for a toy curve with $k\le2$, confirm trace-coordinate Lucas recurrence reproduces $\mathrm{Tr}(\zeta_P^k)$ and that recovering $k$ from traces costs the torus DLP (brute force at toy size).

**7. Lean 4.** Trace-of-power identity $\mathrm{Tr}(A^{n+1})=\mathrm{Tr}(A)\mathrm{Tr}(A^n)-\det(A)\mathrm{Tr}(A^{n-1})$ for $2\times2$ matrices (Cayley–Hamilton, available in Mathlib). Hardest missing lemma: none relevant.

**8. Dedup.** **Isogeny/pairing (MOV) lead, closed**; no advance.

---

## Card 16 — arXiv:2612.26845 — *Bivariant Chow groups of algebraic stacks* — **NO-GO**

**1. Status.** NO-GO (the DLP group *is* $A_0(E)_0$; every stacky re-representation is computably isomorphic and the only relation generator is "functions with prescribed zeros" = PDP).

**2. Ingredient and prior-art boundary.** Used: operational bivariant Chow theories $A^*(X\to Y)$ for morphisms of stacks locally of finite type over a field with affine relative-diagonal fibres; Kresch Chow groups; orientations from relative perfect obstruction theories; Poincaré duality for smooth targets stratified by global quotients; coincidence of the four test-object theories for targets covered by projective morphisms from global quotients (quotient stacks, moduli of bundles on prestable curves). Boundary: fully algebraic and characteristic-free — available over $\mathbb F_p$; nothing asymptotic.

**3. Construction attempted and missing bridge.** $Q$ enters as the 0-cycle class $[Q]-[O]\in A_0(E)_0\cong E(\mathbb F_p)$ (Abel–Jacobi = group law via Riemann–Roch reduction). Candidate re-representations from the paper's scope: (a) $[E/E(\mathbb F_p)]$ and $B(\mathbb Z/\ell)$: Totaro's $CH^*(B\mathbb Z/\ell)$ is generated by $c_1$ of a character $\chi:\mathbb Z/\ell\to\mu_\ell$; evaluating $\chi$ on $E(\mathbb F_p)$ *is* a DLP oracle (via a pairing); (b) $\mathrm{Bun}_{n,d}(E)$ with $\gcd(n,d)=1$, coarse space $\cong E$ (Atiyah): tensoring by $\mathrm{Pic}^0$ and Hecke modifications at points realise exactly divisor addition; (c) virtual classes give Gromov–Witten/Hurwitz counts of $E$ — instance-independent quasimodular constants. Relations in $A_0(E)$ are $\mathrm{div}(f)$; a relation supported on a sparse factor base is a function with zeros/poles in $F$ — Semaev's summation polynomial condition; over $\mathbb F_p$ in genus 1 all degree-1 places are "large", unlike genus $\ge2$ where degree-1 places are small relative to $p^g$ (Gaudry/Diem). **Missing bridge:** a second computable model of $A_0(E)_0$ not computably isomorphic to the group law, e.g. a cycle class map detecting torsion 0-cycles by linear algebra: the ℓ-adic Abel–Jacobi/Kummer class $E(\mathbb F_p)/\ell\to H^1(\mathbb F_p,E[\ell])$ (evaluable only via Tate pairings in $\mathbb F_{p^k}$ — Frey–Rück) or the $p$-adic one (Smart, anomalous). A bridge would be "ℓ-adic Abel–Jacobi computable without extension fields", believed false.

**4. Hypothesis / null.** H1: some operational/stacky Chow datum yields relations among factor-base cycles cheaper than PDP. H0: every relation is a principal divisor and relation finding is PDP. Prediction: H0 [pcc:unverified as experiment; essentially Abel's theorem]. Published: Gaudry 2009, Diem 2011, Frey–Rück 1994, Atiyah 1957. Nothing new.

**5. Charged cost.** No mechanism; literature check (1 h). Optional toy run (see 6): $O(\ell\,|F|)$ DP, < 1 s.

**6. Confirm-scope check.** Literature as above. Optional Rust: for $p=10007$, interval factor base $F$, count effective degree-3 divisors on $F$ that are principal (sum to $O$) by DP and confirm the count equals the number of PDP solutions of $S_4$-type (consistency only). Gate: exact equality. Cap: 1 CPU-minute.

**7. Lean 4.** Obligation (hard): Abel's theorem for genus 1 — the kernel of $\mathrm{Div}^0(E)\to E(k)$, $\sum n_iP_i\mapsto\sum n_iP_i$, is the group of principal divisors; requires Riemann–Roch for curves, absent from Mathlib to my knowledge. Hardest missing lemma: Riemann–Roch.

**8. Dedup.** **Higher-genus/Weil-descent and PDP leads, closed for $g=1$.**

---

## Card 17 — arXiv:2612.26941 — *Complements on log surfaces and threefolds* — **NO-GO**

**1. Status.** NO-GO (complement index is a pair invariant; its one-dimensional arithmetic shadow is the known $|\mathrm{Aut}(E)|\le6$ bound).

**2. Ingredient and prior-art boundary.** Used: the set of minimal complement indices of projective $\mathbb R$-complementary lc surface pairs with standard coefficients is $\{n:\varphi(n)\le20,\ n\ne60\}$; finitely many pairs of index 66; the same bound for non-klt complements of klt threefold germs; sharpness of 66 for non-exceptional Fano-type threefolds. Mechanism behind the bound: an $n$-complement yields a degree-$n$ cyclic (index-one) cover with an order-$n$ automorphism acting through a primitive $n$-th root of unity on a lattice of rank $\le22$ ($\varphi(n)\le20$ matches the Machida–Oguiso list of non-symplectic K3 automorphism orders, maximum 66, $60$ excluded). Boundary: characteristic 0 (MMP/complements), finite classification, no asymptotics.

**3. Construction attempted and missing bridge.** The arithmetic analogue of "order $n$ acting on a rank-$r$ lattice forces $\varphi(n)\le r$" is $\mathrm{Aut}(E)$ acting on $T_\ell E$ (rank 2): $\varphi(n)\le2\Rightarrow n\in\{1,2,3,4,6\}$ ($j\in\{0,1728\}$), exhausted by rho-with-automorphisms (Duursma–Gaudry–Morain; Wiener–Zuccherato): speedup $\le\sqrt6$. Complement indices of $(E,0)$ and $(\mathbb P^1,0+\infty)$ are 1; non-trivial indices need fractional boundaries (orbifold $\mathbb P^1$'s), which contain no DLP group; $Q$ cannot enter except as a marked point whose only effect on complements is through low-degree relations (card 10). **Missing bridge:** a point-dependent complement-type invariant of a pair built from $(E,P,Q)$ that is sensitive to $k$ — would again need the exponential-degree linear system of card 10. The 66-classification has no point-level content. [pcc:unverified]

**4. Hypothesis / null.** H1: complement/index data of pairs attached to $(E,P,Q)$ encode $k$ or an automorphism of order $>6$ usable for rho. H0: constant invariants; $|\mathrm{Aut}(E)|\le6$. Prediction: H0 (proof). Published: Machida–Oguiso 1998; DGM 1999; WZ 1998. Nothing new.

**5. Charged cost.** No mechanism; literature check (≤ 1 h). Rho with automorphisms: $0.886\sqrt{\ell/|\mathrm{Aut}|}$ at best.

**6. Confirm-scope check.** Literature: confirm the $\varphi(n)\le20$, $n\ne60$ list equals the K3 non-symplectic order list (mechanism = automorphism order). Trivial Rust: enumerate $\mathrm{Aut}(E)$ for toy curves (orders 2, 4, 6 only).

**7. Lean 4.** Obligation (easy): `Nat.totient n ≤ 2 ↔ n ∈ {1,2,3,4,6}` (bound $n$, then `decide`). Hardest missing lemma: none relevant.

**8. Dedup.** **Isogeny/automorphism (rho-with-automorphisms) lead, closed.**

---

## Card 18 — arXiv:2612.26956 — *Hodge Modules, Decomposition Theorem, and Moduli of Curves* — **NO-GO**

**1. Status.** NO-GO (no section-level transport along the base; the only concrete mechanism is a function-field Xedni variant, blocked by the unknown specialisation kernel and the canonical coprime splitting).

**2. Ingredient and prior-art boundary.** Used: the decomposition theorem for Hodge modules (Davison's stacky version via Achar, Bernstein–Lunts) for forgetful maps $\overline{\mathcal M}_{g,n+1}\to\overline{\mathcal M}_{g,n}$ and Hassett spaces: supports are stable-graph boundary strata, with explicit local systems, multiplicities, shifts; every boundary stratum occurs as a support for a suitable forgetful map. Boundary: Hodge modules are complex-only; the ℓ-adic BBD decomposition over $\mathbb F_q$ for proper morphisms of stacks (Laszlo–Olsson, Sun) transfers the *structural* statement. For $g=1$, $\pi:\overline{\mathcal M}_{1,2}\to\overline{\mathcal M}_{1,1}$ is the universal elliptic curve: $R\pi_*\mathbb Q_\ell=\mathbb Q_\ell\oplus R^1[-1]\oplus\mathbb Q_\ell(-1)[-2]$, and the boundary stratum (nodal cubics) is exactly the locus where DLP is easy ($\mathbb G_m$ or norm-one torus: subexponential; cusp: additive).

**3. Construction attempted and missing bridge.** Mechanism (function-field lift; how $Q$ enters by coordinates): choose $P_1=P$, $P_2=Q$, $P_3,\dots,P_8$ random, $P_9=-\sum_{i\le8}P_i$ (computed by the group law); the nine points form a divisor $\sim3H|_E$, so there is a cubic $C$ through them; the pencil $\{E+tC\}$ blown up at the base points is a rational elliptic surface $S\to\mathbb P^1_{\mathbb F_p}$ with fibre $E$ at $t=0$, base-point sections $s_i$ (constant in coordinates), $MW(S)\cong E_8$ free on $s_1..s_8$ (generic pencil: 12 nodal fibres), specialisations $\sigma_t:MW(S)\to E_t(\mathbb F_p)$. Then $Q=kP\iff s_2-ks_1\in\ker\sigma_0$; verification is $[k]P=Q$. "Transport" would compute logs at a split-nodal fibre $t_i$ (NFS-cheap) and read off $k$. Obstructions (theorem-level): (a) $MW(S)$ has no relations, so $\ker\sigma_0$ (index $\ell$) is determined by the unknown logs; finding one element of it is a relation among the nine points, i.e. the relation-finding problem on $E(\mathbb F_p)$ itself — Xedni's circularity (Silverman 2000; Jacobson–Koblitz–Silverman–Stein–Teske 2000); (b) relations visible in $\mathrm{Pic}(S)$ come only from reducible members (lines/conics through base points), i.e. small-coefficient chord/conic relations readable from coordinates; (c) $\sigma_{t_i}(s_2-ks_1)\ne0$ in general, so the nodal-fibre log is unrelated to $k$; heights are the constant $E_8$ Gram matrix ($\langle s_i,s_j\rangle=1$, $\langle s_i,s_i\rangle=2$), independent of logs — and $r_k=s_2-ks_1$ has $\langle r_k,r_k\rangle=2(k^2-k+1)$, so $(r_k\cdot O)=k(k-1)$: the correct $k$ is encoded only as the degree of a polynomial in $t$ of degree $k(k-1)\approx p^2$, exponential; (d) formally locally at $t=0$, $E_t(\mathbb F_p[[t]])$ splits canonically off $E(\mathbb F_p)$ (card 11). This is the function-field incarnation of Huang–Raskind's "signature calculus", which relocates the information into Brauer/Sha-type invariants, believed hard. **Missing bridge:** an efficiently computable description of $\ker\sigma_0$ (or a section-level parallel transport between fibres) not requiring relations on $E(\mathbb F_p)$ — contradicting the circularity above; or a family forcing $s_2-ks_1$ into $\ker\sigma_0$ by a lattice relation controlled by $Q$ (circular).

**4. Hypothesis / null.** H1 (transport): the $\mathbb F_p^*$-log of $Q$ w.r.t. $P$ on a split-nodal member $N_i$ of the pencil agrees with $k$ modulo $\gcd(\mathrm{ord}_{N_i}(P),\ell)$-type constraints beyond chance. H0: independent of $k$. Prediction: H0 [pcc:unverified]. Published: Xedni analyses; Huang–Raskind 2006/2009; Shioda's Mordell–Weil lattices. New here only the explicit $(r_k\cdot O)=k(k-1)$ accounting.

**5. Charged cost.** No mechanism. Confirm-scope run: setup — find toy prime-order $E$ ($O(p)$), solve a $10\times9$ linear system for $C$, factor the degree-12 discriminant in $t$ over $\mathbb F_p$ to locate split-nodal members ($O(p)$ brute force or Berlekamp); online — per trial, map $P,Q$ to $N_i^{\mathrm{sm}}(\mathbb F_p)\cong\mathbb F_p^*$ via $(x,y)\mapsto\frac{y-m_1(x-x_0)}{y-m_2(x-x_0)}$ and brute-force the $\mathbb F_p^*$ log ($O(p)$); 1000 trials at $p=10007$: $\approx10^7$ ops, < 1 s; memory $O(p)$; failed trials: pencils with no $\mathbb F_p$-rational split node (resample $P_3..P_8$); verification $[k]P=Q$. Rho same-target: ≈ 90 ops. PKM: not competitive.

**6. Confirm-scope experiment (Rust).** As in 5, with matched control: replace $Q$ by a random point $Q'$ (planted vs. random) and compare agreement rates of the nodal log with $k$ (planted) vs. with a random scalar (control). Support gate for H0: both rates within $3\sigma$ of chance $1/\mathrm{ord}(P\bmod N_i)$. Kill criterion for H0: planted rate $>5\times$ control over 1000 trials (would indicate a real transport effect or a bug; re-run with independent implementation). Cap: 1 CPU-minute, 10 MB. Certificate: JSON of $(p,a,b,P,k,Q,C,t_i,x_0,m_1,m_2,\text{logs})$, replayable from seed.

**7. Lean 4.** Obligations: (L1) base points of a pencil lie on every member (trivial); (L2) the coprime splitting of card 11 applied to $E_t(\mathbb F_p[t]/t^{m+1})$; (L3, hard) Shioda's height formula and freeness of $MW$ on base-point sections (needs intersection theory on surfaces — absent from Mathlib). Hardest missing lemma: Shioda's formula.

**8. Dedup.** Advances the **Xedni** lead negatively: closes the "function-field Xedni / transport-to-the-boundary" variant (Huang–Raskind signature calculus is the published relocation of the hardness).

---

## Coverage table

| # | arXiv ID | Title (short) | Status | Dedup label |
|---|---|---|---|---|
| 10 | 2612.26317 | Irreducible log Calabi–Yau pairs | NO-GO | distinct (Xedni-adjacent via pencils) |
| 11 | 2612.26371 | Categorical motivic integration | NO-GO | isogeny/anomalous lead, closed (formalisable splitting theorem) |
| 12 | 2612.26560 | Kuznetsov's conjecture on jumping lines for $V_5$ | NO-GO | PKM-equivalent, closed |
| 13 | 2612.26722 | Lorentzian polynomials from tautological intersections | NO-GO | distinct (nearest: PDP) |
| 14 | 2612.26741 | Hyperplane arrangements in stability manifolds | NO-GO | distinct (bridge = isogeny/pairing) |
| 15 | 2612.26816 | Trace coordinates at infinity, geometric $P=W$ | NO-GO | isogeny/pairing (MOV), closed |
| 16 | 2612.26845 | Bivariant Chow groups of algebraic stacks | NO-GO | higher-genus/PDP, closed for $g=1$ |
| 17 | 2612.26941 | Complements on log surfaces and threefolds | NO-GO | isogeny/automorphism, closed |
| 18 | 2612.26956 | Hodge modules, decomposition theorem, moduli of curves | NO-GO | Xedni (function-field variant), closed |

Each of the nine supplied IDs appears exactly once; none merged, skipped, or reordered. Entries numbered 1–9 and 19–71 were not supplied and are not covered.

## Ranking by expected information gained per unit cost (confirm-scope tasks)

1. **Card 11** — Rust splitting/MI test + Lean obligations (L1)–(L3): closes a recurring lift temptation with a theorem; cost < 1 CPU-minute + ~1 day Lean; highest value.
2. **Card 18** — planted-vs-control nodal-fibre transport test: cheap, decisive against a Xedni variant that resurfaces often; < 1 CPU-minute.
3. **Card 12** — determinantal re-embedding check (rank constancy, translation fit, $\chi$ MI): < 1 CPU-minute; confirms PKM-equivalence.
4. **Card 13** — log-concavity/M-convexity test on decomposition counts: < 1 CPU-minute; low prior of surprise.
5. **Card 16** — literature check (Gaudry/Diem/Frey–Rück) + optional consistency DP: ~1 h.
6. **Card 17** — Machida–Oguiso list comparison; `Nat.totient` Lean lemma: ~1 h.
7. **Card 15** — literature check (MOV/XTR/Balasubramanian–Koblitz): ~1 h.
8. **Card 14** — literature check (Bridgeland/Macrì, numerical stability): ~1 h.
9. **Card 10** — definition read + optional incidence MI test: ~1 h; lowest marginal information.

Expected end-to-end outcome of the whole slice: no mechanism; two formalisable negative results (cards 11, 18) added to the lead atlas [pcc:unverified].

## Primary sources relied upon (from training knowledge; not browsed this session)

- Smart (1999), "The discrete logarithm problem on elliptic curves of trace one"; Semaev (1998); Satoh–Araki (1998) — anomalous attack.
- Buium (1995), "Differential characters of abelian varieties over $p$-adic fields" — $\delta$-characters.
- Silverman (2000), "The Xedni calculus and the elliptic curve discrete logarithm problem"; Jacobson–Koblitz–Silverman–Stein–Teske (2000), analysis of Xedni.
- Huang–Raskind, "Signature calculus and discrete logarithm problems" (ANTS 2006) and "Global duality, signature calculus and the discrete logarithm problem" (2009).
- Shioda (1990), "On the Mordell–Weil lattices".
- Petit–Kosters–Messeng (PKC 2016), algebraic approaches to ECDLP over prime fields; Semaev (2004), summation polynomials; Gaudry (2009); Diem (2011).
- Menezes–Okamoto–Vanstone (1993); Frey–Rück (1994); Balasubramanian–Koblitz (1998); Lenstra–Verheul (2000, XTR).
- Duursma–Gaudry–Morain (1999); Wiener–Zuccherato (1998); Bernstein–Lange–Schwabe (negation-map rho).
- Bridgeland (2007), stability conditions on triangulated categories (elliptic curve case); Atiyah (1957), vector bundles over an elliptic curve.
- Beauville (2000), "Determinantal hypersurfaces"; Dolgachev, *Classical Algebraic Geometry* (nets of conics, Steinerian/Cayleyan).
- Winkelmann (2004), manifolds with trivial logarithmic tangent bundle.
- Machida–Oguiso (1998), orders of non-symplectic automorphisms of K3 surfaces.
- Brändén–Huh (2020), Lorentzian polynomials; Anari–Liu–Oveis Gharan–Vinzant (log-concave polynomials and sampling).
- Mathlib (as of my cutoff): `WeierstrassCurve.Affine.Point` group structure, `Point.map`/base change, `Subgroup.exists_right_complement'_of_coprime` (Schur–Zassenhaus), `Nat.totient`.
