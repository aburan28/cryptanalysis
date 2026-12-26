# Prime-field ECDLP idea-assessment cards — assigned subset ##55–##63

**Scope note.** The assignment text refers to "a subset of 71 entries"; the payload actually delivered contains **nine** entries, numbered ##55–##63. Exactly one card is produced for each of these nine, in the supplied order, with exact IDs and titles. No other IDs are inferred, merged, or replaced. Nothing below was obtained by browsing; paper content is taken from the supplied abstracts, and prior art is recalled from training knowledge (flagged in §"Primary sources checked" as recalled, not re-verified). [pcc:unverified]

## Conventions used in every card

- Instance: $E: y^2 = x^3 + ax + b$ over $\mathbb{F}_p$, $p$ prime, $P \in E(\mathbb{F}_p)$ of prime order $\ell \approx p$, $Q = kP$, $n := \#E(\mathbb{F}_p)$. $Q$ is always given only by its affine coordinates $(x_Q, y_Q) \in \mathbb{F}_p^2$.
- Universal verification: any candidate scalar $k'$ is accepted iff $k'P = Q$, cost $O(\log \ell)$ group operations (~$10\log\ell$ $\mathbb{F}_p$-multiplications). Every card's "scalar verification" is this unless stated otherwise.
- Baselines. Pollard rho with the negation map: expected $\sqrt{\pi\ell/4} \approx 0.886\sqrt{\ell}$ group ops, $O(1)$ memory with distinguished points; for $\mathrm{Aut}(E)$ of order 4 (CM by $\mathbb{Z}[i]$): $\sqrt{\pi\ell/8}\approx 0.627\sqrt{\ell}$. There is no index-calculus (IC) algorithm for prime-field ECDLP that beats rho; the "best relevant IC baseline" for algebraic leads is the Semaev/PKM summation-polynomial IC with factor base size $N$ and sparse linear algebra $N^{2+o(1)}$, which can only beat rho if $N < p^{1/4}$ and the decomposition oracle costs $\le p^{1/4}$ per call — no such oracle is known.
- Generic lower bound (Shoup 1997): any algorithm touching the group only through generic operations needs $\Omega(\sqrt{\ell})$; a viable mechanism must use coordinate-level (non-generic) structure.
- Lead-atlas labels as interpreted here (if the atlas defines them differently, remap): **PKM** = Petit–Kosters–Messeng algebraic/summation-polynomial approaches for prime fields; **Xedni** = Silverman's lifting attack and variants; **Coppersmith** = lattice/small-root methods; **isogeny** = isogeny-class transfer/endomorphism exploitation; **higher-genus** = cover/Weil-descent to Jacobians; **digit** = interval/digit-defined factor bases; **PDP** = point decomposition via Semaev polynomials.
- Summation polynomials: $S_3(x_1,x_2,x_3) = (x_1-x_2)^2x_3^2 - 2\big((x_1+x_2)(x_1x_2+a)+2b\big)x_3 + (x_1x_2-a)^2 - 4b(x_1+x_2)$; $S_{m+1}$ has degree $\delta_m := 2^{m-1}$ in each variable, is symmetric, and is asserted irreducible in Semaev (2004) (to be re-verified).
- All unexecuted predictions are **[pcc:unverified]**.

---

## Card 55 — arXiv:2612.24020 — Analysis of Diagonal Anomaly and Heuristic Construction of Genus 2 Degree 1 Virtual Structure Constants of Projective Hypersurfaces

**Status: NO-GO** (no arithmetic content; invariants are field- and point-independent).

**2. Ingredient and prior-art boundary.** The paper's deliverable is a residue-integral representation of the $g=2$, $d=1$ virtual structure constants of degree-$k$ hypersurfaces in $\mathbb{P}^{N-1}$, equal to the Gromov–Witten (GW) invariants in this case, obtained by analysing a "diagonal anomaly" in a heuristic construction. This is complex, characteristic-zero enumerative geometry (moduli of stable maps, virtual classes, residues over $\mathbb{C}$). The structure constants are universal expressions in $(N,k)$: deformation invariance of GW theory makes them constant across all smooth hypersurfaces of the same $(N,k)$.

**3. Missing bridge.** An ECDLP mechanism needs a computable quantity $\Phi(E/\mathbb{F}_p, Q)$ that is non-generic and at least partly homomorphic in $Q$. GW invariants of the plane cubic ($N=3,k=3$: an elliptic curve) depend only on the genus/degree data, not on $p$, not on the isomorphism class of $E$, and not on any point. Even an "arithmetic GW theory" (point counts of moduli of maps over $\mathbb{F}_p$) is an isogeny-class invariant, hence constant on the entire DLP instance space $\{(P,Q)\}$. The required bridge — a GW-type invariant with coefficients in a point-dependent sheaf whose values form a group homomorphism from $E(\mathbb{F}_p)$ to an easy group — does not exist in the literature and would contradict deformation invariance.

**4. Hypothesis vs null.** H1 (would-be): residue-integral structure constants encode a $Q$-dependent invariant. H0: they are universal polynomials in $(N,k)$; any attempt collapses to point counting (Weil zeta), which is independent of $k = \log_P Q$. The abstract itself states the constants are "of projective hypersurfaces" (universal), supporting H0. New proposal: none; published result: the paper's residue formula (char 0).

**5. Charged cost model.** Setup: computing $g=2,d=1$ GW invariants of a cubic (symbolic, char 0) — finite but yields a constant independent of the instance; online work: undefined (no $Q$-dependence); failed trials: 100% by construction. Baseline for the same target: rho $0.886\sqrt{\ell}$ group ops. No stage beats or even touches the baseline. [pcc:unverified]

**6. Smallest confirming check.** Literature check only: confirm from the paper's main formula that the $g=2,d=1$ virtual structure constants are functions of $(N,k)$ alone (as the abstract asserts for "projective hypersurfaces"). Cost: minutes. Kill criterion for the no-go: a formula containing any datum of a specific hypersurface or of a point — not expected.

**7. Lean 4 obligations.** None meaningful (Mathlib has no stable maps/GW theory). The scope lemma "deformation invariance $\Rightarrow$ constancy on the family of cubics" is a char-0 theorem far outside Mathlib; no cheap formalisation. Hardest missing lemma: existence of virtual fundamental classes.

**8. Dedup.** Distinct from all atlas leads; no lead should be opened.

---

## Card 56 — arXiv:2612.24173 — Positivity of Schubert Structure Constants in $QK_T(G/B)$

**Status: NO-GO** (combinatorial invariants of flag varieties, independent of $p$ and of any curve point).

**2. Ingredient and prior-art boundary.** Kumar's positivity conjecture for $QK_T(G/B)$ is proved by writing each coefficient $(-1)^{|J|}[x^J]N_{uv}^{w,d}$ as $\chi(Y, \mathcal{O}_Y(-\Delta))$ on a smooth proper Deligne–Mumford stack $Y$ (a moduli of stable maps to $G/B$) and showing cohomology vanishes outside the top degree. Complex geometry; the vanishing input is of Kodaira/Kawamata–Viehweg type (char 0; fails in general in char $p$, although flag varieties are Frobenius split). The structure constants themselves are integers/polynomials independent of any ground field. [pcc:unverified]

**3. Missing bridge.** ECDLP would need either (a) a "quantum K-theory of $E$" whose structure constants depend on a rational point — no such theory exists ($E$ is not a homogeneous space; GW/QK of $E$ counts covers and is point-independent), or (b) a representation of the cyclic group $\langle P\rangle$ on some K-theory with computable traces. (b) is circular: for $C_\ell = \langle P\rangle$, evaluating any nontrivial character $\chi(Q) = \zeta_\ell^{k}$ exactly is the same as computing $k$; characters of $E(\mathbb{F}_p)$ are not computable from coordinates in poly$(\log p)$ time without solving the DLP (this is exactly why the quantum Fourier sampling of Shor is needed in the quantum setting). The required bridge — a K-theoretic trace that is efficiently computable from $(x_Q,y_Q)$ and nontrivial on $\langle P\rangle$ — is a non-generic homomorphism of the type ruled out except for pairings/anomalous cases.

**4. Hypothesis vs null.** H1: Euler-characteristic positivity machinery produces a point-dependent trace. H0: $N_{uv}^{w,d}$ depend only on $(G, u, v, w, d)$; any group-ring/character route is DLP-equivalent. New proposal: none. Published: Kumar positivity (char 0).

**5. Charged cost model.** Setup: computing $QK_T$ structure constants — combinatorial, instance-independent; online: undefined. Character route: computing $\chi(Q)$ exactly costs one DLP ($\ge$ rho). Baseline rho $0.886\sqrt{\ell}$; nothing competitive.

**6. Smallest confirming check.** Definitional: verify in the paper that $N_{uv}^{w,d}$ are defined via $T$-equivariant K-theory of stable maps to $G/B$ over $\mathbb{C}$ with no dependence on a base field or point. Cost: minutes.

**7. Lean 4 obligations.** Scope lemma (formalisable, trivial): for $C_\ell$ with generator $P$ and a faithful character $\chi$, $\chi(Q) = \chi(P)^k \iff k \equiv \log_P Q \pmod \ell$ (`ZMod`, `zpow` injectivity for an element of order $\ell$). Hardest missing lemma: none needed; the obstruction is complexity-theoretic, not algebraic.

**8. Dedup.** Distinct; no lead.

---

## Card 57 — arXiv:2612.25107 — Global log canonical thresholds and basepoint-freeness thresholds on abelian varieties

**Status: NO-GO** (complex-only thresholds; closest ECDLP interface — degrees of equations of $E^n$ or Jacobians — is classical and does not touch the real bottleneck).

**2. Ingredient and prior-art boundary.** For a polarized complex abelian variety $(X,L)$: $\beta(X,L) \le \sup_B \alpha(B, L|_B)$ over positive-dimensional abelian subvarieties $B$, hence $\beta(X,L) \le \max_B\, b/(L^b\cdot B)^{1/b}$; proof by induction on dimension via the identity component of the stabilizer of a minimal lc centre; consequence: Kobayashi hyperbolicity of very general divisors in $|L|$ (Caucci's conjecture). Log canonical thresholds, multiplier ideals and Kobayashi hyperbolicity are characteristic-zero/complex-analytic; the basepoint-freeness threshold $\beta$ (Jiang–Pareschi) governs syzygies/projective normality of $L^{\otimes m}$.

**3. Missing bridge.** Abelian varieties enter prime-field ECDLP leads in three places: (i) the Semaev decomposition locus $\{\sum P_i = Q\} \subset E^m$ (a translate of an abelian subvariety $\cong E^{m-1}$); (ii) Jacobians in the higher-genus lead; (iii) lifted abelian surfaces in xedni-type ideas. For (i), $\beta$-type results only say that the sum-locus is cut out by quadrics in a theta/Segre embedding (Mumford–Koizumi, available in char $p$ by Mumford's theta theory): the decomposition bottleneck is not the equations of the locus but the *factor-base membership* constraint $x_i \in S$, which is a univariate polynomial of degree exactly $|S|$ (box-degree lemma, card 63). For (ii), transfer from $E$ to a genus-$g$ Jacobian over the *same* $\mathbb{F}_p$ gives IC cost $\tilde O(p^{2-2/g}) \ge p^{4/3}$ (Gaudry–Thomé–Thériault–Diem) versus rho $p^{1/2}$; Weil descent needs a proper subfield, which $\mathbb{F}_p$ lacks. For (iii), the theorem concerns *very general* divisors; a divisor forced through prescribed lifted points is special, so the hyperbolicity statement does not even apply, and if it did it would only reinforce the xedni failure (few rational points). The required bridge: a char-$p$ analogue of $\beta$ with algorithmic content tying it to the Gröbner complexity of the box-constrained decomposition system — none exists.

**4. Hypothesis vs null.** H1: threshold bounds on $(E^m, \boxtimes L)$ lower the degree of regularity of PDP systems. H0: for $E^m$ with product polarization $\beta = \max_i 1/\deg L_i$ is classical, encodes only degrees, and the PDP cost is dominated by the box constraint of degree $|S|$. New proposal: none. Published: Song's inequality (char 0).

**5. Charged cost model.** Forced variant (theta-embedded decomposition): setup — Mumford equations of $E^m$ in $(3^m)$-dimensional theta coordinates, poly$(3^m)$; online — still must impose $x_i \in S$ (degree $|S| = p^{1/m}$), so per-decomposition Gröbner cost is $\ge$ that of PKM, i.e., no known sub-exponential oracle; linear algebra $N^{2}$ with $N=p^{1/m}$. End-to-end: not better than rho for any $m$. Higher-genus variant: $\ge p^{4/3}$ vs rho $0.886\sqrt{p}$.

**6. Smallest confirming check.** Literature check: Jiang–Pareschi's $\beta$ for product polarizations on $E^m$ is attained on an elliptic factor ($b=1$ term of Song's bound), confirming the theorem's content on $E^m$ is purely degree data. Optional toy: for $p\approx 2^{20}$, $m=2$, verify that the quadric equations of $E^2 \subset \mathbb{P}^8$ (Segre) plus the sum-locus do not reduce the degree of regularity of $\{S_3(x_1,x_2,x_Q)=0,\ b_S(x_i)=0\}$ (expected: no change) [pcc:unverified]. Cap: 1 CPU-h.

**7. Lean 4 obligations.** Box-degree lemma (shared with card 63): for $S \subset \mathbb{F}_p$ and nonzero $f \in \mathbb{F}_p[x]$ vanishing on $S$, $|S| \le \deg f$ — from `Polynomial.card_roots'`. Hardest missing lemma (not attempted): Mumford's theta equations.

**8. Dedup.** Touches **higher-genus** (closed for prime fields) and **PDP/PKM** (no change); no new lead.

---

## Card 58 — arXiv:2004.04279 — Trace theories, Bokstedt periodicity and Bott periodicity

**Status: NO-GO** (THH/Witt invariants of $(\mathbb{F}_p[E\setminus O], I_Q)$ are constant on $\mathrm{Pic}^0\setminus\{0\}$; the only $Q$-sensitive output is the input class itself).

**2. Ingredient and prior-art boundary.** (i) Reconstruction theorem: a trace theory is determined by its trace functor; (ii) for $A$ over a perfect field $k$ of characteristic $p$ and bimodule $M$, $THH(A,M)$ has an algebraic model via Hochschild–Witt homology $WHH(A,M)$, and $TP(A) \cong WHP(A)$; (iii) $THH(A) \cong \mathrm{gr}^0$ of the conjugate filtration on co-periodic cyclic homology, Bökstedt generator $\mapsto$ Bott generator. Unlike cards 55–57 this is genuinely available in characteristic $p$. It is, however, a theory of *algebras and bimodules*, functorial in ring maps, with values that are (graded) modules.

**3. Construction attempted and missing bridge.** Take $A = \mathbb{F}_p[x,y]/(y^2 - x^3 - ax - b)$ (smooth affine curve $E\setminus O$), $\mathrm{Pic}(A) \cong \mathrm{Pic}(E)/\mathbb{Z}[O] \cong E(\mathbb{F}_p)$, and let $Q$ enter by coordinates through the maximal ideal $I_Q = (x - x_Q, y - y_Q)$, a rank-1 projective module of class $-[Q]$. The DLP is: find $k$ with $I_Q \cong I_P^{\otimes k}$ in $\mathrm{Pic}(A)$. Candidate invariant: $THH_*(A, I_Q)$ or $WHH_*(A,I_Q)$. By HKR (smooth, dimension 1, $\Omega^1_A \cong A$ via $dx/2y$): $HH_0(A,I_Q) \cong I_Q$, $HH_1(A,I_Q) \cong \Omega^1_A\otimes_A I_Q \cong I_Q$, $HH_{\ge 2} = 0$; and $THH_*(A,M) \cong HH_*(A,M)\otimes \mathbb{F}_p[u]$ ($|u|=2$) for smooth $A/\mathbb{F}_p$ (Hesselholt/Bökstedt–HKR). So every THH group with coefficients in $I_Q$ is (a shift of) $I_Q$ itself: the invariant returns the DLP input, and all numerical/Frobenius-structure invariants (dimensions, ranks) are identical for $I_Q$ and $I_P$. On the Witt/crystalline side, for the projective curve $H^i(E, \mathcal{L}) = 0$ for every nontrivial $\mathcal{L}\in\mathrm{Pic}^0(E)$, so the natural $WHH$/crystalline analogue with coefficients sees only whether $Q = O$ [pcc:unverified for the Witt version]. Missing bridge: a trace-theoretic invariant $\tau(A, M) \in (G,+)$, additive under $M\mapsto M\otimes_A M'$, computable in poly$(\log p)$ from $(x_Q,y_Q)$, with $G$ having easy DLP — i.e., a non-generic homomorphism $E(\mathbb{F}_p)\to G$. Known instances: Tate/Weil pairings (need small embedding degree) and the $p$-adic logarithm (needs $p \mid n$, card 61). The trace-theory formalism supplies functoriality, not such a homomorphism.

**4. Hypothesis vs null.** H1: $THH/WHH$ with coefficients yields a $Q$-homomorphic additive invariant. H0 (constancy lemma): all isomorphism-type invariants of $THH_*(A, I_Q)$ coincide for all $Q \neq O$, and the module $I_Q$ is the only $Q$-sensitive datum. New proposal: the constancy lemma as stated for THH with coefficients (elementary from HKR; possibly folklore). Published: Kaledin's comparison theorems.

**5. Charged cost model.** Setup: none beyond $A$. Online: computing $HH_*(A, I_Q)$ as modules — polynomial, but output is $I_Q$ (no information gain); deciding $I_Q \cong I_P^{\otimes k}$ for a candidate $k$ via ideal isomorphism testing (Hess-style) is polynomial, so the only algorithm is "try all $k$" or rho: $\ge 0.886\sqrt{\ell}$ group ops. Point-counting by $TP/\text{crystalline}$ (Kedlaya/Satoh-type) costs poly$(\log p)$ but is a known, $k$-independent subroutine.

**6. Smallest confirming check.** Proof obligation (no code): write out HKR for smooth affine curves with coefficients and $\Omega^1_A\cong A$; literature check that Kaledin's $THH\cong WHH$ comparison needs no hypothesis violated by $A$. Optional toy sanity: for $p \approx 2^{10}$ compute $\dim_{\mathbb{F}_p}$ of degree-filtered pieces of $I_Q$ and $\Omega^1\otimes I_Q$ for 50 random $Q$ and confirm equality across $Q$ [pcc:unverified]. Cap: 10 CPU-min.

**7. Lean 4 obligations.** (a) $\Omega^1_{A}\cong A$ for the affine Weierstrass curve with $4a^3+27b^2\neq 0$ (Mathlib: `KaehlerDifferential`, elliptic-curve API; nontrivial but feasible); (b) HKR for smooth $\mathbb{F}_p$-algebras — not in Mathlib; hardest missing lemma. (c) Riemann–Roch consequence $H^i(E,\mathcal L)=0$ for nontrivial degree-0 $\mathcal L$ — not in Mathlib.

**8. Dedup.** Distinct from all atlas leads; would open a "crystalline/THH invariant" lead, which the constancy lemma closes.

---

## Card 59 — arXiv:2507.05374 — $p$-adic Fourier theory in families

**Status: NO-GO** ($p$-adic Fourier theory lives on $E[p^\infty]$; $E(\mathbb{F}_p)[p^\infty]=0$ unless $p\mid n$, the already-solved anomalous case). [pcc:unverified]

**2. Ingredient and prior-art boundary.** Fourier transforms between functions/distributions on finite-height $p$-divisible rigid analytic groups and $\mathbb{Z}_p$-local systems with analyticity conditions, as isomorphisms of solid Hopf algebras over small v-stacks, generalizing Amice (1964) and Schneider–Teitelbaum (2001); compatible integral transforms for $p$-divisible groups $G$ and dual Tate modules $T G^\vee$; application: a global Eisenstein measure on the $p$-adic modular curve via the Weierstrass $\wp$-function, giving overconvergent quaternionic families on the supersingular locus. Available in mixed characteristic ($p$-adic rigid geometry over $\mathbb{Z}_p$/$\mathbb{Q}_p$); the integral transform is a $p$-adic avatar of the Weil pairing $E[p^n]\times E[p^n]\to\mu_{p^n}$ (principal polarization).

**3. Missing bridge.** The transform pairs $G = E[p^\infty]$ (over a lift $\tilde E/\mathbb{Z}_p$) with $T_pE$. The ECDLP lives in $\langle P\rangle$ of order $\ell$. Pohlig–Hellman reduces to prime-power parts; the $p$-part of $E(\mathbb{F}_p)$ has order $p^{v_p(n)}$, which is $1$ unless $E$ is anomalous ($p\mid n$), and in that case Smart/Semaev/Satoh–Araki already give a poly-time attack. So any $p$-adic Fourier structure restricted to rational points is trivial on the hard part. The needed bridge is an "$\ell$-adic Fourier theory" for the étale $\ell$-divisible group $E[\ell^\infty]$ over $\mathbb{F}_p$ with computable transforms; its only computable incarnation is the Weil/Tate pairing $e_\ell: E[\ell]\times E[\ell]\to\mu_\ell\subset\mathbb{F}_{p^{k}}^*$, $k = \mathrm{ord}_\ell(p)$, i.e., MOV/Frey–Rück, effective only when $k$ is small (random curves: $k\approx\ell$, Balasubramanian–Koblitz). A finite-group Fourier transform on $E(\mathbb{F}_p)$ requires its characters, which cost one DLP each (cf. card 56). The Eisenstein-measure construction is about modular forms in families and carries no point-dependent data.

**4. Hypothesis vs null.** H1: a $p$-adic Fourier/Amice-type transform yields a computable homomorphism from $\langle P\rangle$. H0: every such map factors through $E(\mathbb{F}_p)[p^\infty]$, trivial when $p\nmid n$ (Lagrange). New proposal: none. Published: Amice, Schneider–Teitelbaum, the paper (families), Smart (anomalous).

**5. Charged cost model.** Anomalous case ($p \mid n$): $O(\log p)$ $p$-adic operations to precision $O(p^2)$ — known. Non-anomalous: the construction is undefined (zero information); MOV fallback costs a DLP in $\mathbb{F}_{p^k}^*$ with $k\approx\ell$ — astronomically above rho's $0.886\sqrt{\ell}$.

**6. Smallest confirming check.** Literature: Smart 1999; Balasubramanian–Koblitz 1998 (embedding degree of random curves). No experiment needed. Kill criterion for the no-go: exhibiting any computable nontrivial hom $E(\mathbb{F}_p)\to\mathbb{Q}_p$-valued functions on $E[p^\infty]$ when $p\nmid n$ — impossible by Lagrange.

**7. Lean 4 obligations.** Trivial: if $p\nmid |G|$ then $G$ has no element of order $p$ (`Subgroup.card_subgroup_dvd_card` / `orderOf_dvd_card`). Hardest missing lemma: none; scope is a direct consequence of Lagrange.

**8. Dedup.** Distinct; closes a "p-adic Fourier/anomalous generalisation" variant.

---

## Card 60 — arXiv:2509.17929 — Questions d'injectivité cohomologique sur les sous-groupes de Bruhat-Tits

**Status: NO-GO** (the cohomological reformulation of ECDLP reproduces the Tate pairing; the paper's injectivity results concern parahoric group schemes, not the finite flat/étale group schemes $E[\ell]$).

**2. Ingredient and prior-art boundary.** Cohomological injectivity ("à la Grothendieck–Serre": torsors trivial generically are trivial) for Bruhat–Tits subgroups of simply connected semisimple groups over henselian discretely valued fields, with exact computation of the obstruction for quasi-split adjoint groups. Non-abelian Galois/étale cohomology $H^1$ of reductive group schemes over local rings — mixed characteristic is allowed, but the objects are reductive groups, not elliptic curves or finite group schemes.

**3. Missing bridge (made precise).** The honest cohomological formulation of ECDLP is the Kummer sequence $0\to E[\ell]\to E\xrightarrow{\ell}E\to 0$ over $\mathbb{F}_p$: $\delta: E(\mathbb{F}_p)/\ell E(\mathbb{F}_p)\hookrightarrow H^1(\mathbb{F}_p, E[\ell]) \cong E[\ell]/(\mathrm{Frob}-1)E[\ell]$, with $\delta(Q) = \mathrm{Frob}(R_Q) - R_Q$ where $\ell R_Q = Q$, $R_Q\in E(\mathbb{F}_{p^k})$, $k=\mathrm{ord}_\ell(p)$. Then $\log_P Q$ is the ratio $\delta(Q)/\delta(P)$ in the 1-dimensional $\mathbb{F}_\ell$-space of coinvariants (when $p\not\equiv1\bmod\ell$). Computing $\delta(Q)$ requires $\ell$-division over $\mathbb{F}_{p^k}$ ($k\approx\ell$ for random curves) and then a DLP inside $E[\ell]_{\mathrm{Frob}}$; pairing with $T\in E[\ell]\setminus\langle P\rangle$ gives $e_\ell(\delta(Q),T) = \langle Q,T\rangle_\ell$, the Tate–Lichtenbaum pairing — i.e., the cohomological route *is* Frey–Rück, effective only for small embedding degree. Grothendieck–Serre-type injectivity for parahorics says nothing about $H^1(\mathbb{F}_p, E[\ell])$, and in any case the obstruction is computational (division by $\ell$ over a degree-$\approx\ell$ extension), not the existence of classes. Required bridge: an injectivity/comparison theorem that computes $\delta(Q)$ without $\ell$-division and without a pairing into $\mathbb{F}_{p^k}^*$ — would contradict the generic lower bound unless using new non-generic structure.

**4. Hypothesis vs null.** H1: Bruhat–Tits cohomological injectivity gives a local-to-global computation of the Kummer class of $Q$. H0: the Kummer-class route equals the Tate pairing; cost governed by $k=\mathrm{ord}_\ell(p)$. New proposal: none. Published: Frey–Rück 1994, MOV 1993.

**5. Charged cost model.** Setup: find $T\in E[\ell](\mathbb{F}_{p^k})$ — requires arithmetic in $\mathbb{F}_{p^k}$, $k\approx\ell$ for random curves: infeasible; when $k$ is small: pairing poly$(\log p, k)$ + DLP in $\mathbb{F}_{p^k}^*$ ($L_{p^k}[1/3]$). Baseline rho $0.886\sqrt{\ell}$. No improvement for random prime-field curves. [pcc:unverified]

**6. Smallest confirming check.** Literature: Balasubramanian–Koblitz (probability that $k\le (\log p)^2$ is negligible for random curves). Optional toy (1 CPU-h): sample 200 random curves with $p\approx 2^{24}$, prime $\ell\mid n$, compute $k=\mathrm{ord}_\ell(p)$; expect median $k\ge \ell/4$ [pcc:unverified].

**7. Lean 4 obligations.** $H^1(\hat{\mathbb{Z}}, M)\cong M/(F-1)M$ for a finite $F$-module — formalisable with Mathlib's `groupCohomology` for $\mathbb{Z}$ (procyclic case needs care); hardest missing lemma: the Kummer connecting map's identification with the Tate pairing (Weil pairing API absent from Mathlib).

**8. Dedup.** Closest: **isogeny** lead (Bruhat–Tits tree of $PGL_2(\mathbb{Q}_\ell)$ hosts the $\ell$-isogeny graph), but the paper's content is cohomological, not geometric; isogeny walks do not change DLP difficulty (Jao–Miller–Venkatesan). Distinct and closed.

---

## Card 61 — arXiv:2512.12979 — Higher differentiation via higher formal groupoids

**Status: NO-GO** (the only char-$p$/$\mathbb{Z}_p$ incarnation of "Cartier duality + differentiation" is the formal-group logarithm, which is a well-defined homomorphism on $E(\mathbb{F}_p)$ iff $p\mid n$ — Smart's attack, already known).

**2. Ingredient and prior-art boundary.** Classical Cartier duality: the Hopf algebra of point distributions at the identity of a Lie group $\cong U(\mathfrak g)$; for Lie $\infty$-groups, simplicial coalgebras of point distributions inside Behrend–Getzler higher geometric stacks (formal $\infty$-groupoids, "higher but not derived"); a differentiation functor Lie $\infty$-groups $\to$ Lie $\infty$-algebras, with $\mathrm{Lie}(\overline{W}G_\bullet)\cong N_*(\mathfrak g_\bullet)$. Characteristic zero throughout (Lie theory over $\mathbb{R}/\mathbb{C}$, Dold–Kan over $\mathbb{Q}$-algebras).

**3. Construction examined and missing bridge.** Over $\mathbb{Z}_p$, Cartier duality for the formal group $\hat E$ of a lift $\tilde E$ and "differentiation" = the formal logarithm $\log_{\hat E}:\hat E(p\mathbb{Z}_p)\to p\mathbb{Z}_p$, a group isomorphism onto its image ($p>2$). Lift $P\mapsto\tilde P\in\tilde E(\mathbb{Z}_p)$ (Hensel on $y$), set $\lambda(P) := \log_{\hat E}(n\tilde P) \bmod p^2$. Two lifts differ by $D\in E_1(\mathbb{Z}_p)=\hat E(p\mathbb{Z}_p)$, so $\log(n\tilde P') = \log(n\tilde P) + n\log D$ with $\log D\in p\mathbb{Z}_p$: $\lambda$ is lift-independent iff $np\equiv 0 \pmod{p^2}$ iff $p\mid n$. In that case $\lambda:E(\mathbb{F}_p)\to p\mathbb{Z}_p/p^2\mathbb{Z}_p\cong\mathbb{F}_p$ is a homomorphism and $k = \lambda(Q)/\lambda(P)$ (Smart 1999). For $p\nmid n$ there is no lift-independent value, and the ratio $\log(n\tilde Q)/\log(n\tilde P)$ depends on the lifts — it is not a homomorphism and carries no information about $k$. "Higher" differentiation (simplicial Lie groups, Lie $\infty$-algebras) has no $p$-adic or finite-field analogue that would change this: the obstruction is $v_p(n)$, not the categorical level. Over $\mathbb{F}_p$ itself, $\mathrm{Dist}(\hat E)$ is the Dieudonné-type dual, and "Lie$(\hat E)$ with Frobenius" encodes only the Hasse invariant ($a_p\bmod p$) — point counting, not DLP. Required bridge: an "$\ell$-adic logarithm" on $E(\mathbb{F}_p)[\ell]$, i.e., a reduction map to a curve in characteristic $\ell$ — does not exist.

**4. Hypothesis vs null.** H1: higher formal-groupoid differentiation gives a logarithm on $E(\mathbb{F}_p)$ beyond the anomalous case. H0: lift-independence forces $p\mid n$. New proposal: none. Published: Smart/Semaev/Satoh–Araki (1998–99).

**5. Charged cost model.** Anomalous: $O(\log p)$ $p$-adic ops at precision $p^2$, $O(\log p)$ memory — known. General: undefined output; rho baseline $0.886\sqrt{\ell}$ stands.

**6. Smallest confirming check.** No experiment: the lift-dependence computation above is a two-line proof. Literature check: Smart 1999 (statement that the attack is exactly the trace-one case).

**7. Lean 4 obligations.** (a) kernel of reduction $\tilde E(\mathbb{Z}_p)\to E(\mathbb{F}_p)$ is $\hat E(p\mathbb{Z}_p)$; (b) $\log_{\hat E}$ is a homomorphism converging on $p\mathbb{Z}_p$ with image in $p\mathbb{Z}_p$. Neither is in Mathlib (no formal group law API); hardest missing lemma: existence/convergence of the formal logarithm over $\mathbb{Q}_p$.

**8. Dedup.** Distinct; closes a "formal-group/$p$-adic logarithm generalisation" variant.

---

## Card 62 — arXiv:2604.01316 — Non-vanishing for quartic Hecke $L$-functions and ranks of elliptic curves

**Status: NO-GO** (global rank statements over $\mathbb{Q}(i)$ cannot feed a lifting attack; the CM structure of $y^2=x^3-qx$ over $\mathbb{F}_p$ yields only the known $\sqrt2$ rho speedup). [pcc:unverified]

**2. Ingredient and prior-art boundary.** A positive proportion of Hecke $L$-functions attached to quartic residue symbols $(\cdot/q)_4$, $q\in\mathbb{Z}[i]$ squarefree ordered by norm, do not vanish at the central point; the method extends to the Hecke characters of quartic twists $E^{(q)}: y^2=x^3-qx$, hence (via Coates–Wiles/Rubin for CM curves) $\mathrm{rank}\,E^{(q)}(\mathbb{Q}(i))=0$ for a positive proportion of $q$. Analytic number theory over $\mathbb{Q}(i)$ (moments/mollification not specified in the abstract); the conclusions are global and asymptotic.

**3. Constructions examined and missing bridge.** (a) *Xedni/lifting.* A xedni-style attack lifts $P,Q$ to $\mathbb{Z}[i]$-points and a curve through them, hoping for a linear dependence. In the family $x^3-qx$ a single lifted point $(x_0,y_0)$ with $x_0\ne0$ fixes $q=(x_0^3-y_0^2)/x_0$, so a second generic lifted point does not lie on the curve: the family is too rigid to interpolate two points. Moreover, among lifts $q\equiv q_0\pmod{\pi}$ a positive proportion have rank 0, i.e., *no* non-torsion $\mathbb{Q}(i)$-points to lift to; the paper's theorem thus strengthens the known xedni failure (Jacobson–Koblitz–Silverman–Stein–Teske). (b) *Descent maps over $\mathbb{F}_p$.* The $(1+i)$- and $2$-descent maps $E(\mathbb{F}_p)\to\mathbb{F}_p^*/\mathbb{F}_p^{*2}$ (or $\mu_4$) built from quartic/quadratic residue symbols are homomorphisms with image of exponent $e\le 4$; they kill $eE(\mathbb{F}_p)\supseteq\langle P\rangle$ since $\gcd(e,\ell)=1$ — Pohlig–Hellman territory only. (c) *CM.* For $p\equiv1\pmod 4$, $p=\pi\bar\pi$, the Frobenius of $E^{(q)}$ is a unit multiple of $\pi$ determined by $(q/\pi)_4$: $O(\log p)$ point counting (known), and $\mathrm{Aut}\ni i:(x,y)\mapsto(-x,iy)$ gives rho on classes of size 4: $0.627\sqrt\ell$ (Wiener–Zuccherato; Duursma–Gaudry–Morain). Required bridge for anything new: a homomorphism from $\langle P\rangle$ (prime order $\ell\gg4$) computable from quartic-residue-type data — impossible for exponent reasons unless the target has exponent divisible by $\ell$.

**4. Hypothesis vs null.** H1: rank-0 twist families or quartic residue symbols give a non-generic handle on $\langle P\rangle$. H0: all residue-symbol maps factor through $E(\mathbb{F}_p)/4E(\mathbb{F}_p)$; lifting is blocked by rigidity and rank 0. New proposal: none. Published: GLV/automorphism speedup; xedni failure analysis. [pcc:unverified]

**5. Charged cost model.** CM rho: $0.627\sqrt{\ell}$ group ops (vs $0.886\sqrt\ell$ generic) — known, and only for this family. Lifting variant: setup $O(\log p)$, success probability $\approx0$ (rigidity: second point fails with probability $1-O(1/p)$) — effectively infinite expected cost. Descent maps: $O(\log p)$ per evaluation, zero information on the $\ell$-part.

**6. Smallest confirming check.** Trivial field identity (no run): two points $(x_0,y_0),(x_1,y_1)$ lie on some $y^2=x^3-qx$ iff $(x_0^3-y_0^2)x_1=(x_1^3-y_1^2)x_0$. Literature: Coates–Wiles 1977 ($L(E,1)\ne0\Rightarrow$ rank 0 for CM curves); JKSST 2000.

**7. Lean 4 obligations.** (a) exponent lemma: a hom $\phi:G\to A$ with $A$ of exponent $e$ kills every element of order coprime to $e$ (`orderOf`, `pow_eq_one` — trivial); (b) rigidity identity (field arithmetic, trivial). Hardest missing lemma: none.

**8. Dedup.** **Xedni** lead: closes the "CM twist family" variant with the rigidity + rank-0 argument; **isogeny/CM**: only the published $\sqrt2$ speedup. [pcc:unverified]

---

## Card 63 — arXiv:2606.13246 — A $q$-analogue of the rational normal curve and linearized Reed-Solomon codes

**Status: PROPOSE** — as a *rigorous lower bound + executable structure gate* for prime-field factor bases (attack direction: NO-GO, because the $q$-linearized structure degenerates over $\mathbb{F}_p$).

**2. Ingredient and prior-art boundary.** The paper attaches to linearized Reed–Solomon codes a point set — the $q$-analogue of the rational normal curve — and shows (i) the set satisfies *unexpectedly many* degree-$(q+1)$ hypersurface conditions, (ii) this yields Schur-product-type distinguishers (extending Couvreur–Gaborit–Gauthier-Umaña–Otmani–Tillich / Couvreur–Otmani–Tillich from Hamming/rank metric to sum-rank), (iii) a detailed description of the Hilbert function of the coordinate ring and its regularity. Prior-art boundary: everything requires a nontrivial field automorphism $x\mapsto x^q$ on $\mathbb{F}_{q^m}$, $m\ge2$ (linearized/$\sigma$-polynomials). Over a prime field the only ring endomorphism of $\mathbb{F}_p$ is the identity, so the $q$-analogue collapses to the diagonal and the "unexpected conditions" disappear. This is exactly the structural reason summation-polynomial IC works over $\mathbb{F}_{q^m}$ (FPPR 2012: low-degree structure after Weil restriction of $x^q-x$) and fails over $\mathbb{F}_p$ (PKM 2016).

**3. Construction.** Transplant the paper's *diagnostic* (Hilbert function of a point set as a structure detector) to the relation set of a candidate factor base, and prove the prime-field barrier. [pcc:unverified]

*Relation set.* Fix $m\ge2$, a factor-base x-set $S\subseteq x(E(\mathbb{F}_p))$ with $|S|=N$, containing no 2-torsion x-coordinate. Let $t$ stand for $x_R$ and [pcc:unverified]
$$D'_m(S) := \big\{(s_1,\dots,s_m,\,x(R)) : s_i\in S,\ x(P_i)=s_i,\ R=\textstyle\sum_i\epsilon_iP_i\neq O,\ \epsilon_i\in\{\pm1\}\big\}\subset\mathbb{A}^{m+1}(\mathbb{F}_p).$$
$Q$ enters only through $t=x_Q$: a decomposition oracle must find $(s_1,\dots,s_m)\in S^m$ with $(s,x_Q)\in D'_m(S)$; the resulting index-calculus scalar is verified by $kP=Q$.

*Theorem (CN barrier) [pcc:unverified; proof sketch below; possibly folklore].* Let $\delta=2^{m-1}$, $\mathcal{S}:=S_{m+1}(x_1,\dots,x_m,t)$, $L:=\mathrm{lc}_t(\mathcal S)\in\mathbb{F}_p[x]$ ($\deg_{x_i}L\le\delta$), and assume $\mathcal S$ irreducible in $\mathbb{F}_p[x,t]$. If $g\in\mathbb{F}_p[x_1,\dots,x_m,t]$ vanishes on $D'_m(S)$ and $\delta\,(\deg_{x_i}g+\deg_t g+1)<N$ for all $i$ — in particular if $\deg g< (N-2^{m-1})/2^m$ — then $\mathcal S\mid g$.
*Proof.* For $s\in S^m$ choose $P_i$ with $x(P_i)=s_i$; $R=\sum P_i$, and if $R=O$ take $R'=R-2P_m\neq O$: some signed sum is $\neq O$, so $g(s,\cdot)$ and $\mathcal S(s,\cdot)$ share the root $x(R)\in\mathbb{F}_p$. Hence $\rho:=\mathrm{Res}_t(g,\mathcal S)\in\mathbb{F}_p[x]$ satisfies $\rho(s)=0$ whenever $L(s)\neq0$, so $\rho L$ vanishes on the full grid $S^m$ with $\deg_{x_i}(\rho L)\le\delta(\deg_{x_i}g+\deg_t g)+\delta<N$. Alon's Combinatorial Nullstellensatz gives $\rho L=0$, so $\rho=0$; thus $g,\mathcal S$ share a factor in $\mathbb{F}_p(x)[t]$; $\mathcal S$ irreducible and primitive in $t$ $\Rightarrow\mathcal S\mid g$ (Gauss). $\square$
*Consequence.* For **every** prime-field factor base (interval, digit set, PKM-parametrised $S=f(Z)$ with the bound divided by $\deg f$, random), the ideal of its relation set has no "unexpected hypersurface" below degree $\approx N/2^m$: the phenomenon the paper exhibits over $\mathbb{F}_{q^m}$ provably cannot occur in $x$-coordinates over $\mathbb{F}_p$ at degrees $<N/2^m$. The window $N/2^m\le d<N$ is not covered and is the experiment's target.

*Hilbert gate (Rust-first pseudocode).*
```
fn hilbert_gate(p, (a,b), S, m, d_max, T, seed) -> Vec<(d, rank_box, rank_ctrl, e)>
  // points: for s in S pick P_s with x(P_s)=s (sqrt mod p)
  // box sample: T tuples (s_1..s_m, x(R)), s_i uniform in S, R = sum eps_i P_{s_i}, resample if R == O
  // control sample: same with P_i uniform random in E(F_p)   // points of V(S_{m+1}) without box
  // for d in 1..=d_max: columns = monomials of degree <= d in (x_1..x_m, t); rows = samples
  //     rank over F_p (u64 Montgomery, p < 2^31; dense elimination, incremental by degree)
  //     e(d) = rank_ctrl(d) - rank_box(d)
  // saturation: rerun with 2T; require ranks unchanged (else enlarge T)
```
No summation polynomial is implemented: samples are produced by the group law.

**4. Hypothesis vs null.** H1 (structure exists): for interval/PKM factor bases, $e(d)\ge1$ for some $d<N$ not explained by sampling noise, i.e., a hypersurface through the relation set not in $(\mathcal S)$. H0 (barrier + no window structure): $e(d)=0$ for all $d<N$, and $e(N)=m$ exactly (the box polynomials $b_S(x_i)=\prod_{s\in S}(x_i-s)$, which are the built-in positive control). Prediction [pcc:unverified]: H0 for intervals, digit sets, PKM sets and random sets alike; the theorem already forces it for $d<(N-2^{m-1})/2^m$. Distinction: the CN barrier and the gate are new (as far as recalled; PKM's negative analysis is heuristic and system-specific); the Hilbert-function/Schur technique is the paper's (over $\mathbb{F}_{q^m}$).

**5. Charged cost model.** *Gate (not an attack):* for $m=2$, $N=32$, $d\le31$: $\binom{35}{3}=6545$ monomials, $T\approx2\cdot10^4$ rows, $\approx 8.6\cdot10^{11}$ $\mathbb{F}_p$-ops (~15 min single core), memory $<2$ GB; $m=3$, $N=16$, $d\le15$: $\binom{19}{4}=3876$ columns, $\approx1.8\cdot10^{11}$ ops. Failed trials: resampling when $R=O$ ($\approx N^{-1}$ rate). Verification: certificate replay (below). *Implied attack bound (heuristic linkage, stated honestly):* a Gröbner/XL-type decomposition in $x$-coordinates that exploits ideal structure of $D'_m(S)$ must reach degree $\ge(N-2^{m-1})/2^m$; with $N=p^{1/m}$ this is $\approx p^{1/m}/2^m$ and the linearisation matrix has $\gtrsim p^{1+1/m}/(2^{m(m+1)}(m+1)!)$ columns — above rho's $0.886\sqrt{p}$ for every $m$ with $p$ large; however the degree of regularity of the *specialised* system $(\mathcal S(\cdot,x_Q),b_S(x_i))$ is not literally bounded by the theorem (cancellations $u\mathcal S+\sum v_ib_S$ are possible), so end-to-end this is a barrier on *structure*, not a proof of the regularity degree. Same-target rho: $0.886\sqrt\ell$; IC baseline: PKM (no sub-rho variant known).

**6. Smallest discriminating experiment.** Instances: $p\in[2^{20},2^{28}]$ random primes, random $(a,b)$, $m\in\{2,3\}$; $S$ = interval $[0,N)\cap x(E(\mathbb{F}_p))$ (digit lead), $S=f([0,N'))$ with $\deg f\in\{2,3\}$ (PKM lead), random $S$ (matched null control), each with $N\in\{16,32\}$; 40 instances. *Planted positive controls:* (i) $e(N)=m$ must appear; (ii) restrict $t$ to a sub-box $S'$ of size $N'<N$ — the gate must report $e(d)\ge1$ at $d=N'$. *Support gate:* all planted controls detected in $\ge95\%$ of runs; saturation check passes. *Kill criterion for H1:* $e(d)=0$ for all $d<N$ on all interval/PKM instances $\Rightarrow$ H1 killed at these sizes; any robust $e(d)\ge1$ with $d<N$ on structured but not random $S$ $\Rightarrow$ escalate (extract $g$, test whether it lowers the Gröbner degree of regularity of the specialised PDP system). *Cap:* 8 CPU-h, 16 GB. *Certificate:* JSON with seed, $p,a,b,S,m,T$, per-degree ranks; for any $e(d)>0$ an explicit $g$ (coefficients mod $p$) that vanishes on all box samples and a control point where $g\neq0$ — replayable by evaluation alone. Public toy instances only.

**7. Lean 4 obligations.** (a) Box-degree lemma (`Polynomial.card_roots'`); (b) uniqueness of ring endomorphisms of $\mathbb{F}_p$ (`RingHom.ext_zmod`) — formalises "no linearized structure"; (c) Combinatorial Nullstellensatz (check whether Mathlib has a grid-vanishing version; otherwise formalise Alon's Thm 1.2, short induction); (d) resultant specialisation lemma and Gauss's lemma for $\mathbb{F}_p[x][t]$ (Mathlib resultant API: verify availability); (e) **hardest missing lemma:** irreducibility of $S_{m+1}$ over $\overline{\mathbb{F}}_p$ (asserted in Semaev 2004; needs an independent proof for formalisation) and any statement for the window $N/2^m\le d<N$.

**8. Dedup.** Advances the **PKM** and **digit** leads (and **PDP** generally) by supplying a rigorous structural barrier and a reusable gate that any future prime-field factor-base proposal must pass; distinct from Coppersmith/isogeny/higher-genus/Xedni.

---

## Coverage table

| # | arXiv ID | Title (short) | Status | Lead label |
|---|---|---|---|---|
| 55 | 2612.24020 | Diagonal anomaly / $g=2,d=1$ virtual structure constants | NO-GO | distinct |
| 56 | 2612.24173 | Positivity of Schubert structure constants in $QK_T(G/B)$ | NO-GO | distinct |
| 57 | 2612.25107 | Global lct and basepoint-freeness thresholds on abelian varieties | NO-GO | higher-genus/PDP (closed) |
| 58 | 2004.04279 | Trace theories, Bökstedt and Bott periodicity | NO-GO | distinct (closed) |
| 59 | 2507.05374 | $p$-adic Fourier theory in families | NO-GO | distinct (closed) |
| 60 | 2509.17929 | Injectivité cohomologique, sous-groupes de Bruhat–Tits | NO-GO | isogeny-adjacent (closed) |
| 61 | 2512.12979 | Higher differentiation via higher formal groupoids | NO-GO | distinct (closed) |
| 62 | 2604.01316 | Quartic Hecke $L$-functions and ranks of elliptic curves | NO-GO | Xedni (closed), CM rho (known) |
| 63 | 2606.13246 | $q$-analogue of the rational normal curve, linearized RS codes | PROPOSE (lower bound/gate) | PKM + digit + PDP |

Each of the nine assigned IDs appears exactly once; none merged, skipped, or reordered.

## Ranking by expected information gained per unit cost

1. **#63** — CN barrier (proof obligation, hours) + Hilbert gate (≤8 CPU-h): new rigorous structural statement for all prime-field factor bases plus a reusable gate; only executable item.
2. **#58** — constancy lemma for THH with coefficients (pure proof, ~1 h): closes a lead class cleanly.
3. **#61 / #59** — zero-cost literature checks confirming the anomalous-only scope of all $p$-adic/formal-group routes.
4. **#60** — optional embedding-degree toy (1 CPU-h) confirming that the cohomological route is Frey–Rück.
5. **#62** — trivial rigidity/exponent lemmas (minutes); closes the CM-twist xedni variant.
6. **#57** — minutes of literature checking; optional 1 CPU-h toy expected to show no change.
7. **#56, #55** — definitional checks only; no information about ECDLP is obtainable.

## Primary sources checked

- Supplied Atom metadata and abstracts for arXiv:2612.24020, 2612.24173, 2612.25107, 2004.04279, 2507.05374, 2509.17929, 2512.12979, 2604.01316, 2606.13246 (the only paper content used).
- Recalled prior art (from training knowledge; not re-browsed; verify before citing): Semaev, "Summation polynomials and the DLP on elliptic curves" (ePrint 2004/031); Gaudry (J. Symb. Comp. 2009); Diem (Compositio 2011); Petit–Kosters–Messeng (PKC 2016); Faugère–Perret–Petit–Renault (EUROCRYPT 2012); Gaudry–Thomé–Thériault–Diem (Math. Comp. 2007); Smart (J. Cryptology 1999), Semaev 1998, Satoh–Araki 1998; Menezes–Okamoto–Vanstone 1993; Frey–Rück 1994; Balasubramanian–Koblitz 1998; Shoup (EUROCRYPT 1997); Silverman, xedni (DCC 2000) and Jacobson–Koblitz–Silverman–Stein–Teske (DCC 2000); Wiener–Zuccherato 1998; Duursma–Gaudry–Morain (ASIACRYPT 1999); Gallant–Lambert–Vanstone 2001; Jao–Miller–Venkatesan (ASIACRYPT 2005); Alon, "Combinatorial Nullstellensatz" (CPC 1999); Couvreur–Gaborit–Gauthier-Umaña–Otmani–Tillich (DCC 2014), Couvreur–Otmani–Tillich (squares of codes), Overbeck (Gabidulin); Amice 1964; Schneider–Teitelbaum 2001; Katz (Eisenstein measures); Kedlaya 2001; Satoh 2000; Jiang–Pareschi (basepoint-freeness threshold); Mumford, "On the equations defining abelian varieties"; Hochschild–Kostant–Rosenberg; Hesselholt (THH of smooth $\mathbb{F}_p$-algebras); Coates–Wiles 1977; Rubin 1991.
- Mathlib lemma names cited (`Polynomial.card_roots'`, `RingHom.ext_zmod`, `Subgroup.card_subgroup_dvd_card`, `orderOf_dvd_card`, `groupCohomology`, `KaehlerDifferential`) are from memory; the existence/naming of a Combinatorial Nullstellensatz and of a resultant specialisation lemma in Mathlib is explicitly uncertain and listed as an obligation to verify.
