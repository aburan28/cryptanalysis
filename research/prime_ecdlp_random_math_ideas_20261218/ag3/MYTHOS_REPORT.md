# Prime-field ECDLP idea-assessment cards — assigned entries 19–27 (nine entries)

**Working assumptions (shared by all cards).** Target: $E/\mathbb F_p$, $p>3$ prime, $E(\mathbb F_p)=\langle P\rangle$ of prime order $n\approx p$, $Q=kP$, $k$ unknown. "Group op" = one affine addition ≈ 1 inversion + 3 multiplications (≈ 6–10 M with batched inversion). Baselines for every "same-target" comparison:

* **Pollard rho** (van Oorschot–Wiener parallel, distinguished points): expected $\sqrt{\pi n/2}\approx1.25\sqrt n$ group ops, memory independent of $n$ (set by the distinguished-point rate), final verification $\approx1.5\log_2 n$ group ops to check $kP=Q$. [pcc:unverified]
* **Best relevant index-calculus (IC) comparator over a prime field**: Semaev summation-polynomial decomposition with factor base $\mathcal F_m=\{R:x(R)<p^{1/m}\}$ and PDP solved by Gröbner/resultants (Semaev 2004; Diem 2011; Petit–Quisquater-type analyses). As of my knowledge cutoff no instantiation over a *prime* field has heuristic cost below $\sqrt n$; the honest comparator cost is $\gg\sqrt n$ (relation search alone is $\ge p^{1/2}\cdot$poly). No published subexponential prime-field ECDLP algorithm exists; I do not invent one.

I work only from the supplied abstracts (the IDs are 2612.* and post-date my training data); statements about the papers' internals beyond the abstracts are flagged. All predictions below are **[pcc:unverified]**. No experiments were run; nothing was browsed.

Status summary: **9 × NO-GO**. In every case the paper's genuine ingredient collapses, over $\mathbb F_p$, to an oracle that is implemented *by the group law itself* (so Shoup's generic lower bound $\Omega(\sqrt n)$ applies to any use of it), or lives in a group/regime that is not the hard prime-field ECDLP (G$_m$ periods, Tate curves, supersingular curves), or is characteristic-zero-only with no $\mathbb F_p$ shadow. Each card gives the precise obstruction, the missing bridge, and the cheapest experiment/check that pins the scope.

---

## Card 19 — 2612.26965 — *Supports for Moduli Spaces of Curves of Genus 1* (Zhjeqi)

**1. Status: NO-GO** (pointwise-invisibility obstruction).

**2. Ingredient and prior-art boundary.** The paper determines which stable-graph strata of $\overline{\mathcal M}_{1,n}$ are strict supports in Saito's decomposition theorem for $f_{m,n,+}\mathbb Q^H_{\overline{\mathcal M}_{1,m}}[m]$, $f_{m,n}$ the forgetful map. Hodge modules are characteristic-zero/complex. The ℓ-adic decomposition theorem (BBD) gives the same *formalism* for $Rf_{m,n,*}\mathbb Q_\ell$ over $\mathbb F_p$, so an $\mathbb F_p$-analogue of the support list is plausible [pcc:unverified], but it is a statement about $Rf_*$ of the **constant** sheaf, i.e. about all genus-1 curves at once.

**3. Attempted construction and where it breaks.** The DLP instance is the $\mathbb F_p$-point $x=(E,O,P,Q)\in\mathcal M_{1,3}(\mathbb F_p)$ (Q enters only through its coordinates as a marking). Let $s_k:\mathcal M_{1,2}\to\mathcal M_{1,3}$, $(E,O,P)\mapsto(E,O,P,kP)$ and $L_k=\mathrm{im}(s_k)$. ECDLP $\iff$ find $k\in\mathbb Z/n$ with $x\in L_k(\mathbb F_p)$. The loci $L_k$ *are* cohomologically distinguishable: on a fibre $E\times E$ with $F_1=E\times\{\mathrm{pt}\}$, $F_2=\{\mathrm{pt}\}\times E$, $\Delta$, the graph $\Gamma_k$ of $[k]$ has class [pcc:unverified]
$$[\Gamma_k]=(1-k)F_1+(k^2-k)F_2+k\Delta\qquad(\Gamma_k\cdot F_1=k^2,\ \Gamma_k\cdot F_2=1,\ \Gamma_k\cdot\Delta=(k-1)^2,\ \Gamma_k^2=0),$$
so $k\mapsto[\Gamma_k]$ is injective over $\mathbb Z$. But (i) the paper's supports are *stable-graph (boundary) strata*; the $L_k$ are interior, non-boundary loci, so no summand of $f_{3,2,+}$ has support $L_k$ and the decomposition data carry no $k$-dependent term; (ii) over $\mathbb F_p$, the only computable pointwise consequence of $Rf_{3,2,*}\mathbb Q_\ell$ at $(E,O,P)$ is, by Grothendieck–Lefschetz, the fibre count $\#(E(\mathbb F_p)\setminus\{O,P\})=n-2$, independent of $P$ and of $k$; (iii) the trace function of the constant sheaf on $L_k$ at $x$ is the indicator $1_{L_k}(x)$, and no global datum (class, support, Frobenius eigenvalues) evaluates an indicator at a point faster than membership testing. Scalar verification would be the standard $kP\stackrel?=Q$.

**4. Hypothesis / null.** H1 (new, unsupported): support data of $f_{m,n}$ induce a computable function of $(E,O,P,Q)/\mathbb F_p$ depending on $k$ beyond "$Q\in\langle P\rangle$". H0: every Frobenius-trace quantity derived from $Rf_{m,n,*}$ at a point factors through $\#E(\mathbb F_p)$ and the (open) stratum of the point. H0 holds by Lefschetz plus the support theorem; H1 is not a published result and is contradicted by (iii).

**5. Charged cost.** The only executable derivative (fibre counts) costs nothing and yields nothing. The naive instantiation "test $x\in L_k$ for each $k$" is $n\cdot O(\log n)$ group ops $\gg$ rho ($1.25\sqrt n$). No stage can be presented as end-to-end because there is no stage.

**6. Scope-confirming experiment (Rust, trivial).** For $p\in\{101,1009\}$ enumerate all $(E,O,P)$ with $\#E(\mathbb F_p)$ prime and check that the fibre cardinality of $f_{3,2}$ at $(E,O,P)$ equals $\#E(\mathbb F_p)-2$ for every $P$ (planted $Q=kP$ vs random $Q$ changes nothing). Support gate: 100% of cases. Kill criterion for the no-go: any $P$-dependence (impossible; the check certifies the scope statement). Cap: minutes. Certificate: enumeration log + seeds.

**7. Lean 4 obligations.** Feasible now: "the fibre of the forgetful map over $(E,O,P)$ is $E\setminus\{O,P\}$" (set-level). Hardest missing lemma: ℓ-adic analogue of the support theorem — not formalizable in Mathlib; also irrelevant to lifting the no-go.

**8. Dedup.** Distinct from PKM/Xedni/Coppersmith/isogeny/higher-genus/digit/PDP. Label: **moduli-cohomology/point-count family — dead (pointwise invisibility)**.

---

## Card 20 — 2612.26971 — *Computing global Ext groups over noncommutative projective schemes* (Li)

**1. Status: NO-GO** (twist-oracle = translation oracle; no $j$-amortization).

**2. Ingredient and boundary.** Algorithms with explicit truncation bounds reducing global $\mathrm{Ext}$ in $\mathrm{qgr}$-$A$ (Artin–Zhang) to $\mathrm{Ext}$ over the graded ring $A$. Algebraic; nothing in the abstract restricts characteristic — usable over $\mathbb F_p$ (Gröbner bases over $\mathbb F_p$) [pcc:unverified for the exact finiteness hypotheses].

**3. Construction attempt (group representation) and collapse.** Take $B=B(E,L,\sigma)$, the twisted homogeneous coordinate ring with $L=\mathcal O_E(3O)$, $\sigma=$ translation by $\tau:=P$ (Artin–Van den Bergh; for a Hesse-form $E$ this is $A(E,\tau)/(g)$, ATV 1990). $B_m=H^0(E,L\otimes\sigma^*L\otimes\cdots\otimes(\sigma^{m-1})^*L)$, $f\cdot g=f\otimes(\sigma^m)^*g$. Point modules $M_R$ ($R\in E(\mathbb F_p)$; $Q$ enters as the linear forms vanishing at $(x_Q,y_Q)$). Under $\mathrm{qgr}$-$B\simeq\mathrm{coh}(E)$ the twist $(1)$ is the autoequivalence $T=\sigma^*(-)\otimes L$, and $T^j\mathcal O_R=\mathcal O_{\sigma^{\mp j}R}$. Hence
$$\mathrm{Hom}_{\mathrm{qgr}}(\pi M_O,\pi M_Q(j))\neq0\iff Q=\pm jP .$$
So the paper's $\mathrm{Ext}$ algorithm yields an exact "is $Q=\pm jP$?" oracle. But computing $\pi M_Q(j)$ in degrees $\ge d$ (the truncation the algorithm needs) requires the point $\sigma^{\pm(j+d)}(Q)=Q\pm(j+d)P$: the ring-level computation is $O(j)$ group ops degree-by-degree, or $O(\log j)$ if one shortcuts with double-and-add — i.e. the oracle *is* scalar multiplication. Searching $j$ (BSGS over $j$) is unchanged. Higher $\mathrm{Ext}^i$ between point objects are supported on $R'\in\{R,\sigma^{\pm1}R\}$ (one-step data) [pcc:unverified sign conventions]. Verification: $kP\stackrel?=Q$.

**4. Hypothesis / null.** H1: some $\mathrm{Ext}$-computable invariant of $(B,\pi M_Q)$ depends on $\log_P Q$ in a way admitting bisection/meet-in-the-middle at cost $o(\sqrt n)$. H0: every such invariant is a function of finitely many translates $Q\pm jP$ for explicitly enumerated $j$, so any algorithm using it is generic and bound by $\Omega(\sqrt n)$ (Shoup 1997). H0 follows from the equivalence $\mathrm{qgr}\text{-}B\simeq\mathrm{coh}(E)$ with $T$ acting by translation.

**5. Charged cost.** Setup: Riemann–Roch bases for $B_{\le d}$, $O(d^2)$ $\mathbb F_p$-ops. Online: oracle per $j$ ≈ $1.5\log_2 n$ group ops (+ truncation overhead); $j$-search BSGS $2\sqrt n$ oracle calls ≈ $3\sqrt n\log_2 n$ group ops, memory $\sqrt n$ — worse than rho ($1.25\sqrt n$, $O(1)$ memory) by a $\log n$ factor. IC comparator irrelevant (no decomposition is produced).

**6. Scope-confirming experiment (Rust).** $p\approx10^4$, prime $n$; implement $B_{\le 60}$ explicitly via $L(3\sum_{i<m}[-iP])$ and the twisted product; build $M_O,M_Q$; compute $\mathrm{Hom}_{gr}((M_O)_{\ge d},M_Q(j))$ with the paper's truncation for $j\le 60$. Controls: planted $Q=jP$ vs random $Q$ ($10^3$ trials each). Support gate: nonvanishing $\iff Q=\pm jP$ in 100% of trials. Kill criterion (for the no-go): ring-level cost sublinear in $j$ without calling point scalar multiplication. Cap: 1 CPU-hour. Certificate: seeds, $(x_Q,y_Q)$, computed $j$, replayable check $jP=\pm Q$.

**7. Lean 4.** Feasible: "$(M_R)_{\ge1}[1]\cong M_{\sigma^{\pm1}R}$ as graded $B$-modules" for the explicit $B$. Hardest missing: Artin–Zhang $\mathrm{qgr}$ formalism and $\mathrm{qgr}\text{-}B\simeq\mathrm{coh}(E)$ — far beyond Mathlib.

**8. Dedup.** Distinct from all atlas leads (no existing "noncommutative coordinate ring" lead). Label: **NC-coordinate-ring group representation — dead (twist = translation)**.

---

## Card 21 — 2612.27037 — *Rationality criteria and Parametrizations of Swung Surfaces* (Dan, Lávička, Sendra, Vršek)

**1. Status: NO-GO** (parametrization is a coordinate change; Lüroth-type obstruction).

**2. Ingredient and boundary.** Swung surface $S$ from profile $C_1$ and trajectory $C_2$ with compatible cyclic symmetries; $S\sim(C_1\times C_2)/C_m$, a cyclic cover of $\mathbb P^1\times\mathbb P^1$; if one curve has $\le2$ branch points, $S$ is rational *even if the other has positive genus*, with explicit parametrization. The non-rationality part (pluricanonical forms, cyclic quotient singularities) is characteristic-0; the explicit rational parametrization is algebraic and works over $\mathbb F_p$ when $p\nmid m$ and needed roots of unity exist.

**3. Construction and collapse.** Profile $E:y^2=f(x)$ with involution $y\mapsto-y$; trajectory $\mathbb P^1$ with $z\mapsto-z$ (2 branch points). $S=(E\times\mathbb P^1)/\langle(\iota,-1)\rangle$: function field $\mathbb F_p(x,u,v)$, $u=z^2$, $v=yz$, $v^2=u\,f(x)$. Rational parametrization $(x,t)\mapsto(x,\ f(x)t^2,\ f(x)t)$. A pair $(R,z)$, $R=(x_R,y_R)\in E(\mathbb F_p)$, maps to parameters $(x_R,\ t=z/y_R)$: the parametrization is the rational coordinate change $y=z/t$ on each $E$-fibre. Pulling the group law back to $(x,t)$ gives the Weierstrass formulas verbatim (same op count). Structural reason: every morphism from a rational curve to $E$ is constant (genus), so no birational parametrization of a surface fibred by copies of $E$ can map lines/conics of the parameter plane onto $E$-fibres — the $E$-fibres are plane cubics in disguise, exactly the input situation. $Q$ enters as $(x_Q,y_Q)$; verification $kP\stackrel?=Q$.

**4. Hypothesis / null.** H1: a rational parametrization of a swung surface containing $E$ linearizes/simplifies the group law or exposes a factor base. H0: it is a birational coordinate change on $E$, cost-neutral. H0 is a theorem (Lüroth + genus).

**5. Charged cost.** Setup: none beyond computing $f$. Online: identical to Weierstrass arithmetic; a rho walk in $(x,t)$ coordinates costs $\ge1.25\sqrt n$ group ops. No IC content.

**6. Scope-confirming experiment (Rust).** $p=10007$, prime-order $E$; implement the $(x,t)$ coordinates; count $\mathbb F_p$ multiplications per addition vs. affine Weierstrass over $10^5$ random pairs (planted vs random $Q$ irrelevant). Gate: op counts equal up to the cost of the change of variables. Kill: any sub-Weierstrass cost. Cap: minutes. Certificate: op-count log.

**7. Lean 4.** Feasible: "$v^2=u f(x)$ is parametrized by $(x,f t^2,f t)$ and the map is birational" (field-theoretic). Hardest missing: "no nonconstant morphism $\mathbb A^1\to E$" (needs genus/Riemann–Hurwitz, not in Mathlib).

**8. Dedup.** Distinct; label **rational-surface coordinate change — dead**.

---

## Card 22 — 2612.27055 — *Embedded multiple curves and the integrability of ribbons* (Arbarello, Bruno, Lelli-Chiesa)

**1. Status: NO-GO** (integrability test = Abel/Cayley–Bacharach linear algebra of size $\Theta(k^2)$).

**2. Ingredient and boundary.** Ribbons $C_2\subset\mathbb P^r$ over $C$ with conormal bundle $L$, inductive extension to primitive multiple curves/formal surfaces, realization as base loci of quadrics; Wahl-map criterion for canonical curves of Clifford index $\ge2$ (so $g\ge5$); Prym-canonical examples. Characteristic 0 (Gaussian/Wahl map theory). Elliptic curves have no canonical embedding; the only $\mathbb F_p$-shadow is the first-order neighbourhood of $E$ in a surface.

**3. Construction attempt and collapse.** $E\subset\mathbb P^2$ with flex origin $O$; blow up $P_1,\dots,P_9\in E(\mathbb F_p)$ to get $X$; $\tilde E$ has normal bundle $N=\mathcal O_E(3H-\sum P_i)$, $\deg N=0$. The ribbon $2\tilde E$ "integrates" to an actual pencil iff $h^0(N)=1$ iff $N\cong\mathcal O_E$ iff $\sum P_i=0$ in $E(\mathbb F_p)$ — i.e. iff the $9\times10$ cubic-interpolation matrix drops rank (Cayley–Bacharach). So the only ECDLP-relevant integrability statement is a group identity decided by linear algebra. For $Q=kP$ one needs a class $dH-m_PE_P-m_QE_Q-m_OE_O$ with $m_P+m_Q+m_O=3d$ and $m_QQ+m_PP\sim(3d-m_O)O$; with $m_Q=1$ this forces $m_P\equiv-k$, $d\ge k/3$, interpolation dimension $\Theta(k^2)=\Theta(n^2)$. Using $N$ auxiliary points $P_i=a_iP+b_iQ$ lowers the required $d$ to $\approx n^{1/(N-1)}$ (pigeonhole) but the number of candidate multiplicity vectors is $\approx n$, each needing a rank test — brute force. Batching all multiplicity vectors at once means finding $F\in\mathbb F_p[x,y,z]_d$ with $\mathrm{supp}(\mathrm{div}F|_E)\subseteq\{P_i\}\cup\{O\}$, i.e. an $S$-unit of $E\setminus S$; computing $S$-units of a genus-1 function field over $\mathbb F_p$ is equivalent to computing the relation lattice of $S$ in $E(\mathbb F_p)$ (Hess-type algorithms are subexponential only for small $q$, large genus). $Q$ enters as a blow-up centre $(x_Q,y_Q)$; verification $kP\stackrel?=Q$.

**4. Hypothesis / null.** H1: integrability/obstruction classes of ribbons over $E$ encode a degree-0 line bundle $\mathcal O_E(Q-kP+(k-1)O)$ compactly and test its triviality cheaper than scalar multiplication. H0: any triviality test of $\mathcal O_E(D)$ for $D=\sum c_iP_i$ costs $\ge$ the generic-group cost of evaluating $\sum c_iP_i$ unless it uses $\mathbb F_p$-coordinates non-generically; the ribbon formalism uses only $h^0$ computations, which here are interpolation ranks of size $\Theta(d^2)\ge\Theta(k^2/9)$. H0 holds by the dimension count.

**5. Charged cost.** Setup: none. Online (single-class test): $M=\binom{d+2}{2}\approx k^2/18$ unknowns, rank computation $O(M^\omega)$ $\mathbb F_p$-ops $\approx n^{2\omega}/18^\omega$ — astronomically above rho. Multi-point variant: $\approx n$ rank tests of size $n^{2/(N-1)}$: still $\ge n\gg\sqrt n$. IC comparator ($\gg\sqrt n$) is not reached either.

**6. Scope-confirming experiment (Rust).** $p=10007$, prime $n$; (a) Cayley–Bacharach: for $10^3$ random 8-tuples, verify the 9th base point equals $-\sum_{i\le8}P_i$; (b) for $k=3,\dots,60$ with planted $Q=kP$ (control: random $Q$), test existence of a degree-$d$ curve, $d=\lceil k/3\rceil$, meeting $E$ only at $P$ (mult $k$), $Q$ (mult 1), $O$; record rank-test cost. Gate: detection exact; cost $\propto d^{2\omega}$. Kill: cost growth sub-quadratic in $k$ without using point multiplication. Cap: 1 CPU-hour. Certificate: seeds + rank logs + $kP=Q$ replay.

**7. Lean 4.** Feasible: "a degree-$d$ form $F$ with $\mathrm{div}(F|_E)=\sum m_iP_i$ exists iff $\sum m_iP_i\sim dH|_E$" (Abel; requires divisor-class theory on $E$ — partially available). Hardest: Riemann–Roch on $E$ for the $h^0(N)$ equivalence.

**8. Dedup.** Shares its terminal obstruction (relation-lattice/$S$-unit equivalence) with Xedni-type leads; mechanism (surface-integrability) is distinct. Label: **Xedni-adjacent relation-lattice via normal-bundle triviality — dead**.

---

## Card 23 — 2612.27100 — *Unirationality of del Pezzo surfaces of degree 2 from ramification points* (Shramov)

**1. Status: NO-GO** (prime-field cover/descent obstruction).

**2. Ingredient and boundary.** $X$ smooth dP2, $\mathrm{char}\neq2$: $X$ is unirational if the branch quartic $B$ has a rational point that is neither a hyperflex nor fixed by an involution of $B$. Valid over $\mathbb F_p$ (char ≠ 2). Prior art: over finite fields all dP2 are unirational (Salgado–Testa–Várilly-Alvarado 2014 with exceptions; Festi–van Luijk 2016 without), so over $\mathbb F_p$ the theorem adds a *construction* of the unirational map from a ramification point, not existence.

**3. Construction attempt and collapse.** $X:w^2=f_4(x,y,z)\to\mathbb P^2$. For a line $\ell$ meeting $B$ in 4 points, $C_\ell=\pi^{-1}(\ell)$ is a genus-1 curve $w^2=f_4|_\ell$ (anticanonical). Fix $x_0\in\mathbb P^2$; the pencil $\{C_\ell:\ell\ni x_0\}$ has 2 base points; blowing them up gives a rational elliptic surface $S\to\mathbb P^1$ with sections, so each $C_\ell$ with a point becomes an elliptic curve $E_\ell/\mathbb F_p$, and conversely any given $E/\mathbb F_p$ can be realized as a fibre of some such $S$ (pencil of cubics through 8 points of $E$, or quartic-model variants). A unirational $\varphi:\mathbb P^2\dashrightarrow X$ of degree $\delta$ restricts to a dominant map $D_\ell\to C_\ell$ from a plane curve $D_\ell$ of genus $g\ge1$. Transporting ECDLP along $D_\ell\to E_\ell$ puts it into $\mathrm{Jac}(D_\ell)(\mathbb F_p)$ (genus $g$ over the *same* prime field): the best algorithms there cost $\tilde O(p^{2-2/g})\ge p$ for $g\ge2$ (Gaudry–Thériault–Thomé–Diem 2007; Diem 2006), far above rho's $p^{1/2}$; for $g=1$ it is the original problem. GHS/Diem-style cover attacks gain only through Weil restriction over a proper subfield, which $\mathbb F_p$ lacks. The Mordell–Weil specialization $MW(S)\cong E_8\to E_\ell(\mathbb F_p)$ sends explicit sections to explicit points; its kernel (index $n$) *is* the relation lattice; by the Gaussian heuristic it contains a section of height $\approx0.47\,n^{1/4}$ vanishing at the fibre, but locating it requires enumerating $\approx n$ classes or a birthday search ($\sqrt n$) — no gain [pcc:unverified heuristic]. $Q$ enters as a point of $C_\ell$ via the quartic model; verification $kP\stackrel?=Q$.

**4. Hypothesis / null.** H1: a unirational parametrization of a surface containing $E$ yields a decomposition oracle or a cheaper DLP via $\mathrm{Jac}(D_\ell)$. H0: covers over the same prime field strictly lose (cost $\ge p^{2-2/g}$), and specialization lattices are DLP-equivalent. H0 holds by the cited complexity results.

**5. Charged cost.** Setup: constructing $\varphi$ (poly in $\log p$). Online: IC in $\mathrm{Jac}(D_\ell)$: $\ge p^{2-2/g}\cdot$poly $\gg1.25\sqrt n$. Specialization route: $\sqrt n$ birthday at best. No stage below rho.

**6. Scope-confirming check.** Literature: Festi–van Luijk 2016; STVA 2014; GTTD 2007 complexity table. Toy symbolic experiment: for $p=10007$ and a random dP2, compute the degree and genus of the pullback $D_\ell$ of three random $C_\ell$ under Manin's degree-4 unirational map (or Shramov's, once implemented): gate $g(D_\ell)\ge2$ in all trials; kill criterion for the no-go: a pullback $D_\ell$ of genus 1 *and* a non-isogeny map (impossible); cap 1 CPU-hour; certificate: equations + genus computations.

**7. Lean 4.** Feasible: "$w^2=f_4|_\ell$ defines a genus-1 curve when the 4 roots are distinct" (via hyperelliptic genus formula — partially available). Hardest missing: complexity theorems for Jacobian index calculus (not formalizable as stated).

**8. Dedup.** Advances nothing; it is the standard **higher-genus/cover lead with the prime-field Weil-restriction obstruction** — label: **cover lead, prime-field dead end (known)**.

---

## Card 24 — 2612.27120 — *Real Rational Surface Automorphisms: Mapping Class Factorizations and Artin Groups* (Kim)

**1. Status: NO-GO** (automorphism-existence oracle is a system of linear congruences in $k$; no independent oracle).

**2. Ingredient and boundary.** Real quadratic birational maps preserving a *cuspidal* cubic, lifting to automorphisms $F$ of rational surfaces $X$ (Picard rank $N+1\ge11$); Dehn-twist factorizations on $\Sigma_N=X(\mathbb R)\setminus$cubic with configuration graph $E_N$; Artin-group lifts projecting to $W(E_N)$ and recovering $F^{-1}_*$ on $\mathrm{Pic}(X)$. Mapping-class/Artin-group content is real-topological (no $\mathbb F_p$ analogue). The algebraic shadow is the McMullen/Diller framework: marked blow-ups of $\mathbb P^2$ along an anticanonical cubic $C$, period map $\phi:K^\perp\to\mathrm{Pic}^0(C)$, and realizability of $w\in W(E_N)$ by an automorphism iff $\phi\circ w=\delta\cdot\phi$ ($\delta$ the multiplier of $F|_C$). For the cuspidal cubic $\mathrm{Pic}^0=\mathbb G_a$, so over $\mathbb F_p$ the relevant group is $\mathbb F_p^+$ (trivial DLP).

**3. Construction attempt and collapse.** Replace $C$ by $E$ and take centres $P_i=a_iP+b_iQ\in E(\mathbb F_p)$ ($Q$ enters via coordinates; $a_i,b_i$ known). Extended period $\Phi:\mathrm{Pic}(X)\to\mathrm{Pic}(E)$, $H\mapsto3O$, $E_i\mapsto P_i$; on $K^\perp$ write $\phi(x)=(u\cdot x)P$ with $u=a+kb\in(\mathbb Z/n)^{N-1}$. Facts: (i) the Coble/Cremona action of $W(E_N)$ on configurations on $E$ is $\phi\mapsto\phi\circ s_\alpha$, e.g. $s_{H-E_1-E_2-E_3}$ sends $P_1\mapsto-(P_2+P_3)$ — group-law linear; (ii) $w$ is realized by an automorphism with translation restriction iff $\phi\circ w=\phi$ iff $w^{T}u\equiv u\pmod n$, i.e. $\mathrm{Aut}$-realizability $\iff$ $u$ (hence $k$) satisfies $N-1$ linear congruences determined by $w$; (iii) effective roots $\alpha\in\ker\phi$, $\alpha^2=-2$, correspond to $(-2)$-curves and to small-coefficient relations $\sum m_iP_i=3dO$ (Riemann–Roch effectivity: $\phi(\alpha)=0\Rightarrow\pm\alpha$ effective). The DLP is thus equivalent to identifying the line $[u]\in\mathbb P((\mathbb Z/n)^{N-1})$ from membership tests "$w\in\mathrm{Stab}(u)$". But each membership test is *implemented by us* with $O(N\log n)$ group ops and reveals only whether $k$ solves the congruences — a guess-and-check oracle; random $w$ lies in the stabilizer with probability $n^{-(N-2)}$. The effective-root route is Card 22's relation search (enumerate $\approx n$ classes). Verification $kP\stackrel?=Q$. [pcc:unverified]

**4. Hypothesis / null.** H1: there is a decision procedure for "$w\in W(E_N)$ is realized by an automorphism of $X$" (equivalently for the existence of a $(-2)$-curve in a class) that does not reduce to evaluating $\phi\circ w$ and costs $o(\sqrt n)$ amortized over many $w$. H0: realizability is exactly $\phi\circ w=\phi$ (Torelli for anticanonical rational surfaces, Looijenga/McMullen/GHK), hence a group-law identity; any algorithm using only it is generic. H0 is the published result (char 0); its $\mathbb F_p$ version is expected [pcc:unverified] but the no-go only needs the "⇒" direction, which is the period compatibility, valid in any characteristic.

**5. Charged cost.** Per membership test: $\approx(N-1)\cdot N\cdot1.5\log_2 n$ group ops; expected tests to hit the stabilizer by random $w$: $n^{N-2}$ — absurd; by structured transvections: $n$ guesses; by effective-root enumeration: $\approx n$ interpolation rank tests of size $n^{2/(N-2)}$. All $\gg1.25\sqrt n$.

**6. Scope-confirming experiment (Rust).** $p=10007$, $N=10$ points $P_i=a_iP+b_iQ$; implement the Cremona action on configurations (quadratic transformation based at $P_1,P_2,P_3$ and the identification $E\cong E'$) and verify $\phi'=\phi\circ s_\alpha$ on $10^4$ random configurations (gate 100%), then verify that for random $w$ of word length $\le10$ the realizability condition is a linear congruence system in $k$ solvable only when $k$ is the planted log (control: random $Q$ gives inconsistent systems). Kill criterion for the no-go: any $w$ whose realizability test is cheaper than evaluating the congruences. Cap: 1 CPU-hour. Certificate: seeds, configurations, congruence logs, $kP=Q$ replay.

**7. Lean 4.** Feasible: "a group endomorphism of $\mathbb Z/n$ fixing $u$ ... stabilizer characterization $w^Tu=u$" (linear algebra over $\mathbb Z/n$). Hardest missing: Torelli/period compatibility for anticanonical rational surfaces (deep, not in Mathlib).

**8. Dedup.** Distinct mechanism (Weyl-group congruence-stabilizer reformulation), same terminal obstruction as Card 22 and Xedni. Label: **Weyl-group/period lead — dead (oracle not independent of group law)**.

---

## Card 25 — 2612.27129 — *Mirrors of $q$-Painlevé surfaces and mock modularity* (Mizuno)

**1. Status: NO-GO** (periods live in $\mathbb G_m$; elliptic curve appears only in the Tate/punctured-disc regime; no convergence in $\mathbb F_p$).

**2. Ingredient and boundary.** For $(Y,D)$ with $D$ a nef anticanonical *nodal cycle*, $D^2=0$ (Sakai's multiplicative-type surfaces), the GHK log-GW generating series and theta-basis structure constants converge absolutely for characters $\chi:\mathrm{Pic}(Y)\to\mathbb C^\times$ with $0<|\chi(D)|<1$; the mirror algebra gives a flat projective family with a smooth elliptic curve as boundary; completions are weak mixed mock Jacobi forms. Complex-analytic (absolute convergence, holomorphic anomaly, Jacobi transformations). The GHK input (scattering diagrams, log GW counts) is integral and combinatorial, but the series are infinite in $z^{[D]}$ because $D^2=0$.

**3. Construction attempt and collapse.** Over $\mathbb F_p$ the natural $(Y,D)$ is $\mathbb P^2$ blown up at 9 points of a split nodal cubic, period $\chi:\mathrm{Pic}(Y)\to\mathbb F_p^\times$, $q=\chi(D)$. (a) The surface-side group is $\mathbb G_m(\mathbb F_p)=\mathbb F_p^\times$ (or the norm-1 torus of $\mathbb F_{p^2}$ for a non-split node) — the *finite-field* DLP, already subexponential, not ECDLP. (b) The elliptic curve produced is the boundary of the mirror family over the punctured $q$-disc; this is the Tate-curve regime $|q|<1$ (identification with $E_q=\mathbb C^\times/q^{\mathbb Z}$ is the expected one [pcc:unverified]). The only non-archimedean specialization that makes the series converge is $q\in p\mathbb Z_p$, giving an elliptic curve over $\mathbb Q_p$ with split multiplicative reduction, whose reduction mod $p$ is the nodal cubic again — never an ECDLP target (good reduction). (c) Evaluating the infinite $q$-series at $q\in\mathbb F_p^\times$ (finite order) has no meaning absent a modular-congruence truncation, and even a mod-$p$ modular-forms interpretation returns Hecke data, not pointwise group logarithms. No way for $Q$ to enter other than as an $\mathbb F_p$-point of a boundary curve whose group structure the theta algebra does not compute.

**4. Hypothesis / null.** H1: a GHK-type mirror for a pair $(Y,E)$ with $E$ a *smooth* genus-1 anticanonical curve over $\mathbb F_p$ exists with computable structure constants whose evaluation at the period point $\phi\in\mathrm{Hom}(K^\perp,E(\mathbb F_p))$ detects relations faster than the group law. H0: no such construction exists (smooth-boundary mirror symmetry for log CY surfaces is not within the GHK scattering framework; the only available theory needs a toric model/nodal cycle), and the nodal-cycle theory sees only $\mathbb G_m$-periods. Missing bridge: precisely the smooth-anticanonical GHK construction plus a proof that theta structure constants are algorithmically sensitive to $\phi$ — neither exists. [pcc:unverified]

**5. Charged cost.** Not instantiable; the $\mathbb F_p^\times$ shadow gives, for the finite-field DLP, nothing beyond index calculus; for ECDLP zero stages exist. Rho $1.25\sqrt n$ unchallenged.

**6. Scope-confirming check.** Literature: GHK 2015 (periods are characters of $\mathrm{Pic}$ into $\mathbb G_m$; mirror for nodal cycles only); Sakai 2001 (types $A_0^{(1)*}$ nodal vs $A_0^{(1)}$ elliptic). Minimal computation: implement the first few scattering-diagram terms for a 9-point nodal-cubic blow-up and check that the boundary curve's $j$-invariant expansion matches $1/q+744+O(q)$ to $O(q^3)$ (gate: match ⇒ Tate regime confirmed; mismatch does not revive the lead). Cap: 2 CPU-hours (symbolic). Certificate: the truncated series.

**7. Lean 4.** Nothing feasible or needed; hardest missing lemma: existence/uniqueness of the GHK mirror family (far out of reach).

**8. Dedup.** Distinct; label **multiplicative-period/Tate lead — dead (wrong group, wrong reduction type)**.

---

## Card 26 — 2612.27159 — *Minimal dynamical degrees on projective hyper-Kähler manifolds* (Martin, Mezzedimi)

**1. Status: NO-GO** (endomorphisms act as scalars on $E(\mathbb F_p)$; supersingular targets are MOV-reducible).

**2. Ingredient and boundary.** Minimal first dynamical degree $>1$ of birational automorphisms of projective HK manifolds (four known types); the $(U\oplus A_4)$-polarized OG6; new dynamical degrees in positive characteristic from supersingular abelian surfaces with minimal entropy. Complex/characteristic-0 for HK; the positive-characteristic part uses $A=E\times E$ with $E$ supersingular, $\mathrm{End}(A)=M_2(\mathcal O)$ ($\mathcal O$ maximal order in $B_{p,\infty}$), $\rho(A)=6$, automorphisms in $GL_2(\mathcal O)$ with small Salem/Pisot dynamical degrees.

**3. Construction attempt and collapse.** Any ECDLP use would act on $(P,Q)\in E(\mathbb F_p)^2$ by $\alpha=\begin{pmatrix}a&b\\c&d\end{pmatrix}\in GL_2(\mathrm{End}_{\mathbb F_p}(E))$, $(P,Q)\mapsto(aP+bQ,cP+dQ)$ (coordinates of $Q$ enter through the point operations). Lemma: for ordinary $E/\mathbb F_p$ with $\#E(\mathbb F_p)=n$ prime, every $\mathbb F_p$-rational endomorphism acts on $E(\mathbb F_p)\cong\mathbb Z/n$ as a scalar (a group endomorphism of $\mathbb Z/n$ is multiplication by an integer); hence $GL_2(\mathrm{End}E)$ acts through $GL_2(\mathbb Z/n)$ and $k\mapsto(c+dk)/(a+bk)$ — the trivial Möbius self-reducibility of ECDLP. The dynamical degree (growth on $NS$, an $\overline{\mathbb F}_p$-invariant) is invisible on $\mathbb F_p$-points, where $\alpha$ has finite order dividing $|GL_2(\mathbb Z/n)|$. The supersingular case, where the automorphism group is large, has embedding degree $\le2$: ECDLP there reduces to DLP in $\mathbb F_{p^2}^\times$ (MOV 1993), subexponential — not the hard regime. Verification $kP\stackrel?=Q$.

**4. Hypothesis / null.** H1: automorphism dynamics of $E^2$ (or of an HK manifold built from $E$) give a non-scalar action on the DLP pair. H0: all $\mathbb F_p$-rational endomorphisms act by scalars on $E(\mathbb F_p)[n]$; H0 is a two-line theorem.

**5. Charged cost.** Zero usable stages; any walk built from $GL_2(\mathbb Z/n)$ moves is a (possibly worse-mixing) rho variant: $\ge1.25\sqrt n$ group ops.

**6. Scope-confirming experiment (Rust, minutes).** $p\equiv1\pmod3$, $p\approx10^4$, $E:y^2=x^3+b$ with prime $n$; apply $\zeta_3:(x,y)\mapsto(\omega x,y)$ to $10^3$ random points and verify $\zeta_3(R)=\lambda R$ for the fixed $\lambda\in\mathbb Z/n$ with $\lambda^2+\lambda+1\equiv0$ (gate 100%; control: random scalar fails). Literature: MOV 1993 for supersingular reduction. Kill criterion for the no-go: a non-scalar action (impossible). Certificate: seeds + $\lambda$.

**7. Lean 4.** Feasible now: `∀ f : ZMod n →+ ZMod n, ∃ c, ∀ x, f x = c * x` (Mathlib: additive homs out of `ZMod n` are determined by the image of 1). Hardest missing (not needed): "ordinary $E/\mathbb F_p$ has commutative endomorphism ring".

**8. Dedup.** Belongs to the existing **isogeny/endomorphism lead**; adds the explicit scalar-action obstruction. Label: **isogeny lead — dead (scalar action; MOV for supersingular)**.

---

## Card 27 — 2612.24342 — *The motivic Hurewicz map and mixed Milnor symbols* (Du)

**1. Status: NO-GO** ($\mathbb A^1$-rigidity of $E$; symbol discrepancies vanish over finite fields).

**2. Ingredient and boundary.** Degree-one motivic Hurewicz map is epi for pointed $\mathbb A^1$-connected spaces over a perfect field (includes $\mathbb F_p$); strongly = very strongly $\mathbb A^1$-invariant; the category of such sheaves is semi-abelian; kernel = internal commutator; discrepancies $\mathbb Z/n$ realized by torus quotients over number fields containing $\mu_{2n}$, detected by mixed Milnor symbols, vanishing over completions.

**3. Construction attempt and collapse.** (i) $E$ is $\mathbb A^1$-rigid (every $\mathbb A^1_k\to E$ is constant; abelian varieties and curves of genus $\ge1$ are $\mathbb A^1$-rigid in the sense of Morel–Voevodsky): $\pi_0^{\mathbb A^1}(E)=E$ as a sheaf and all higher $\mathbb A^1$-homotopy sheaves vanish; $E$ is not $\mathbb A^1$-connected, so the Hurewicz theorem does not apply, and any motivic invariant of $E$ is the representable sheaf itself — computing with it *is* computing with $E$'s points. (ii) The paper's discrepancy groups are built from Milnor symbols $\{a,b\}$ in $K^M_2(k)/n$; over $\mathbb F_p$, $K^M_2(\mathbb F_p)=0$ (Steinberg/Milnor), so every discrepancy vanishes; the number-field phenomenon has no finite-field shadow. (iii) Symbol-type invariants mixing $E$ and $\mathbb G_m$ (Somekawa $K(k;E,\mathbb G_m)$, $K(k;E,E)$) vanish over finite fields (Kahn 1992; Raskind–Spiess 2000) [pcc:unverified exact scope]. No channel for $Q$ beyond its coordinates as a point of a rigid sheaf.

**4. Hypothesis / null.** H1: a motivic/$\mathbb A^1$ invariant is nontrivial on $E/\mathbb F_p$ and sensitive to $\log_PQ$. H0: $\mathbb A^1$-rigidity plus $K^M_{\ge2}(\mathbb F_p)=0$ make all such invariants either trivial or equal to $E$ itself. Missing bridge: an $\mathbb A^1$-invariant non-trivial on rigid schemes — contradictory by definition of rigidity.

**5. Charged cost.** No stage; rho $1.25\sqrt n$ unchallenged.

**6. Scope-confirming check (literature only).** Morel–Voevodsky (1999) / Morel (2012) for rigidity; Milnor's $K_2(\mathbb F_q)=0$. No experiment adds information.

**7. Lean 4.** Feasible but heavy and pointless for ECDLP: "$K_2$ of a finite field vanishes" (Mathlib lacks Milnor K-theory). Hardest missing: $\mathbb A^1$-rigidity (needs genus theory).

**8. Dedup.** Distinct; label **motivic/A¹ family — dead (rigidity)**.

---

## Coverage table

| # | arXiv ID | Title (short) | Status | Dedup label | Obstruction (one line) |
|---|---|---|---|---|---|
| 19 | 2612.26965 | Supports for moduli of genus-1 curves | NO-GO | moduli-cohomology family (new, dead) | supports are boundary strata; DLP loci $L_k$ interior; traces give only $\#E$ |
| 20 | 2612.26971 | Global Ext over NC projective schemes | NO-GO | NC coordinate-ring representation (new, dead) | $\pi M_Q(j)\cong\pi M_{Q\mp jP}$: Ext-oracle = scalar multiplication |
| 21 | 2612.27037 | Swung surfaces rationality | NO-GO | rational coordinate change (new, dead) | parametrization is $y=z/t$; Lüroth obstruction |
| 22 | 2612.27055 | Ribbons/integrability | NO-GO | Xedni-adjacent relation lattice (dead) | integrability ⇔ Cayley–Bacharach rank test of size $\Theta(k^2)$; $S$-unit equivalence |
| 23 | 2612.27100 | dP2 unirationality | NO-GO | higher-genus/cover lead (known dead end) | same-field covers cost $\ge p^{2-2/g}$; no Weil restriction over $\mathbb F_p$ |
| 24 | 2612.27120 | Real rational surface automorphisms | NO-GO | Weyl-group/period lead (new, dead) | realizability ⇔ linear congruences in $k$; oracle not independent of group law |
| 25 | 2612.27129 | Mirrors of $q$-Painlevé surfaces | NO-GO | multiplicative-period/Tate (new, dead) | periods in $\mathbb G_m$; boundary curve in Tate regime; no convergence in $\mathbb F_p$ |
| 26 | 2612.27159 | Minimal dynamical degrees (HK, supersingular) | NO-GO | isogeny/endomorphism lead (dead) | endomorphisms act as scalars on $E(\mathbb F_p)$; supersingular ⇒ MOV |
| 27 | 2612.24342 | Motivic Hurewicz / Milnor symbols | NO-GO | motivic/A¹ family (new, dead) | $E$ is $\mathbb A^1$-rigid; $K^M_2(\mathbb F_p)=0$ |

Every assigned ID (19–27) appears exactly once; none merged, skipped, reordered, or replaced.

## Ranking by expected information gained per unit cost

All nulls are near-certain, so "information" here means *breadth of lead-families definitively closed per CPU-hour*, with Lean-formalizable obstructions ranked higher.

1. **#26** — two-line Lean lemma (`ZMod n` endomorphisms are scalars) + minutes of toy computation; closes every "automorphism/endomorphism dynamics on $E^g$" variant at once. [pcc:unverified]
2. **#20** — 1 CPU-hour Rust experiment with an exact, falsifiable prediction (Hom nonvanishing ⇔ $Q=\pm jP$; cost linear in $j$); closes the noncommutative-coordinate-ring family.
3. **#22** — 1 CPU-hour; establishes the $\Theta(d^{2\omega})$ scaling and the $S$-unit equivalence empirically; shared obstruction also covers #24.
4. **#24** — 1 CPU-hour; verifies the Coble identity $\phi'=\phi\circ s_\alpha$ and the congruence reformulation; closes Weyl-group/period variants (including possible future "Artin-group walk" proposals).
5. **#21** — minutes; op-count parity; closes "rational surface containing $E$" variants.
6. **#19** — minutes; confirms $P$-independence of fibre data; low information (obstruction is structural).
7. **#23** — literature check + optional symbolic genus computation; information mostly already in the literature.
8. **#25** — the only check with nontrivial cost (scattering-diagram truncation) and essentially no ECDLP information.
9. **#27** — pure literature; zero ECDLP information.

No card merits a PROPOSE/CONDITIONAL budget; the recommended action is to record the nine obstructions in the lead atlas so that future entries reducing to "oracle = group law" (cards 20, 22, 24), "wrong group" (25, 26), "same-field cover" (23), or "pointwise-invisible global invariant" (19) can be triaged by reference.

## Primary sources checked (from memory; nothing browsed; no post-cutoff results used)

* Supplied Atom metadata/abstracts for 2612.26965, 2612.26971, 2612.27037, 2612.27055, 2612.27100, 2612.27120, 2612.27129, 2612.27159, 2612.24342 (sole source for the papers' contents).
* Beilinson–Bernstein–Deligne(–Gabber), *Faisceaux pervers* (1982); M. Saito, mixed Hodge modules (1990) — decomposition-theorem formalism (Card 19).
* Artin–Zhang, *Noncommutative projective schemes* (1994); Artin–Tate–Van den Bergh (1990); Artin–Van den Bergh, twisted homogeneous coordinate rings (1990) — Card 20.
* Looijenga, *Rational surfaces with an anticanonical cycle* (1981); Harbourne, *Anticanonical rational surfaces* (1997); McMullen, *Dynamics on blowups of the projective plane* (2007); Diller, *Cremona transformations, surface automorphisms, and plane cubics* (2011); Gross–Hacking–Keel, *Mirror symmetry for log Calabi–Yau surfaces I* (2015); Sakai (2001) — Cards 22, 24, 25.
* Salgado–Testa–Várilly-Alvarado (2014); Festi–van Luijk (2016); Manin, *Cubic Forms* — Card 23.
* Gaudry–Thériault–Thomé–Diem (2007); Diem (2006, 2011); Semaev (2004); Hess (2002, function-field $S$-units) — IC baselines, Cards 22–23.
* Shoup (1997) generic lower bound; Pollard (1978); van Oorschot–Wiener (1999) — baselines.
* Silverman, *Xedni calculus* (2000); Jao–Jacobson–Silverman–Venkatesan (2000) — dedup for Cards 22/24.
* Menezes–Okamoto–Vanstone (1993) — Card 26; Morel–Voevodsky (1999), Morel (2012), Milnor (1971) $K_2(\mathbb F_q)=0$; Kahn (1992), Raskind–Spiess (2000) [exact statements pcc:unverified] — Card 27.
