# Prime-field ECDLP idea-assessment cards — assigned entries 28–36 (arXiv 2612.25290 … 2612.25990)

**Scope note (non-negotiable coverage).** The message supplied exactly nine entries (numbered 28–36). This report contains exactly one card for each of those nine, in the supplied order, with exact IDs. No other entries were transmitted to me, so none are assessed; if the remaining entries of the 71-entry set were intended for this batch, they were not received and I have not invented them. All assessments use only the supplied abstracts plus prior literature known to me; I have not browsed, and I make no claims about the papers' internal content beyond their abstracts. All proposals and unexecuted predictions are tagged [pcc:unverified].

---

## Common conventions and baselines (referenced by every card)

- **Instance.** $E: y^2 = x^3 + Ax + B$ over $\mathbb F_p$, $p>3$ prime, $n = \#E(\mathbb F_p)$ prime, $P$ a generator, $Q = kP$, $k \in \mathbb Z/n$ unknown. In every card, $Q$ may enter only through $(x_Q, y_Q)\in\mathbb F_p^2$.
- **Verification / replay certificate $V(k)$.** Double-and-add $kP$ (≈ $1.5\log_2 n$ group operations, ≈ 8–12 $\mathbb F_p$-multiplications each in Jacobian coordinates, one final inversion) and compare with $(x_Q,y_Q)$. Certificate tuple: $(p,A,B,x_P,y_P,x_Q,y_Q,k,\text{seed})$. This is method-independent and is the "verification" line of every cost model below.
- **Rho baseline (same target).** Pollard rho with negation map and distinguished points: expected ≈ $\sqrt{\pi n/4}\approx 0.886\sqrt n$ group additions; affine additions with batched inversion ≈ 9–10 $\mathbb F_p$-mults each; memory $O(1)$ plus a small DP table. Public toy calibration instance: Certicom ECCp-79 ($n\approx 2^{79}$): ≈ $2^{39.3}$ additions.
- **Best relevant IC baseline over prime fields.** Petit–Kosters–Messeng (PKM, PKC 2016): factor base $F=\{R : x(R)<p^{1/m}\}$, Semaev summation polynomials $S_{m+1}$, Gröbner-basis decomposition. End-to-end cost is exponential with exponent $\ge 1/2$ before Gröbner overheads; no prime-field index calculus with end-to-end cost below rho exists in the literature. Subexponential results (Gaudry 2009, Diem 2011) require extension fields $\mathbb F_{q^m}$, $m>1$, unavailable here.
- **Generic-group fact used repeatedly.** Any method beating $\Omega(\sqrt n)$ (Shoup 1997) must exploit the coordinate representation. The only known non-generic homomorphisms out of $E(\mathbb F_p)$ are the Weil/Tate pairings into $\mathbb F_{p^e}^*$ (useful only for small embedding degree $e$) and the formal-group/$p$-adic logarithm for anomalous curves $n=p$ (Smart 1999; Satoh–Araki; Semaev).

---

## Card 28 — arXiv:2612.25290 — *Refined Vafa-Witten invariants from the $U$-plane*

**1. Status:** `NO-GO (the U-plane integral depends only on moduli $(u,\tau,m)$ and on $X$; no point of a fiber enters; all evaluations are complex-analytic/mock-modular)`.

**2. Ingredient and prior-art boundary.** (a) The Seiberg–Witten geometry of 4d $\mathcal N=2^*$ $\mathfrak{su}(2)$: an elliptic fibration $E_u$ over the $u$-plane with modulus determined by $(u,\tau_{UV},m)$ (Seiberg–Witten 1994; closed forms via modular functions), here obtained from the elliptic Ruijsenaars–Schneider system through a double-cover relation to the 5d theory. (b) The $U$-plane integral (Moore–Witten 1997) reducing, for rational surfaces, to a single residue. (c) Blowup-formula couplings in closed form (classically a Weierstrass $\sigma$-function of $E_u$ in a *formal* variable; Fintushel–Stern 1996). (d) Mock modular forms with non-holomorphic completions. Boundary: (b)–(d) are characteristic-zero/complex-analytic (τ in the upper half-plane, holomorphic anomaly); (a) has an algebraic shadow mod $p$ (the family $E_u/\mathbb A^1_{\mathbb F_p}$), but the only mod-$p$ content is point counts / Hasse invariants / $j(u)$, none of which depends on a rational point.

**3. Construction attempted and missing bridge.** $Q$ would have to enter through $(x_Q,y_Q)$ of a *fiber* $E_{u_0}=E$. Every quantity in the abstract is a function of the base of the fibration or of $X$. The one place fiber points appear in Donaldson-type theory is the blowup function $\sigma(t)$, whose Taylor coefficients give the division polynomials $\psi_k(u)$ as polynomials in the modulus; evaluating at an elliptic argument $z$ with $\wp(z)=x_Q$ would require the elliptic logarithm of $Q$, which has no $\mathbb F_p$ analogue unless $n=p$ (formal-group log; Smart 1999). The isogeny-flavoured ingredient (4d/5d double cover) read over $\mathbb F_p$ is an ordinary degree-2 cover/isogeny and inherits the isogeny lead's known obstruction (group order is an isogeny invariant). The RS spectral curve is a cover $C\to E$ of genus $g\ge 2$; transferring the DLP to $\mathrm{Jac}(C)(\mathbb F_p)$ costs $\tilde O(p^{2-2/g})>\sqrt p$ (higher-genus lead, already closed). **Missing bridge:** a theorem producing an $\mathbb F_p$-valued "residue" $R(\cdot)$ on $E(\mathbb F_p)$ with $R(kP)=k\,R(P)$ from the $U$-plane evaluation — i.e. a new homomorphism out of $E(\mathbb F_p)$, which would have to be one of the known ones (pairing/formal log) or contradict the generic-group bound for ordinary curves.

**4. Hypothesis / null.** Hypothesis (not proposed): some $U$-plane/blowup quantity is point-dependent and homomorphic. Null: all such quantities are modulus-only. The null is the published state of affairs; nothing new is proposed.

**5. Charged cost model.** No chargeable pipeline exists. Nearest executable surrogate — summing a point-dependent function over $u\in\mathbb F_p$ to mimic a "$u$-plane integral" — costs $\ge p$ $\mathbb F_p$-operations plus $p$ square roots, versus rho's $0.886\sqrt n$ additions; verification $V(k)$ unchanged; no descent step exists.

**6. Smallest check confirming the no-go scope.** Desk check (no compute): confirm in Moore–Witten 1997 / Fintushel–Stern 1996 that the blowup-function argument is a formal variable and that the $u$-plane measure is built from modular forms of $\tau(u)$ only. Optional Rust sanity (minutes, 1 core, $p\approx 2^{20}$): tabulate $j(u)$, Hasse invariant and $\#E_u(\mathbb F_p)$ over $u\in\mathbb F_p$ and confirm they are independent of any chosen points; kill criterion is vacuous (the check is definitional).

**7. Lean 4 obligations.** None toward an attack. To pin the no-go: "the Weierstrass division-polynomial recursion is a polynomial identity in the curve coefficients" — a division-polynomial family exists in Mathlib (`WeierstrassCurve` Ψ-polynomials) [pcc:unverified as to exact names]; hardest missing lemma for any positive use would be an $\mathbb F_p$ elliptic logarithm, which does not exist for $n\ne p$.

**8. Dedup label.** Distinct from PKM/Xedni/Coppersmith/digit/PDP; touches **isogeny** (double cover) and **higher-genus** (RS spectral cover) leads only by inheriting their closed obstructions.

---

## Card 29 — arXiv:2612.25324 — *Gauge theory meets Klyachko's filtrations: higher rank Donaldson invariants as JK-residues*

**1. Status:** `NO-GO (requires a torus action with isolated fixed points indexed by group data; $E$ admits no nontrivial $\mathbb G_m$-action over any field, and pushforward to the toric $x$-line erases all point information)`.

**2. Ingredient and prior-art boundary.** Klyachko's theorem (1990): $T$-equivariant vector bundles on a smooth toric variety $X_\Sigma$ ↔ vector spaces $V$ with filtrations $E^\rho(i)$, $\rho\in\Sigma(1)$, satisfying cone-compatibility; bifiltrations for point-like instanton compactification; stability via moment map; Jeffrey–Kirwan localisation yielding iterated residues of Nekrasov partition functions indexed by flags. Boundary: Klyachko's classification is characteristic-free algebra; JK localisation and Nekrasov functions are complex/equivariant-cohomological (formal $\varepsilon_1,\varepsilon_2$), with no finite-field content.

**3. Construction attempted and missing bridge.** Two attempts, both dead: (i) *Direct:* a localisation formula needs a torus acting on a moduli space attached to $E$ with fixed points indexed by $E(\mathbb F_p)$ (or by relations). But every morphism $\mathbb G_m\to E$ is constant (extend $\mathbb G_m\subset\mathbb P^1\to E$ by properness; a nonconstant $\mathbb P^1\to E$ violates Riemann–Hurwitz $-2\ge 0$, or Lüroth: $k(E)\hookrightarrow k(t)$ would make $E$ rational). Hence $\mathbb G_m$ acts trivially on $E$, so fixed-point formalism indexed by points does not exist. (ii) *Via the toric $x$-line:* $\pi:E\to\mathbb P^1$, $\pi_*\mathcal O_E = \mathcal O\oplus\mathcal O(-2)$. For $L=\mathcal O_E(Q-O)$: $\deg\pi_*L=\deg L-2=-2$, $h^0=0$ for $Q\ne O$, forcing $\pi_*L\cong\mathcal O(-1)^{\oplus 2}$ for every $Q\ne O$, and $\mathcal O\oplus\mathcal O(-2)$ for $Q=O$. So the Klyachko data of any equivariant structure on $\pi_*\mathcal O_E(Q-O)$ is constant in $Q$: it distinguishes $Q=O$ from $Q\ne O$ and nothing else. **Missing bridge:** a $T$-equivariant moduli problem on a toric variety whose fixed points are in bijection with $E(\mathbb F_p)$ compatibly with the group law — excluded by (i).

**4. Hypothesis / null.** Hypothesis (not proposed): an equivariant/Klyachko invariant of a sheaf built from $(P,Q)$ varies with $k$. Null: it is a function of degrees only (the splitting-type computation above). The null is a theorem.

**5. Charged cost model.** No chargeable pipeline. The surrogate "compute $\pi_*\mathcal O_E(Q-O)$ for the target" is $O(1)$ Riemann–Roch bookkeeping and returns no information; rho baseline unaffected.

**6. Smallest check confirming the no-go scope.** Desk check of the splitting-type computation (above) and of Klyachko's hypotheses (smooth toric variety with $T$-action). No compute needed; a Rust toy ($p\approx 2^{16}$) computing $h^0(E,\mathcal O(Q-O)\otimes\pi^*\mathcal O(a))$ for all $Q$ via Riemann–Roch would merely reproduce $a\mapsto\max(0,2a)$ independent of $Q\neq O$.

**7. Lean 4 obligations.** Lemma "every morphism $\mathbb G_m\to E$ is constant". Hardest missing lemma: genus is a birational invariant and $g(E)=1$ (Mathlib has no curve genus / Riemann–Hurwitz; a Lüroth route may be available [pcc:unverified]). Low priority.

**8. Dedup label.** Distinct; the $x$-line pushforward is a degenerate instance of the **higher-genus/cover (Weil-descent)** lead and inherits its obstruction.

---

## Card 30 — arXiv:2612.25340 — *Revisiting supersymmetric localization for refined Vafa–Witten invariants*

**1. Status:** `NO-GO (the only transferable shape — "recover discrete fixed-point data from residues" — becomes, over $\mathbb F_p$, a closed-form interpolation of $k$ from coordinates, which is excluded by interpolation-degree lower bounds)`.

**2. Ingredient and prior-art boundary.** JK-residue prescription for $U(2)$ and $U(3)$ $\mathcal N=1^*$ on toric surfaces, including a mass-dependent pole for even $c_1$ (and pole intersections for $c_1\equiv 0\bmod 3$); a Zamolodchikov-type recursion for the 5d $U(3)$ instanton partition function; reconstruction of torus-fixed points of sheaf moduli (including a non-isolated family on $\mathbb F_1$) from residues. Boundary: complex contour integrals, formal $\Omega$-background parameters, recursion in gauge parameters; no finite-field object.

**3. Construction attempted and missing bridge.** The transferable *shape* is "discrete data from analytic residues". Its only $\mathbb F_p$ incarnation is a formula $k = f(x_Q,y_Q)$ with $f$ a (rational) function over $\mathbb F_p$. Such $f$ exists trivially (Lagrange interpolation on $n$ points) but Lange–Winterhof (COCOON 2002) and Kiltz–Winterhof (2006) prove that any polynomial agreeing with $kP\mapsto k$ on a large subset of $\langle P\rangle$ has degree and sparsity $\gg$ linear in the subset size (statements from memory; exact constants [pcc:unverified]). Hence any "residue formula" for $k$ has exponential description size; evaluating it costs $\ge\sqrt n$ by Shoup unless it secretly uses a pairing/formal log. The Zamolodchikov recursion is a recursion in a counting parameter, not in the group index; the fixed-point reconstruction is over $\mathbb C$. **Missing bridge:** a low-degree or low-weight closed form for $k$ on a positive fraction of $\langle P\rangle$ — contradicting the published lower bounds.

**4. Hypothesis / null.** Hypothesis (not proposed): a residue/recursion yields $k$ with polylog($n$) evaluation cost. Null: Lange–Winterhof/Kiltz–Winterhof bounds (published) and Shoup. Nothing new proposed.

**5. Charged cost model.** No pipeline; any interpolation-based surrogate has setup $\Theta(n)$ (table of $(x(jP),j)$) and online $\Theta(n)$-size evaluation, dominating rho's $0.886\sqrt n$; verification $V(k)$ unchanged.

**6. Smallest check confirming scope.** Literature check of the interpolation lower bounds (Lange–Winterhof 2002; Kiltz–Winterhof 2006). Optional Rust toy ($p\approx 2^{10}$): compute the interpolation polynomial of $x(jP)\mapsto j$ on $j\in[1,(n-1)/2]$ and report degree/weight ≈ $n/2$ (confirms the bound's regime; seconds).

**7. Lean 4 obligations.** Formalising a Lange–Winterhof-type bound: from $f(x((j+1)P))-f(x(jP))=1$ on many $j$ and the addition formula, derive a bounded-degree rational identity with too many roots. Needs polynomial root-counting (in Mathlib) and the explicit addition law (in Mathlib). Hardest missing lemma: the degree bookkeeping of the composed rational function $x(jP)\mapsto x((j+1)P)$ (a degree-4 correspondence) — feasible but tedious; low payoff.

**8. Dedup label.** Distinct; a lower-bound confirmation adjacent to **PDP** (closed-form decomposition) rather than an advance.

---

## Card 31 — arXiv:2612.25347 — *Decidability of the Skolem Problem from Vojta's Conjecture*

**1. Status:** `NO-GO as an attack (characteristic-zero height machinery; mod $p$ every linear recurrence is degenerate and its zero set is the DLP itself). Yields a rigorous lower-bound card: a height-barrier lemma for lift-and-verify (Xedni-type, $r=2$) methods [pcc:unverified].`

**2. Ingredient and prior-art boundary.** The abstract's structure: after a finite prefix, split indices into residue classes; identically vanishing classes give arithmetic progressions; on the others an *effective Vojta inequality* bounds the index of the last zero, so the zero set (finite part ∪ progressions) is computable; a Lean adaptation is given. Boundary: (i) conditional on Vojta's conjecture (per the title; the abstract's "we prove" must be read with that hypothesis); (ii) Skolem–Mahler–Lech finiteness is characteristic-zero only (Lech's example $(1+t)^n-1-t^n$ over $\mathbb F_p(t)$ vanishes at all $n=p^j$); (iii) the engine is heights. [pcc:unverified]

**3. Mod-$p$ reading and the barrier lemma.** *Multiplicative DLP as Skolem mod $p$:* $u_n=a^n-b$ satisfies $u_{n+1}-(a+1)u_n+au_{n-1}=0$; over $\mathbb F_p$ all root ratios are roots of unity, every residue class mod $\mathrm{ord}(a)$ is either identically zero or zero-free, so the "finite part" is empty and the "progression" $\{k+j\,\mathrm{ord}(a)\}$ *is* the answer — the char-0 separation mechanism has nothing to separate. *Elliptic case:* the analogous sequence is the elliptic divisibility sequence $\psi_n(P)$ (nonlinear), and EDS problems are equivalent to ECDLP (Lauter–Stange 2008; Shipsey 2000 solves only the anomalous period-$p$ case). *Lifting (Xedni direction):* if one lifts to $\tilde E/\mathbb Q$ with $\tilde P\mapsto P$, $\tilde Q\mapsto Q$ and finds $a\tilde Q+b\tilde P=0$, then $k\equiv -b a^{-1}\pmod n$. [pcc:unverified]

**Barrier Lemma (proposed, [pcc:unverified]).** Let $\tilde E/\mathbb Q$ have good reduction at $p>16$, $\tilde P,\tilde Q\in\tilde E(\mathbb Q)$ non-torsion with naive $x$-heights $\le H$, $\hat h$ the Néron–Tate height ($\hat h(mR)=m^2\hat h(R)$) with $|\hat h-\tfrac12 h_x|\le C(\tilde E)$ (Silverman 1990, explicit), and $\lambda=\lambda(\tilde E)>0$ a lower bound for $\hat h$ on non-torsion points (Hindry–Silverman 1988: $\lambda\ge c_0\,\sigma^{-8}\log|\Delta_{\min}|$ with $\sigma$ the Szpiro ratio, constant form from memory). If $a\tilde Q+b\tilde P=0$ with $(a,b)\ne(0,0)$, then $\langle\tilde P,\tilde Q\rangle$ mod torsion is cyclic, $\tilde P=r\tilde R+T_1$, $\tilde Q=q\tilde R+T_2$ with $|T_i|\le 16$ (Mazur), so $r^2\lambda\le\hat h(\tilde P)\le H/2+C$, same for $q$; torsion reduces to $O$ since $n>16$ is prime; hence $k\equiv q r^{-1}\pmod n$ with $|q|,|r|\le B:=\sqrt{(H/2+C)/\lambda}$. **Consequence:** the set of discrete logs reachable by any lift-and-verify procedure using lifts of height $\le H$ has size $\le(2B+1)^2$; for coordinate-size lifts ($H=O(\log p)$, coefficients $p^{O(1)}$, $|\Delta_{\min}|\ge 2$) this is $O(\sigma^8\log p)$, i.e. a uniformly random $k$ is reachable with probability $\le O(\sigma^8\log p)/n$. Producing a reachable lift for a given $k$ requires a lift of height $\approx k^2\lambda$ — i.e. already encoding $k$. This is the deterministic, height-ratio form of the Jao–Silverman–Venkatesan (2000) probabilistic Xedni analysis; the delta to prior art is the explicit reachable-set bound and its formalisability.

**4. Hypothesis / null.** Hypothesis (barrier, new formulation): reachable set $\le(2B+1)^2$ as stated. Competing null: lifts of small height can be dependent with large $q,r$ — excluded by quadraticity of $\hat h$. Attack hypothesis (not proposed): effective Vojta helps mod $p$ — null (degeneracy) holds.

**5. Charged cost model.** Attack: none. Barrier verification: setup = one lifted curve, big-rational multiplication chain $m\tilde P$ for $m\le 60$ (num-bigint; heights grow to ~$10^4$ digits — seconds); online nil; memory MBs; verification $V(k)$ unchanged. Comparison: rho $0.886\sqrt n$ untouched; the lemma says the Xedni $r=2$ family cannot even reach $1/\mathrm{poly}$ of the targets.

**6. Smallest discriminating experiment (Rust-first).** Public toy: $p=10007$ or $p\approx 2^{20}$, random $E$, $P$, planted $k$. Lift $\tilde E$ with small coefficients, $\tilde P$ by coordinates. (a) Confirm $h_x(m\tilde P)\approx 2m^2\hat h(\tilde P)\pm 2C$ for $m\le 60$ (quadratic growth; compare against $C$ from Silverman's explicit bound). (b) Planted control: set $\tilde Q:=k\tilde P$ with $k=30$ and check $h_x(\tilde Q)$ exceeds any coordinate-size lift height by the predicted factor. (c) Random control: 1000 random coordinate lifts $\tilde Q$ of $Q$ (vary $y$-lift and curve coefficients); search $|a|,|b|\le 50$ for $a\tilde Q+b\tilde P=0$; expect zero hits unless $k\equiv -b/a$ with small $a,b$ (plant one such $k$ as positive control). Support gate: (a),(b) within predicted constants. Kill criterion (for the lemma): any dependence found with $|q|,|r|>B$ (would indicate an error in the height bookkeeping). Cap: 10 min, 1 core. Certificate: lifted curve, points, heights, $(a,b)$ found.

**7. Lean 4 obligations.** L1 existence/quadraticity of $\hat h$ (absent from Mathlib); L2 $|\hat h-\tfrac12h_x|\le C$; L3 torsion injectivity under reduction for $p>16$ (or Mazur — deep; replaceable by Nagell–Lutz-style injectivity); L4 an effective positive lower bound $\lambda$ (Hindry–Silverman — deep; per-instance certificate via explicit computation is an alternative). Hardest: L1/L4. The paper's own Lean adaptation is of the char-0 Skolem argument and does not help here.

**8. Dedup label.** **Xedni lead — advances it negatively** (sharpens the obstruction into an explicit reachable-set bound); distinct from PKM/PDP/Coppersmith/digit/isogeny/higher-genus.

---

## Card 32 — arXiv:2612.25415 — *Endomorphism towers of graded powers, syzygies and points in projective space*

**1. Status:** `NO-GO (Cayley–Bacharach / Hilbert-function failure for $3d$ points on a plane cubic is exactly the statement that they sum to $O$; the reformulation leaves the relation-search exponent unchanged)`.

**2. Ingredient and prior-art boundary.** For a reduced point set $\Gamma\subset\mathbb P^N$, $R=k[x_0..x_N]/I_\Gamma$ is a 1-dimensional standard graded CM algebra; the chain $A_n=\underline{\mathrm{End}}_R(\mathfrak m^n)_0$ links the canonical module $\omega_R$, Betti numbers, decomposition of $\mathfrak m^n$, Hilbert functions of points, the Levinson–Ullery covering-dimension conjecture, and Cayley–Bacharach (Eisenbud–Green–Harris 1996; Fouli–Polini–Ulrich). Boundary: commutative algebra over a field; most statements are characteristic-free, though "general linear forms" arguments may need $|k|$ large — fine for $k=\mathbb F_p$ with $p$ large [pcc:unverified for the paper's new bounds].

**3. Construction and obstruction.** Take $\Gamma\subset E(\mathbb F_p)\subset\mathbb P^2$, $|\Gamma|=3d$ (with multiplicity). **Lemma (classical).** $\sum_{R\in\Gamma}R=O$ in $E(\mathbb F_p)$ ⇔ $\Gamma=E\cdot C$ for a plane curve $C\not\supset E$ of degree $d$ ⇔ $h_\Gamma(d)=3d-1$ (fails to impose independent conditions on $|\mathcal O_{\mathbb P^2}(d)|$) ⇔ $\Gamma$ satisfies CB($d$). Proof: $\Gamma\sim 3dO$ iff $\Gamma$ is the divisor of a section of $\mathcal O_E(dH)$, and $H^0(\mathbb P^2,\mathcal O(d))\to H^0(E,\mathcal O_E(d))$ is surjective since $H^1(\mathcal O_{\mathbb P^2}(d-3))=0$. So the Hilbert-function/CB apparatus *is* the relation detector of a factor-base method: a weight-$3d$ relation among $F=\{R: x(R)<p^\alpha\}$ is a degree-$d$ curve with $E\cdot C\subset F\cup\{-R_{\text{target}}\}$. Executed literally: pick $3d-r$ points of $F$, solve for the residual $r$ points ($O(d^2)$ $\mathbb F_p$-ops), test membership. The residual point(s) are equidistributed (provable for $x$-interval factor bases via Kohel–Shparlinski-type character sums over $E(\mathbb F_p)$), so success probability is $p^{-r(1-\alpha)}$; total work to collect $|F|=p^\alpha$ relations is $\ge p^{\alpha}\cdot p^{r(1-\alpha)}\ge p$ at $r=1$, versus rho's $p^{1/2}$. Solving for all $r$ residual points simultaneously is the summation-polynomial route (PDP/PKM) with its Gröbner costs. The endomorphism tower $A_n$ and the Levinson–Ullery bounds constrain dimensions of linear systems, not the probability that a residual lands in $F$. **Missing bridge:** an enumeration of "$F$-smooth" divisors in $|\mathcal O_E(d)|\cong\mathbb P^{3d-1}$ sublinear in the number of trials — a sieve over the linear system would need local factors at points of $F$, which is equivalent to solving the PDP.

**4. Hypothesis / null.** Hypothesis (not proposed): CB/Hilbert-function structure biases residuals toward $F$. Null: residual is uniform on $E(\mathbb F_p)$ (equidistribution; published Weil-type bounds). Null stands.

**5. Charged cost model (if executed).** Setup: enumerate $F$: $p^\alpha$ Legendre tests + square roots ≈ $p^\alpha\cdot O(\log p)$ mults; memory $p^\alpha$ points. Online: $\ge p$ trials × $O(1)$ ops (lines/conics) → $\ge p$ $\mathbb F_p$-ops; failed trials dominate ($1-p^{\alpha-1}$ fraction). Linear algebra: sparse $p^\alpha\times p^\alpha$ over $\mathbb Z/n$: $O(p^{2\alpha})$. Target descent: include $Q$ among chosen points, same per-trial cost. Verification $V(k)$. End-to-end $\ge p$ versus rho $0.886\sqrt n$ — strictly worse for all $\alpha,d$.

**6. Smallest experiment confirming scope (Rust-first).** $p\approx 2^{30}$, $|F|=2^{10}$ ($\alpha=1/3$), $2^{20}$ trials of lines through random pairs of $F$ and conics through random 5-tuples; record residual-in-$F$ frequency against null $|F|/p=2^{-20}$. Planted control: generate relations by choosing a conic and intersecting (validates residual computation). Support gate: frequency within $3\sigma$ of null → no-go confirmed. Kill criterion (for a hidden-structure claim): $>3\sigma$ excess. Cap: minutes, 1 core. Certificate: seed, trial log, relation list re-verifiable by group arithmetic.

**7. Lean 4 obligations.** The Lemma for $d=1$ is essentially Mathlib's definition of addition (three collinear points sum to $O$). For general $d$: Mathlib's class-group proof of the group law (`WeierstrassCurve.Affine.CoordinateRing`, `toClass`) suggests a route — the ideal $(f)$ of a degree-$d$ form factors into point ideals, so $\sum\Gamma$ equals the class of a principal ideal — but needs Dedekind factorisation in the coordinate ring and the correspondence point↔prime ideal in full. Hardest missing lemma: surjectivity $H^0(\mathbb P^2,\mathcal O(d))\to H^0(E,\mathcal O_E(d))$ (no Riemann–Roch/cohomology for curves in Mathlib).

**8. Dedup label.** **PDP (duplicate framing)**; degree-$d$ curve relations are summation-polynomial relations of arity $3d$ in the PKM/PDP lead; no exponent change.

---

## Card 33 — arXiv:2612.25572 — *On the spin number of configurations of vanishing cycles*

**1. Status:** `NO-GO (complex-only invariant: spin number via the Steenbrink spectrum of a weighted-homogeneous singularity depends only on weights; no point of any elliptic curve enters)`.

**2. Ingredient and prior-art boundary.** Spin number: a lattice-theoretic invariant of configurations of $(-2)$-spheres in smooth 4-manifolds (defined in arXiv:2511.00601, related to Seiberg–Witten theory); here computed for configurations of vanishing cycles of weighted-homogeneous isolated surface singularities in terms of the singularity spectrum, with applications to exotic diffeomorphisms (Seifert-fibered Dehn twists, $b_1>0$). Boundary: smooth 4-manifold topology and mixed Hodge theory (spectrum = exponents of monodromy eigenvalues on Hodge-graded pieces); for weighted-homogeneous singularities the spectrum is determined by the weights (Steenbrink 1977). No finite-field analogue beyond $\ell$-adic monodromy on cohomology, which acts on $H^1$, never on points.

**3. Construction attempted and missing bridge.** The only elliptic-curve-adjacent objects are simple-elliptic singularities $\tilde E_6,\tilde E_7,\tilde E_8$ (e.g. $x^3+y^3+z^3+\lambda xyz$), where $E_\lambda$ is the exceptional curve of the minimal resolution. Their spectrum — hence the spin number — is independent of $\lambda$, a fortiori of any point on $E_\lambda$. "Lattice-theoretic" here means unimodular intersection lattices ($H_2(X;\mathbb Z)$, $E_8$), unrelated to the coefficient lattices of the Coppersmith lead. **Missing bridge:** an invariant of a singularity/monodromy that depends on a rational point of the associated curve and is homomorphic in it; the only arithmetic "monodromy" acting on points is Frobenius, which acts trivially on $E(\mathbb F_p)$.

**4. Hypothesis / null.** Hypothesis (not proposed): spin-number data varies with points. Null: weights-only dependence (Steenbrink). Null is published.

**5. Charged cost model.** No pipeline; nothing to charge; rho baseline unaffected.

**6. Smallest check confirming scope.** Desk check: Steenbrink's formula for the spectrum of quasi-homogeneous singularities depends on weights only; the modulus $\lambda$ of $\tilde E_r$ does not appear. No compute.

**7. Lean 4 obligations.** None; the only relevant formal fact ("Frobenius $x\mapsto x^p$ fixes $E(\mathbb F_p)$ pointwise") is immediate from $x^p=x$ in `ZMod p` / `GaloisField`.

**8. Dedup label.** Distinct; explicitly *not* an advance of the **Coppersmith** (lattice-reduction) lead despite the word "lattice".

---

## Card 34 — arXiv:2612.25640 — *On the Proof of the Twin Prime Conjecture*

**1. Status:** `NO-GO (no mechanism: ECDLP is not a sieve problem — $E(\mathbb F_p)$ carries no arithmetic function compatible with its group law; additionally the source's headline claim is an unverified resolution of an open problem and must not be used as an input)`.

**2. Ingredient and prior-art boundary.** Claimed: Chen's double sieve with weight $\tfrac12(1-\mu(p+2))$, Bombieri–Friedlander–Iwaniec ($\theta=4/7$) coupled with Bombieri–Vinogradov ($\theta=1/2$), a "Pareto envelope" excision of remainder terms, Kloosterman–monodromy inputs (an $\mathrm{SL}_4$ fourth moment), and an unconditional lower bound $\pi_2(x)\gg x(\log x)^{-2}$. Boundary: the parity barrier (Selberg) is the published state; the abstract simultaneously asserts and "refutes on a parity model" its own criterion. I treat every claim as [pcc:unverified] and extract only the standard, independently published inputs (BV, BFI), which are well known.

**3. Construction attempted and missing bridge.** Sieve/equidistribution inputs enter ECDLP analyses only as (a) smoothness probabilities — inapplicable, there is no smoothness on $E(\mathbb F_p)$; (b) equidistribution of $\{x(jP)\}$ or of factor-base membership — already covered by Weil/Kohel–Shparlinski bounds, no twin-prime-strength input needed; (c) counting points with small coordinates/digits (digit lead) — Weil bounds suffice. Even granting the paper, nothing changes: the DLP's only "arithmetic" structure is the index $k$. **Missing bridge:** a multiplicative-type function on $\mathbb Z/n$ ($n$ prime) compatible with addition — none exists beyond characters, which are exactly the objects whose evaluation is the DLP.

**4. Hypothesis / null.** No hypothesis is proposed. Null: no sieve-theoretic statement about $\mathbb Z$ transfers to $E(\mathbb F_p)$.

**5. Charged cost model.** No pipeline. Recommended time allocation: zero.

**6. Smallest check confirming scope.** Literature check only: the twin prime conjecture remains open in the peer-reviewed record known to me; the parity obstruction stands. No compute.

**7. Lean 4 obligations.** None. (A trivial formal fact closes the scope: every function $f:\mathbb Z/n\to\mathbb F_p$ with $f(a+b)=f(a)f(b)$, $n$ prime, $p\nmid n$ ... is a character; characters of $\mathbb Z/n$ into $\mathbb F_p^*$ require $n\mid p-1$ — generically none nontrivial.)

**8. Dedup label.** Distinct; only a hypothetical, unneeded analytic input to the **digit** lead.

---

## Card 35 — arXiv:2612.25967 — *Geodesic circles and the curvature of the Weil–Petersson metric*

**1. Status:** `NO-GO (complex Teichmüller/Hodge-theoretic; fiber genus $\ge 2$ throughout; moduli-space curvature sees $j$, not points). Side output: the function-field (Shioda-height) variant of Card 31's barrier lemma, which lives in the same intersection-theoretic toolkit [pcc:unverified].`

**2. Ingredient and prior-art boundary.** $\mathrm{Var}(A|\mu|^2)>1/7$ for unit-WP-norm harmonic Beltrami differentials from the first two nonconstant coefficients of weighted geodesic-circle averages; sharpened holomorphic sectional curvature bound ($64/63$ factor); an intersection inequality for $\kappa_1$ with a divisorial ramification term for generically immersive families of pointed curves; Kodaira fibrations satisfy $c_1^2/c_2<3-1/64$. Boundary: complex hyperbolic geometry on $\mathcal M_g$; Kodaira fibrations have fiber genus $\ge 3$ and base genus $\ge 2$ (never elliptic); the intersection inequalities have algebraic cousins (slope inequalities) but the method is analytic.

**3. Construction attempted and missing bridge.** The only lifting one can attempt is to a function field: an elliptic surface $\mathcal E\to\mathbb P^1_{\mathbb F_p}$ with sections $\tilde P(t),\tilde Q(t)$ specialising at $t_0$ to $P,Q$; a relation $a\tilde Q+b\tilde P=0$ in $\mathcal E(\mathbb F_p(t))$ gives $k\equiv -b/a$. Shioda's height $\hat h(\tilde R)=2\chi(\mathcal O_{\mathcal E})+2(\tilde R\cdot O)-\sum_v\mathrm{contr}_v(\tilde R)\in\tfrac1N\mathbb Z$ is positive on non-torsion sections, with $N$ bounded by the singular-fibre component data, and $\hat h(m\tilde R)=m^2\hat h(\tilde R)$. Sections given by polynomials of degree $\le D$ have $\hat h=O(D)$, so exactly as in Card 31 the reachable set of $k$ has size $O(DN)^2\ll n$. This barrier is fully algebraic and characteristic-$p$-native (Shioda–Tate), i.e. the function-field Xedni variant is closed by a clean inequality in the same intersection-theoretic genre as the paper's $\kappa_1$ inequality — but the paper's results concern genus $\ge 2$ fibers and the WP metric, which has no finite-field counterpart. **Missing bridge:** any statement relating curvature/slope invariants of a family to the group structure of a single fiber over $\mathbb F_p$; moduli geometry is a function of the isomorphism class, not of points.

**4. Hypothesis / null.** Hypothesis (barrier variant, new formulation): reachable set $\le(2\sqrt{(2\chi+2D)N}+1)^2$ for sections of degree $\le D$ [pcc:unverified; constants to be checked]. Attack hypothesis: none.

**5. Charged cost model.** Attack: none. Barrier check: intersection numbers on a toy rational elliptic surface ($\chi=1$, $N\le 12$ components) — exact arithmetic over $\mathbb F_p(t)$ with polynomial sections; seconds.

**6. Smallest experiment confirming scope (Rust-first).** Toy: $p\approx 2^{16}$, family $y^2=x^3+a(t)x+b(t)$ with $\deg a\le 4$, $\deg b\le 6$ through a chosen polynomial section $\tilde P(t)$; compute $m\tilde P(t)$ for $m\le 20$ over $\mathbb F_p(t)$ and record $\deg$ of coordinates (grows $\sim m^2$); planted control $\tilde Q:=k\tilde P$ with $k=12$ shows degree far beyond any degree-$\le D$ "coordinate lift". Random control: 100 random degree-$\le 2$ lifts of $Q$; no small dependence expected. Kill criterion: a dependence with $|q|,|r|$ exceeding the Shioda bound. Cap: minutes.

**7. Lean 4 obligations.** Shioda height formula requires intersection theory on surfaces and Néron models — absent from Mathlib; hardest missing lemma: positivity $\hat h>0$ on non-torsion sections (Shioda–Tate). Not near-term.

**8. Dedup label.** Distinct from the paper's content; the side output is a **Xedni-lead (function-field variant) negative advance**, companion to Card 31.

---

## Card 36 — arXiv:2612.25990 — *GW-ideals, symplectic blowups and rational connectedness*

**1. Status:** `NO-GO (GW invariants are deformation-invariant enumerative constants; translation by $Q$ is a deformation, so no GW datum can depend on $k$; $E$ itself has trivial quantum corrections)`.

**2. Ingredient and prior-art boundary.** GW-ideals $I\subset H^*(M;\mathbb Q)$ (closed under quantum products with point insertions), the minimal ideal $I_M$, $\mathrm{SRC}(M)\Leftrightarrow I_M=H^*(M)$, detection by a nonzero genus-0 primary tree invariant with two point insertions; structure of GW-ideals under blowups along symplectic submanifolds and for projective bundles ($\mathrm{SRC}(E)\Leftrightarrow\mathrm{SRC}(S)$ for $E=\mathbb P_S(N)$, $\dim S>0$). Boundary: symplectic/complex (pseudo-holomorphic curves); algebraic GW theory exists in characteristic $p$ for projective varieties but rational connectedness in char $p$ is the separable notion; genus-1 curves carry no rational curves, so $QH^*(E)=H^*(E)$ with no quantum corrections and $I_E=0$.

**3. Construction attempted and missing bridge.** The natural varieties built from $E$ are $\mathrm{Sym}^dE\to\mathrm{Pic}^dE\cong E$, $\mathbb P^{d-1}$-bundles (Abel–Jacobi); the paper's projective-bundle correspondence gives $\mathrm{SRC}(\mathrm{Sym}^dE)$ false, consistently. The fibre over the class of $dO$ is the linear system $|dO|\cong\mathbb P^{d-1}$ — for $d=3$ exactly the lines of $\mathbb P^2$ — so "membership of $\sum P_i$ in the fibre over $O$" is the relation question of Card 32 and the PDP. GW invariants of $\mathrm{Sym}^dE$ with point insertions count lines in fibres: constants independent of which points were inserted. **Missing bridge:** an enumerative invariant whose *value* depends on the position of a point in a way that is homomorphic — impossible because GW invariants are invariant under the translation action of $E$ on itself and on $\mathrm{Sym}^dE$.

**4. Hypothesis / null.** Hypothesis (not proposed): some GW-ideal datum of a variety built from $(E,P,Q)$ varies with $k$. Null: translation invariance. Null is a theorem.

**5. Charged cost model.** No pipeline; the fibre-membership surrogate is Card 32's relation search ($\ge p$ operations) versus rho $0.886\sqrt n$.

**6. Smallest check confirming scope.** Desk check: no nonconstant morphism $\mathbb P^1\to E$ (as in Card 29), hence no genus-0 GW invariants of $E$ in nonzero classes; translation invariance of GW invariants of $\mathrm{Sym}^dE$. No compute.

**7. Lean 4 obligations.** None; shares Card 29's hardest lemma ("$\mathbb P^1\to E$ is constant") if one wanted the trivial-quantum-cohomology statement formalised.

**8. Dedup label.** Distinct from the paper's content; duplicates the **PDP** linear-system framing of Card 32.

---

## Coverage table

| # | arXiv ID | Title (short) | Status | Dedup label |
|---|---|---|---|---|
| 28 | 2612.25290 | Refined Vafa-Witten invariants from the $U$-plane | NO-GO | distinct; inherits isogeny + higher-genus obstructions |
| 29 | 2612.25324 | Klyachko's filtrations / higher-rank Donaldson JK-residues | NO-GO | distinct; degenerate higher-genus/cover (x-line) |
| 30 | 2612.25340 | Localization for refined Vafa–Witten invariants | NO-GO | distinct; PDP-adjacent lower-bound confirmation |
| 31 | 2612.25347 | Skolem decidability from Vojta | NO-GO (attack) + height-barrier lemma | Xedni (negative advance) |
| 32 | 2612.25415 | Endomorphism towers, syzygies, points in $\mathbb P^n$ | NO-GO | PDP (duplicate framing) |
| 33 | 2612.25572 | Spin number of vanishing-cycle configurations | NO-GO | distinct; not Coppersmith |
| 34 | 2612.25640 | "Proof" of the Twin Prime Conjecture | NO-GO | distinct; unreliable source |
| 35 | 2612.25967 | Weil–Petersson curvature / Kodaira fibrations | NO-GO + function-field barrier variant | Xedni function-field (negative advance) |
| 36 | 2612.25990 | GW-ideals, symplectic blowups, SRC | NO-GO | PDP (duplicate framing) |

Each of the nine assigned IDs appears exactly once; none merged, skipped, reordered, or replaced.

## Ranking by expected information gained per unit cost

1. **Card 31 (2612.25347)** — height-barrier lemma: minutes of Rust, yields a quantitative, formalisable closure of lift-and-verify ($r=2$) Xedni variants; highest information per cost in this batch.
2. **Card 35 (2612.25967)** — function-field (Shioda) barrier: char-$p$-native companion lemma; cheap toy; closes a variant occasionally re-proposed.
3. **Card 32 (2612.25415)** — CB⇔zero-sum lemma plus the equidistribution null test: minutes; low new information but a reusable Lean-friendly statement for the PDP lead.
4. **Card 29 (2612.25324)** — "no $\mathbb G_m$-action on $E$" / constant splitting type: pure desk proof; closes a whole class of equivariant-localisation analogies at zero cost.
5. **Card 30 (2612.25340)** — interpolation-lower-bound literature check: zero cost; mild value as a standing citation against closed-form "residue" proposals.
6. **Cards 28, 36, 33** — desk checks only; ~zero information, ~zero cost.
7. **Card 34 (2612.25640)** — zero information; recommend no time.

## Primary sources checked (from training-time knowledge; nothing browsed)

- Shoup, *Lower bounds for discrete logarithms and related problems*, EUROCRYPT 1997.
- Pollard 1978; Bos–Kleinjung–Lenstra, *On the use of the negation map in the Pollard rho method*, ANTS 2010; Bernstein–Lange–Schwabe, *On the correct use of the negation map in the Pollard rho method*, PKC 2011.
- Semaev, *Summation polynomials and the discrete logarithm problem on elliptic curves*, 2004 (ePrint); Gaudry, *Index calculus for abelian varieties of small dimension and the elliptic curve discrete logarithm problem*, J. Symb. Comp. 2009; Diem, *On the discrete logarithm problem in elliptic curves*, Compositio 2011.
- Petit–Kosters–Messeng, *Algebraic approaches for the elliptic curve discrete logarithm problem over prime fields*, PKC 2016.
- Silverman, *The Xedni calculus and the elliptic curve discrete logarithm problem*, Des. Codes Cryptogr. 2000; Jao–Silverman–Venkatesan, *Analysis of the Xedni calculus attack*, Des. Codes Cryptogr. 2000.
- Smart, *The discrete logarithm problem on elliptic curves of trace one*, J. Cryptology 1999.
- Silverman, *The difference between the Weil height and the canonical height on elliptic curves*, Math. Comp. 1990; Hindry–Silverman, *The canonical height and integral points on elliptic curves*, Invent. Math. 1988; Mazur 1977 (torsion); Shioda, *On the Mordell–Weil lattices*, 1990.
- Kohel–Shparlinski, *On exponential sums and group generators for elliptic curves over finite fields*, ANTS 2000; Lange–Winterhof, *Polynomial interpolation of the elliptic curve and XTR discrete logarithm*, COCOON 2002; Kiltz–Winterhof 2006.
- Lauter–Stange, *The elliptic curve discrete logarithm problem and equivalent hard problems for elliptic divisibility sequences*, SAC 2008; Shipsey, PhD thesis 2000.
- Klyachko, *Equivariant bundles on toral varieties*, 1990; Eisenbud–Green–Harris, *Cayley–Bacharach theorems and conjectures*, Bull. AMS 1996; Levinson–Ullery 2022 (covering dimension); Steenbrink 1977 (spectrum); Fintushel–Stern 1996 (blowup formula); Moore–Witten 1997 ($u$-plane integral); Seiberg–Witten 1994 ($\mathcal N=2^*$ curve); Nekrasov 2003.
- Mathlib: `WeierstrassCurve` group law via class group (D. Ang), division polynomials [exact declaration names pcc:unverified]; no canonical heights, Riemann–Roch, curve genus, or surface intersection theory as of my knowledge.

**Closing caveat.** None of the nine abstracts yields an executable prime-field ECDLP mechanism; the two usable outputs are rigorous *barrier* statements (Cards 31, 35) that strengthen the existing negative Xedni lead and are cheap to test and, in the long run, to formalise. All constants and bound forms quoted from memory are flagged [pcc:unverified] and must be checked against the cited sources before any Lean work begins.
