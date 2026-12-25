# Twist-pair and conorm/norm relation synergies for prime-field ECDLP — bounded exhaustion report (rev. 2)

**Plan.** §0 fixes the two notions of exhaustion. §1 states four structural facts (one is an unverified reconciliation of the 144.2×–653.0× record) on which both leads rest. Lead 1 = shared-x twist-pair reuse. Lead 2 = conorm/norm as compressor, Prym tax, complements, compositions, smallest untested class. §4 verdict. Every non-standard claim is **[pcc:unverified]**.

---

## 0. What "exhausted" must mean

Target: $E/\mathbb F_p$, $|E(\mathbb F_p)|=\ell$ prime (odd). Factor base $F\subset E(\mathbb F_p)$, $|F|=B$. The relation lattice is $\Lambda_F=\ker(\mathbb Z^F\to E(\mathbb F_p))$, rank $B$, index $\ell$.

- **Relation-space exhaustion.** Every correct relation-finding method, cover-based or not, produces elements of $\Lambda_F$. "Zero new rank from covers" is therefore a theorem (Fact S1 below), not evidence, and cannot be strengthened or refuted. Item 1 of the existing evidence is correct and should be closed as a tautology.
- **Relation-generation-cost exhaustion.** A method $M$ is cost-exhausted if its cost per independent relation of weight $\le n$ is at least that of the direct baseline up to constant factors. Direct baseline in the *forcing paradigm*: choose $n-1$ factor-base points, compute the last by one group addition, test membership: $\mathrm{cost_{dir}}=(p/B)\cdot c_{\rm add}$ per relation. For $B$ relations this is $\approx p\,c_{\rm add}$, already worse than rho ($\approx\sqrt{\pi\ell/2}\,c_{\rm add}$). Hence any cover method that cannot beat direct PDP by a super-constant factor is dominated by rho; this is the only bar that matters. [pcc:unverified]

---

## 1. Structural facts used by both leads

**S1 (norm identity; standard).** For finite $\pi:C\to E$, $\operatorname{div}N_{C/E}(h)=\pi_*\operatorname{div}h$ and $\deg N(h)=\deg h$ (pushforward preserves degree). Hence $N(L(D))\subseteq L(\pi_*D)$; projective dimensions $n-g_C$ versus $n-1$ for $n=\deg D$: the norm image is a subvariety $H_D\subset|\pi_*D|$ of codimension $g_C-1=\dim\mathrm{Prym}$. The norm never produces anything outside $L(\pi_*D)$.

**S2 (universal bielliptic cover; standard).** For $E:Y^2=f(X)=X^3+AX+B$, $B\ne0$, set $C:y^2=f(x^2)$ (genus 2), $\pi_1(x,y)=(x^2,y)$, $\iota_1:x\mapsto -x$; $\iota_2=\iota_1\tau$ ($\tau$ hyperelliptic), $\pi_2(x,y)=(x^2,xy)$ onto $E_2:Y^2=Xf(X)$ with origin $O_2=(0,0)$ (a fixed point of the induced involution, so $\pi_2\circ\tau=[-1]$). Then $(\pi_{1*},\pi_{2*}):\mathrm{Jac}(C)\to E_1\times E_2$ is an isogeny with kernel $\subset\mathrm{Jac}(C)[2]$; $\pi_{1*}\pi_1^*=[2]$; $\pi_{2*}\pi_1^*=0$; $\iota_{1*}=+1$ on $\pi_1^*E_1$, $-1$ on the Prym $\pi_2^*E_2$. The fiber of $\pi_1$ over $(X,Y)\in E(\mathbb F_p)$ is split iff $\left(\tfrac Xp\right)=1$ — the Legendre label of the x-coordinate; for inert $P$ the degree-2 closed point above $P$ *is* $\pi_1^*P$ as a divisor. The twist of $C$ over $E$, $C':y^2=f(\varepsilon x^2)$, lifts exactly the nonsplit points and has Prym $E_2^\varepsilon$ (quadratic twist of $E_2$). This is the atlas "joint x-coordinate/lift census" reinterpreted: split/inert = QR/non-QR of $X$.

**S3 (the quadratic twist is a Prym; standard).** $\mathrm{Res}_{\mathbb F_{p^2}/\mathbb F_p}E\sim E\times E^\varepsilon$; with $\psi:E^\varepsilon(\mathbb F_p)\hookrightarrow E(\mathbb F_{p^2})$, $(x,y')\mapsto(x,\sqrt\varepsilon\,y')$, one has $E(\mathbb F_{p^2})=E(\mathbb F_p)\oplus\psi E^\varepsilon(\mathbb F_p)$ whenever $\gcd(\ell,\ell^\varepsilon)=1$, $\ell^\varepsilon=2p+2-\ell$ (automatic for prime $\ell$, $p>34$). The geometric point norm $\mathrm{Tr}=1+\mathrm{Frob}$ satisfies $\mathrm{Tr}\circ\mathrm{incl}=[2]$ and kills $\psi E^\varepsilon(\mathbb F_p)$. So twist-labelled points of a shared-x census are precisely the Prym (trace-zero) part of the constant-field-extension cover: Lead 1's mixed-relation rarity and Lead 2's Prym tax are one phenomenon.

**S4 (tax lemma; finite-group counting, Lean-formalizable).** Let $f_1:J\to A_1$, $f_2:J\to A_2$ be homomorphisms of finite abelian groups. Then
$\#\{D\in\ker f_1:\ f_2D=0\}=|\ker f_1|\,/\,|f_2(\ker f_1)|$.
Applied to $J=\mathrm{Jac}(C)(\mathbb F_p)$: a divisor whose $E$-part vanishes (an ordinary $E$-relation lifted to $C$) is principal on $C$ with frequency $1/|f_2(\ker f_1)|\approx 1/|E_2(\mathbb F_p)|$ (index $\le 4$). For a general cover, replace $E_2(\mathbb F_p)$ by $\pi_{2*}(\ker\pi_{1*})(\mathbb F_p)\approx p^{g_C-1}$.

**Reconciliation of the 144.2×–653.0× record [pcc:unverified].** For a weight-$n$ $E$-relation with all $n$ points split, the $2^n$ lifts have Prym components $\sum_i\pm\pi_2(Q_i)$ ($\iota_1$ flips the sign, S2), coming in $\iota_1$-pairs. So the relation admits a $C$-principal lift with probability $\approx\min(1,2^{n-1}/\ell_2)$, $\ell_2=|E_2(\mathbb F_p)|$, and the predicted supply suppression is
$$\rho(n)=\ell_2/2^{\,n-1}.$$
For $n=4$, $\rho\in[144,653]$ iff $\ell_2\in[1154,5224]$, i.e. $p\approx1.1\text{k}$–$5.2\text{k}$; for $n=3$, iff $\ell_2\in[577,2612]$. The record should be re-read against its $(p,n)$; if it matches, the "unverified factor" is not a constant but $\ell_2/2^{n-1}$. **Which class it applies to:** every cover with $g_C\ge2$ harvested as $\pi_*(\operatorname{div}h)$ (bielliptic, their twists, multi-shift stacks, plane quartics: tax $p^{g_C-1}$ up to the lift-multiplicity constant). It does *not* apply to $g_C=1$ covers (isogenies), which have no Prym and no new supply either.

---

## Lead 1 — Shared-x twist-pair candidate reuse

**Construction (exact).** Shared x-model: $E:Y^2=f(X)$, $E^\varepsilon:\varepsilon Y^2=f(X)$. Over $\overline{\mathbb F}_p$ they coincide with the same x-map, so Semaev's $S_n(x_1,\dots,x_n)$ is the *same* polynomial for both.

```
label(x)   : λ(x) = (f(x) | p) ∈ {+1,−1}; λ=0 cannot occur (prime odd ℓ ⇒ f has no root; then ℓ^ε odd too)
ordinate(x): λ=+1: y = sqrt(f(x))        (point of E)
             λ=−1: y' = sqrt(f(x)/ε)     (point of E^ε)        -- 1 Legendre + 1 sqrt per x, shared
sieve      : enumerate/solve S_n(x_1..x_n)=0 over 𝒳^n (𝒳 unfiltered)
split      : E-part {x_i: λ=+1}, ε-part {x_j: λ=−1}
             by S3: ∑ s_i P_i = O in E(F_p) and ∑ s_j T_j = O in E^ε(F_p) SEPARATELY
signs      : recover s ∈ {±1}^k by ≤ 2^{k−1} additions in the respective group
emit       : relation on E (support E-part, order ℓ) and relation on E^ε (order ℓ^ε); never mix groups
```
Mixed solutions are nondegenerate only if both parts have $\ge3$ points, i.e. $n\ge6$; their density among $n$-tuples is $\approx1/(\ell\ell^\varepsilon)$ versus $1/\ell$ for pure tuples (S3+S4).

**Arbitrary-target evaluator.** Input $(E,P,Q)$. $R=aP+bQ$ computed in $E(\mathbb F_p)$; solve $S_{m+1}(x_1,\dots,x_m,x(R))$ over $\mathcal X$. Any $\varepsilon$-labelled $x_i$ in a solution form a self-cancelling $E^\varepsilon$-relation and are discarded; the $E$-part decomposes $\pm R$. $Q$ enters only through $x(R)$; no scalar is ever applied on $E^\varepsilon$ (scalar replay: $a,b$ act on $E$ only; the certificate records $\lambda(x(R))=+1$ by construction).

**Prior-art boundary.** Semaev summation polynomials; x-only ladders and twist-security; atlas x-coordinate/affine-label censuses. New here [pcc:unverified]: the exact split statement with its $n\ge6$ threshold and $1/(\ell\ell^\varepsilon)$ density, and the cost accounting below.

**Hypothesis H1 / Null N1.** H1: one weight-$n$ x-sieve over $\mathcal X$ yields $E$- and $E^\varepsilon$-relations at combined cost below two sieves over the Legendre-filtered halves $\mathcal X_\pm$. N1: for a single target on $E$ the $\varepsilon$-labelled $x$'s are pure waste; an enumeration sieve over $\mathcal X$ (cost $\propto|\mathcal X|^{n-1}$) costs $2^{n-1}$× a sieve over $\mathcal X_+$ for identical $E$-yield; after filtering, the twist is gone.

**Costs.** Setup: per $x$, 1 Legendre ($\approx1.5\log p$ mults by Euler, or binary Jacobi) + 1 sqrt; shared between curves. Online: sieve cost identical to Semaev on $|\mathcal X|$ points; sign recovery $\le2^{k-1}$ group additions per solution. Memory: $|\mathcal X|$ labels + ordinates.

**Baselines.** Direct PDP: same sieve over $\mathcal X_+$ ($|\mathcal X_+|\approx|\mathcal X|/2$). Rho: $\sqrt{\pi\ell/2}$ additions. Neither is affected.

**Smallest Rust-first experiment.** $p\in[2^{20},2^{31}]$ prime, $E$ with prime $\ell$, $n=6$.
- *Planted control:* 3 points of $E(\mathbb F_p)$ summing to $O$ and 3 of $E^\varepsilon(\mathbb F_p)$ summing to $O$; check $S_6=0$ on the six $x$'s (resultant recursion); feed to `split`; expect exact recovery of both pure relations.
- *Random-matched control:* sample $10^7$ mixed 5-tuples from $E(\mathbb F_p)\cup\psi E^\varepsilon(\mathbb F_p)$, complete the 6th point by negated sum in $E(\mathbb F_{p^2})$, record whether $x_6\in\mathbb F_p$. Prediction: rate $(1/\ell+1/\ell^\varepsilon)(1+o(1))$ for mixed, $1$ for pure 5-tuples.
- *Cost census:* $E$-relations per second with $\mathcal X$ versus $\mathcal X_+$ at $n=4$ enumeration.

**Support gate:** mixed completion rate $>10(1/\ell+1/\ell^\varepsilon)$, or unfiltered cost per $E$-relation $<0.9\times$ filtered (either would falsify S3). **Kill gate:** rates within $3\sigma$ of prediction and unfiltered cost $\ge$ filtered: kill H1 for single targets; log "2-for-1 real, non-transferable". **Resource cap:** 10 CPU-min, 100 MB.

**Replay certificate.** JSON lines: `{p, A, B, ε, ℓ, ℓ^ε, x[1..6], λ[1..6], signs, sumE==O, sumT==O, S6_value, seed}`; verifier recomputes with independent arithmetic.

**Lean 4 obligations.** L1a (Frobenius splitting): $P_i\in E(\mathbb F_p)$, $T_j\in\psi E^\varepsilon(\mathbb F_p)$ with $\sum P_i+\sum T_j=O$ ⇒ $2\sum P_i=O$ and $2\sum T_j=O$; with odd orders both vanish (uses only that Frob fixes $P_i$ and negates $T_j$). L1b: two subgroups of coprime orders $\ell,\ell^\varepsilon$ of a group of order $\ell\ell^\varepsilon$ form an internal direct sum (Mathlib `Subgroup` cardinality lemmas). L1c (statement only): $E(\mathbb F_p)[2]=0\iff f$ has no $\mathbb F_p$-root, via `WeierstrassCurve.Affine`.

---

## Lead 2 — Conorm/norm as a relation compressor, the Prym tax, complements, compositions

**Construction (exact).** Cover from S2. Lifted factor base $F_C=\pi_1^{-1}(F_+)$ ($F_+$ = split-labelled part of $F$), $|F_C|\approx B$. Two harvesters:

*(a) Function/norm form.* $D=3\infty_++3\infty_-$, $L(D)=\langle1,x,x^2,x^3,y\rangle$ (dim 5), $h=y-c(x)$, $c=\alpha x^3+\beta x^2+\gamma x+\delta$. Then exactly
$$N(h)=f(X)+(\beta X+\delta)^2-X(\alpha X+\gamma)^2-2(\beta X+\delta)\,Y\in L(6\infty_E)=\langle1,X,X^2,X^3,Y,XY\rangle,$$
of degree 6 on $E$ (=$\deg h$, S1), zero divisor $\pi_{1*}(\operatorname{div}_0h)$, relation $\sum_{i=1}^6\pi_1(Z_i)=O$. Writing $N(h)=q(X)+l(X)Y$, the image $H_D$ is the hypersurface "$q-f-l^2/4\in -X\cdot(\text{linear form})^2$" (codimension 1 = $\dim\mathrm{Prym}$); it is exactly the locus of $E$-functions whose zero divisor has a Prym-trivial lift. Trial = root-find $f(x^2)-c(x)^2$ (degree 6 in $x$); success iff six roots in $\mathbb F_p$ with $x_i^2\in X(F)$.

*(b) Jacobian form (Gaudry/Cantor).* Pick $Q_1,Q_2,Q_3\in F_C$, reduce $Q_1+Q_2+Q_3-3\infty_+$ to Mumford $(u,v)$, $\deg u\le2$; smooth iff $u$ splits with roots in $x(F_C)$ and $v$ selects points of $F_C$; then $Q_1+Q_2+Q_3-R_1-R_2-\infty_+\sim0$ pushes to $\pi_1(Q_1)+\pi_1(Q_2)+\pi_1(Q_3)-\pi_1(R_1)-\pi_1(R_2)=O$.

**Failed-trial accounting [pcc:unverified].**
- Random-function paradigm: $P_{\rm succ}(C,h\in L(D))=(B/p)^6/6!\,(1+O(1/p))$ = $P_{\rm succ}(E,g\in L(6\infty))$ to leading order (sample space $p$× smaller, targets $p$× fewer); same factoring cost plus the norm (≈ a dozen $\mathbb F_p$ mults). Zero compression.
- Forcing paradigm (the one that matters): on $E$ force 5 of 6 zeros, 1 determined: $P=B/p$. On $C$ force $n-g_C=4$, 2 determined: $P=(B/p)^2/2$. Per-relation cost ratio $\mathrm{cost}_C/\mathrm{cost}_E\approx\tfrac12(p/B)\cdot(c_{\rm Cantor}/c_{\rm add})\approx(p/B)\cdot1.5$. The exponent of $(p/B)$ is $\dim\mathrm{Prym}=g_C-1$; this is S4 at the level of generation cost, not merely supply.
- Why no Prym-free source exists [pcc:unverified, Lean L2d]: if $\pi_{2*}D=0$ then $4D\in\pi_1^*(E_1)$, so Prym-free classes are pullbacks up to 2-torsion, and pullbacks give $N(\pi_1^*g)=g^2$: doubled direct relations, zero gain. The inert-closed-point mode (coefficient-2 relations) is this pullback mode.

**Complement / fiber product / Prym (explicit maps, transport, target entry).**
- $C\cup C'$ lift all of $E(\mathbb F_p)\setminus\{X=0\}$. $C$-principal divisors push to relations on $F_+\cup2F_-$, $C'$-principal to $F_-\cup2F_+$; the two supplies are taxed by $\ell_2/2^{n-1}$ and $\ell_2^\varepsilon/2^{n-1}$ *independently*, because the Prym groups $E_2(\mathbb F_p)$, $E_2^\varepsilon(\mathbb F_p)$ are different and the only divisors living on both are pullbacks. No cross-cancellation; the mixed matrix stays connected via coefficient-2 entries (invertible mod $\ell$), so nothing is lost either.
- $C\times_EC'$: genus 5, Jacobian $\sim E\times E_2\times E_2^\varepsilon\times(\cdot)$, Prym dimension 4, tax $p^4$.
- Kernel/subgroup transport: $\ker\pi_{1*}=\pi_2^*E_2+(\text{2-torsion})$, $\pi_{2*}:\ker\pi_{1*}\to E_2$ an isogeny. Any attempt to cancel Prym components by collisions on $E_2$ (pair $D,\tilde D$ with $c_D=-c_{\tilde D}$) still needs $\pi_{1*}D+\pi_{1*}\tilde D=0$, which is the direct $E$-problem; the collision work is pure overhead.
- Target entry: $Q$ enters only via $x(R)$; its lifts' Prym components $\pi_2(x,\pm y)=(x^2,\pm xy)$ are coordinate-level choices, and the induced correspondence $\pi_{2*}\pi_1^*=0$ on $\mathrm{Pic}^0$: no homomorphism $E\to E_2$ (or $E\to E^\varepsilon$ in the S3 picture) is induced, so no log information crosses. This is the proof that twist/Prym data is not a log transfer (item 3).

**Conorm–norm compositions (separated levels).**

| Level | $N\circ$conorm | conorm$\circ N$ | Projection? |
|---|---|---|---|
| Function field | $N(\pi^*g)=g^{d}$ | $\pi^*N(h)=\prod_\sigma\sigma h$ ($=h\cdot\iota_1^*h$) | kills $h/\iota_1^*h$, i.e. the Prym part of $\operatorname{div}h$ |
| Picard | $\pi_*\pi^*=[d]$ on $\mathrm{Pic}(E)$, always | $\pi^*\pi_*=\sum_{\sigma\in G}\sigma_*$ (Galois) $=d\cdot\mathrm{pr}_{\pi^*E}$; bielliptic: $1+\iota_{1*}$ | computable (apply $\iota_1$ to Mumford reps); $1-\iota_{1*}$ projects onto the Prym — the parasitic subspace, never useful |
| Geometric point norm | $\mathrm{Tr}\circ\mathrm{incl}=[k]$ on $E(\mathbb F_p)$ | $\mathrm{incl}\circ\mathrm{Tr}$ on $E(\mathbb F_{p^k})$ | kernel = trace-zero subvariety ($k=2$: $\psi E^\varepsilon$); relations in $E(\mathbb F_{p^k})$ map by Tr but land in random points of $E(\mathbb F_p)$ unless the factor base is $\mathrm{Tr}^{-1}(F)$ of size $\sim Bp^{k-1}$ (Diem regime; $k=2$ cost $\tilde O(p)$) |

**Prior-art boundary.** Gaudry low-genus index calculus; Frey/Diem covers for extension fields; Frey–Kani gluing; atlas records on cover catalogs, Prym witnesses, isogeny transport, quadratic-chain representations. New here [pcc:unverified]: the per-trial equality in the random-function paradigm, the $(p/B)^{\dim\mathrm{Prym}}$ forcing-paradigm cost law, $\rho(n)=\ell_2/2^{n-1}$, the pullback characterization of Prym-free sources, and the identification of twist points as the constant-field Prym.

**Hypothesis H2 / Null N2.** H2: some $h$ on $C$ (or $C'$, or the fiber product) yields $E$-relations at per-relation cost below $(p/B)c_{\rm add}$ by a super-constant factor. N2: per-relation cost $\ge(p/B)^{g_C-1}\cdot\mathrm{cost_{dir}}$ up to constants, for every harvester of the form $\pi_*(\operatorname{div}h)$.

**Costs.** Setup: $C$ is free (same $f$); $F_C$ costs $B$ Legendre symbols + sqrts. Online per trial: one Cantor reduction ($\approx3\times$ an $E$-addition in $\mathbb F_p$ mults) + root-finding of a quadratic; or one degree-6 root-finding for form (a). Memory: $F_C$ and Mumford pairs, $O(B)$. Group: $E$-verification of each pushed relation, $n$ additions.

**Baselines.** Direct forcing PDP: $(p/B)c_{\rm add}$ per relation, $p\,c_{\rm add}$ for $B$ relations. Rho: $\sqrt{\pi\ell/2}\,c_{\rm add}$. Both already dominate any method obeying N2.

**Smallest Rust-first experiment.** $p\in[2^{16},2^{20}]$, prime $\ell$, $B=2^8$ random points, $F_C$ as above.
- *Measure:* relation rate per $\mathbb F_p$-mult for harvester (b) versus the direct forcing baseline; prediction $\mathrm{rate_{dir}}/\mathrm{rate}_C\approx(p/B)\cdot1.5$.
- *Planted control:* take a known all-split $E$-relation of weight $n\in\{3,4\}$, enumerate its $2^n$ lifts, compute Prym components in $E_2(\mathbb F_p)$ (origin $(0,0)$), confirm the $\pm$-pairing and that principal lifts (Cantor-reduce to zero) are exactly those with zero Prym component; over $10^4$ planted relations confirm the principal-lift fraction $=2^{n-1}/\ell_2\pm3\sigma$.
- *Random-matched control:* divisors of the same weight/support distribution but $\pi_{1*}D\ne0$: Prym components uniform in $E_2(\mathbb F_p)$ (chi-square), none principal.
- *Record reproduction:* run at $p$ with $\ell_2\in[1154,5224]$, $n=4$, and compare measured suppression with 144.2–653.0.

**Support gate:** $\mathrm{cost}_C\le2\cdot\mathrm{cost_{dir}}$ per relation at $B=p^{1/2}$, or principal-lift fraction $>3\sigma$ above $2^{n-1}/\ell_2$ (either falsifies S4). **Kill gate:** cost ratio within a factor 2 of $(p/B)\cdot1.5$ and Prym statistics within $3\sigma$: declare N2 and close the class. **Resource cap:** 1 CPU-hour, 1 GB.

**Replay certificate.** JSON lines: `{p, A, B, ε, E2 model, ℓ, ℓ2, F(x-list), relation: C-points, (u,v), pushforward list+multiplicities, E_sum==O, Prym_sum==O2, seed}`.

**Lean 4 obligations.** L2a: instantiate Mathlib `Ideal.spanNorm_singleton` for the Dedekind extension $\mathbb F_p[E]\subset\mathbb F_p[C]$: $\mathrm{spanNorm}\langle h\rangle=\langle N h\rangle$ (affine form of S1). L2b: S4 as a finite-abelian-group counting lemma (first isomorphism theorem). L2c (statement only): $\pi_1^*P=Q+\iota_1Q$ as divisors and the inert closed point equals $\pi_1^*P$. L2d: given homomorphisms $f_1,f_2,g_1$ with $f_1g_1=[2]$, $f_2g_1=0$, $\ker(f_1,f_2)\subseteq J[2]$: $f_2D=0\Rightarrow 4D\in g_1(A_1)$ (proof: $2D-g_1f_1D\in\ker(f_1,f_2)$).

**Smallest untested class that could still change cost.** By S4 and L2d no same-field cover harvested through $\pi_*(\operatorname{div}h)$ escapes the $(p/B)^{g_C-1}$ law; only the constant (lift multiplicity, fiber types) is open. The cheapest *falsification target* not yet in the record is the **non-Galois degree-3, genus-2 cover** $C\to E$ (fiber types $(1,1,1),(1,2),(3)$; lifts are no longer $\pm$-pairs), predicted tax $\ell_2/(\text{mean lift count})$ with the same exponent. If its measured exponent deviates from 1, S4's equidistribution heuristic — not the lemma — is wrong. Nothing else in the question's scope is both untested and structurally admissible; extension-field base change ($k\ge2$) is outside the scope and already bounded in the atlas (Diem/Gaudry, $\ge\tilde O(p)$ for $k=2$).

---

## 4. Verdict

- **Relation space: exhausted, trivially.** $\Lambda_F$ is the set of all true relations; S1 shows every cover/twist/norm construction lands in it. "Zero new rank" entries are theorems; the atlas should stop recording them as results.
- **Relation-generation cost, same-field covers via norms/principal divisors: exhausted with a proven mechanism.** The cost law is $(p/B)^{\dim\mathrm{Prym}}$ relative to direct PDP (S4, L2d), itself dominated by rho. The record's 144.2×–653.0× is predicted to be $\ell_2/2^{n-1}$ [pcc:unverified]; it applies to every $g_C\ge2$ cover and is not avoided by twist complements $C'$ (own tax in $E_2^\varepsilon$), fiber products (tax $p^4$), Prym collisions (overhead), or pullback/inert modes (doubled direct relations).
- **Quadratic-twist synergies: exhausted for a single target.** Shared-x reuse is a genuine 2-for-1 only when both $E$ and $E^\varepsilon$ DLPs are wanted; mixed relations split (S3) and carry no cross-information; twist-labelled $x$'s are filterable waste for one target. No log transfer exists ($\pi_{2*}\pi_1^*=0$).
- **Not exhausted / not addressed here:** methods that use covers or twists to change the *decomposition algorithm* (polynomial-system structure, symmetrization) rather than the relation supply; and the single falsification target above, which tests the tax theorem rather than offering a route around it.