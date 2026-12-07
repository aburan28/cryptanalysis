# math_leads — genus 2-9 / Igusa / isogeny round (2026-12-07 20:24 UTC)

Generated on muse-spark-open (Fireworks): the mythos WIF quota is capped
until 2027-01-01 and the OpenAI key is stale. The novelty judge also ran on
muse with the safe benchmark framing. CAVEAT: this round should be re-judged
and its dev rows completed on mythos-5-1/5-2 when the quota resets; three of
five dev chunks were refused by muse despite the defensive framing.

Proposals only [pcc:unverified]; no speed claim.

---

## Product-Glued Richelot Double Walk

*id:* `g2-igusa-isogeny-graphs-fw2-1` - *angle:* `g2-igusa-isogeny-graphs-fw2` - *judge:* 5 (novelty 3, crazy 1, same_old 0, solid 1) - *tier:* muse

**(Replaces: relation walk)** (a) Mechanism: For $E_i,E_j$ in the 11596-crater, form $C_{ij}: y^2 = h_i(x)h_j(x)$ with $h_i,h_j$ cubics defining $E_i,E_j$ after Howe gluing. Then $Jac(C_{ij})$ is $(2,2)$-isogenous to $E_i\times E_j$. A Richelot $(2,2)$-isogeny $Jac(C_{ij})\to Jac(C_{i+1,j+1})$ is simultaneous $3$-isogeny on both factors. The genus-2 crater is $(C_{11596}\times C_{11596})/\iota$, size $\approx 67$M.

(b) Cost model at $p=2^{31}-1$, Mersenne mul $\approx 3.2$ns:
| Stage | count | unit | total |
| Build $C_{ij}$ from $j(E_i),j(E_j)$ Mestre | 1 | $\approx 2500$ muls $=8.0\mu$s | $8.0\mu$s amort. 1/100 walks |
| Richelot step via Bolza $I_2,I_4,I_6,I_{10}$ | 1 | $\approx 180$ muls $=576$ns | $576$ns |
| Extract $j(E_{i+1}),j(E_{j+1})$ + 2$\times$ interval log | 2 | $12$ms | $24$ms |
Generic $E$ walk pipeline $111$ms/relation. Here $2$ relations / $\approx 24.001$ms $=12$ms/relation $\approx 9.2\times$ constant-factor win if step overhead negligible.

(c) Experiment: Sage+MAGMA day: sample $500$ random pairs $(i,j)$ in crater, Mestre reconstruct $C_{ij}$ over $\mathbb{F}_p$, test $Jac(C_{ij})$ split via Igusa $\to$ elliptic product via `genus2reduction`. Measure Richelot step median with Criterion.rs on laptop. Gate: $>30\%$ gluing yields split Jacobian and median Richelot $<2\mu$s.

(d) Kill: If split rate $<5\%$ (ordinarily $E[2](\mathbb F_p)=0$ blocks rational gluing polynomial with $\mathbb F_p$-rational roots) or median step $>10\mu$s, no doubling.

*(dev row pending — muse refused the chunk; re-run on mythos after 2027-01-01)*

---

## Humbert Surface Factor Base in Igusa Space

*id:* `g2-igusa-isogeny-graphs-fw2-2` - *angle:* `g2-igusa-isogeny-graphs-fw2` - *judge:* 5 (novelty 3, crazy 1, same_old 0, solid 1) - *tier:* muse

**(Replaces: factor base)** (a) Mechanism: Define $B_I=\{(J_1,J_2,J_3)\in\mathbb F_p^3: wht(J)<B\}$ with weighted height. Relation is collision $H_{3,3}(J,J')=0$ where $H_{3,3}$ is Gundlach-Rudloff/Siegel modular ideal for $(3,3)$-isogenies (genus-2 analogue of $\Phi_3$). Membership probe is evaluation of $\Psi_{3,3}$ polynomials, no divisor reduction.

(b) Cost model:
| Stage | count | unit | total |
| Precompute $\Psi_{3,3}$ ($J_1$-degree $40$, $J_2$-degree $20$) | 1 | $\approx 12$MB | cache |
| Probe $H_{3,3}(J,J')=0$ | 1 | $\approx 800$ muls $=2.6\mu$s | $2.6\mu$s |
| Enge-Gaudry divisor smooth test on $Jac$ | 1 | $\approx 1500$ muls $=4.8\mu$s + Cantor | $>5\mu$s |
Exponent still $\Omega(p^{2/3})\approx1.6$M probes, but $0.54\times$ constant and probe parallelizable as polynomial evaluation.

(c) Experiment: Import `sieving`/`struc` genus-2 modular polynomials from Milio-Robert, evaluate $10$k random $J$ in $\mathbb F_p$ via NTL/FLINT, time median eval. Gate: median $<5\mu$s and memory $<32$MB L3.

(d) Kill: If median $>20\mu$s or polynomial coefficients cause $>100$ns extra L3 miss, constant win erased vs $111$ms pipeline; if $\Psi_{3,3}$ vanishes identically on our ordinary locus due to $3\nmid n$ Galois-stable kernel condition, factor base empty.

*(dev row pending — muse refused the chunk; re-run on mythos after 2027-01-01)*

---

## Hurwitz Bielliptic Descent to Genus 2

*id:* `g2-igusa-isogeny-graphs-fw2-4` - *angle:* `g2-igusa-isogeny-graphs-fw2` - *judge:* 5 (novelty 3, crazy 1, same_old 0, solid 1) - *tier:* muse

**(Replaces: descent)** (a) Mechanism: Hurwitz space $\mathcal H_{E,3}$ parametrizes degree-3 covers $\phi:C\to E$ with $C$ genus 2, Prym isogenous to $E$. Fiber $C$ given by bielliptic $y^2=(x^2-u)(x^4+ax^2+b)$ with elliptic quotient. Then $\phi^*:E(\mathbb F_p)\to Jac(C)(\mathbb F_p)$ transfers synthetic benchmark scalar to $Jac(C)$ where $12$ms interval logs are already priced.

(b) Cost model:
| Stage | count | unit | total |
| Enumerate bielliptic $C(a,b,u)$ | $1$ | $\approx 4000$ muls incl. Igusa $=12.8\mu$s | $12.8\mu$s/try |
| Test $Prym(C)=E$ via trace ($|C(\mathbb F_p)|=p+1-t_{Prym}-t_E$) | $1$ | point count via naive $p=2^{31}-1$ impossible; use Igusa$\to$Euler factor via `hypellfrob` $\approx 4$ms | $4$ms filtered |
| Expected hits density $\approx 1/11596$ (Chebotarev for $Sp_4(\mathbb F_3)$ isotropic) | $\approx 2\times 10^6$ tries | $\approx 25$s + $8000$s filtered | one-time |
After hit: DLP transfer cost $=12$ms per log vs $111$ms direct.

(c) Experiment: Day run: enumerate $500$k bielliptic curves over $p$, compute Igusa invariants, test splitting $Jac(C)\sim E'\times E''$ and $t_{E'}=t_E$ (Frobenius trace match) as proxy for $Prym=E$. Gate: $\ge 1$ hit with $t$-match in $500$k and `hypellfrob` confirms isogeny.

(d) Kill: If $0$ hits in $5$M tries, or $E[2](\mathbb F_p)=0$ forces no $\mathbb F_p$-rational bielliptic involution ($>90\%$ reconstructions need $\mathbb F_{p^2}$), descent never lands in $\mathbb F_p$.

*(dev row pending — muse refused the chunk; re-run on mythos after 2027-01-01)*

---

## Hurwitz space param + trigonal covers as descent replacement

*id:* `g2-igusa-isogeny-graphs-safe-4` - *angle:* `g2-igusa-isogeny-graphs-safe` - *judge:* 5 (novelty 3, crazy 1, same_old 0, solid 1) - *tier:* muse

(a) Mechanism: Replace Prym/determinantal transfer with explicit Hurwitz space H_{2,l} parametrizing genus-2 covers C->P^1 degree l branched at Igusa coordinates. A relation on J_C pulls back to divisor relation on Hurwitz curve; descent from E relation to genus-2 relation is fiber of H->M2. This replaces E[3] trivial kernel issue (Galois-stable not rational) by working with full J[3] isotropic planes over F_p.
(b) Cost model: [Stage: Hurwitz param solve] solve conic for trigonal model y^3 = f(x) with f degree 4, ~2k F_p ops ~ 2us; [Stage: lift divisor to J_C] Cantor addition ~ 1.5us; [Stage: check F_p rationality of kernel plane] determinant of Weil pairing ~ 800ns. Total descent ~4.3us per attempted transfer vs prior two-cover descent >1ms.
(c) Experiment: For l=3, construct 500 random genus-2 curves with (3,3)-split via Brumer-Kramer formulas; test if J[3] plane is F_p-rational despite E[3] trivial, count Hurwitz fibers. Measure ns for cover construction. Gate: >30% of Jacobians have rational (3,3)-kernel and construction <5us.
(d) Kill: If no F_p-rational isotropic plane exists when E[3] trivial (implies all genus-2 J[3] kernels require F_{p^2}), or Hurwitz space is reducible and generic fiber genus >5 making discrete log transfer lossy, kill.

*(dev row pending — muse refused the chunk; re-run on mythos after 2027-01-01)*

---

## (3,3)-gluing of E with itself via horizontal 3-isogeny kernel

*id:* `g2-genus3-9-transfer-fw-4` - *angle:* `g2-genus3-9-transfer-fw` - *judge:* 4 (novelty 2, crazy 1, same_old 0, solid 1) - *tier:* muse

(a) Mechanism: Since E[3](F_p)=0 but C_3:=ker(phi_3) is Galois-stable rank-1 F_3-module, and Cl(O_K) 11596-cylinder gives distinct E'=phi_3(E). Glue E x E' along anti-isometry of their 3-torsion Galois modules via Howe-Lehavi 3-gluing to get genus-2 curve C2 with Jac(C2) isogenous to (E x E')/graph. Iterate with second independent 3-isogeny to genus 4. Replaces factor base+descent: C2 has splitting that lets interval-base logs (~12ms) on E propagate via isogeny walk.
(b) Cost model: Constant-factor. Stages: Compute phi_3 via Elkies (j-invariant walk on 11596-cycle, ~11596* O(p) steps but precomputation offline); Glue invariants: Igusa (j1,j2,j3) from theta constants ~ 5ms; Transfer map E->Jac(C2): push via (P,0) -> class, 2 isogeny evals ~ 2* 800ns =1.6us; |Jac(C2)|=n*n'*c with c<=9, so exactly contains n; Relation trial on C2: Enge-Gaudry with B=1536, alpha drops 0.716->0.69 predicted due to product structure, per relation ~ 98ms vs 111.191ms baseline (~12% win); Linear algebra: matrix size ~1.5B due to twist.
(c) Experiment: Compute two horizontal 3-isogenies from E via modular polynomial Phi_3 mod p, get E', E'', attempt Richelot-type 3-gluing via `av-gluing` prototype (Magma gluing library) in <1 day, verify Igusa invariants over F_p and n|#Jac(C2). Gate: at least one pair glues to smooth genus-2 over F_p with timing <10ms.
(d) Kill: If Phi_3(j(E),Y) has no F_p root consistent with trivial E[3] Galois-stable subgroup structure (requires norm-3 class to be principal, which it is generator) failing gluing field-of-definition, or resulting C2 is singular/product of elliptic curves over F_p, kill.

*(dev row pending — muse refused the chunk; re-run on mythos after 2027-01-01)*

---

## Real-Multiplication GLV Compression

*id:* `g2-igusa-isogeny-graphs-fw2-5` - *angle:* `g2-igusa-isogeny-graphs-fw2` - *judge:* 4 (novelty 2, crazy 1, same_old 0, solid 1) - *tier:* muse

**(Replaces: relation walk)** (a) Mechanism: Choose $C$ in Brumer family $y^2=x^5+ax^3+bx$ with RM by $\mathcal O_{F}=\mathbb Z[(1+\sqrt5)/2]$. Endomorphism $\psi$ satisfies $\psi^2+\psi-1=0$, eigenvalue $\lambda\bmod n\approx\sqrt p$. GLV splits $kP=k_1P+k_2\psi(P)$ with $|k_i|\approx\sqrt n\approx46340$. Search space for relations collapses $\Omega(p^{2/3})\to\Omega(p^{1/3})$.

(b) Cost model:
| Stage | count | unit | total |
| GLV decompose $k$ (extended Eucldiean) | 1 | $40$ns | $40$ns |
| $\psi(P)$ via Cantor+Smith RM formulas | 1 | $350$ muls $=1.1\mu$s | $1.1\mu$s |
| Relation walk: $p^{2/3}\approx1.6$M$\times111$ms $=49$hr vs $p^{1/3}\approx1289$$\times1.1\mu$s $=1.4$ms walk + $1289\times12$ms logs $=15.5$s | — | exponent halved | $>10^3\times$ |
Requires $C$ ordinary with maximal RM order at $p$.

(c) Experiment: Build $C$ over $\mathbb F_p$ from Hilbert modular poly for $\mathbb Q(\sqrt5)$ ($p$ splits), verify $End(Jac(C))\supset \mathcal O_F$ via `Bisson` test and $\psi(P)$ characteristic poly mod $n$, benchmark $\psi(P)$ $10$k times. Gate: $\psi(P)$ median $<2\mu$s and GLV lattice determinant $=n$.

(d) Kill: If $F$-inert at $p$ (so $\psi$ not $\mathbb F_p$-rational) or RM Smith formulas need $>10\mu$s ($>3000$ muls) due to non-maximal order $238167291$ degree lower bound, compression lost and walk stays $\Omega(p^{2/3})$.

*(dev row pending — muse refused the chunk; re-run on mythos after 2027-01-01)*

---

## Kani (2,2)-Gluing Anti-Isometry Transfer E x E' -> Jac(C)

*id:* `g2-genus2-igusa-richelot-safe-1` - *angle:* `g2-genus2-igusa-richelot-safe` - *judge:* 4 (novelty 2, crazy 1, same_old 0, solid 1) - *tier:* muse

(a) Mechanism: For d=2, an anti-isometry of G= E[2] x E'[2] for the Weil pairing glues G to a genus-2 Jacobian via Kani-Rosenhain: Jac(C) is (2,2)-isogenous to E x E' with C: y^2 = f6 from Igusa-Clebsch invariants. This embeds DLP from E(Fp) into dim-2 divisor class group, replacing 1-dim x(P) summation relation with 2-dim Mumford divisor relation.
Replaces: group representation + factor base.

(b) Cost model at p=2^31, p~2.1e9:
Stage | count | cost | type
Invariant search for E' with #E'=n': 2000 trials | 2000*I2,I4,I6 compute | 40 us each =80 ms | constant-factor
Rosenhain reconstruction + Mestre check: 1 success | 5k Fp muls | ~25 us | constant-factor
Gluing isogeny evaluation (Richelot kernel): 1 | ~10k Fp muls | ~50 us | constant-factor
Jac divisor relation walk amortized | B=1536 on C | 110-150 ms per relation | same exponent as E walk

(c) Experiment: Enumerate 2000 quadratic twists E' with trace t' matching p+1-n' divisible by n, compute normalized Igusa (j1,j2,j3) for pair, run Mestre obstruction test (I10 nonzero square condition) via sage/pari. Measure: fraction with Mestre solvable and #Jac(C) = n * m. Gate: >0.5% solvable with smooth cofactor m <200.

(d) Kill: No C with solvable Mestre and #Jac divisible by n in 20000 pairs; or I10 test fails identically due to E[2](Fp) trivial forcing twist obstruction; or Jac relation slope not better than alpha=0.716.

*(dev row pending — muse refused the chunk; re-run on mythos after 2027-01-01)*

---

## Interval-Base Log Transfer to Genus-2 Divisor Support

*id:* `g2-genus2-igusa-richelot-safe-4` - *angle:* `g2-genus2-igusa-richelot-safe` - *judge:* 4 (novelty 2, crazy 1, same_old 0, solid 1) - *tier:* muse

(a) Mechanism: Current E benchmark has interval-base logs at ~12 ms each via small-interval BSGS. For C with Jac(C) (2,2)-isogenous to E x E', map interval [L,R] on E to degree-2 effective divisors D = (P)-inf + (Q)-inf on C via Kani pullback. Divisor addition on Jac is 2-dim, so smoothness test on supp(D) uses two x-coordinates instead of x(Pi)+x(Pj), changing decomposition probability from 1/B to ~1/B^{1/2}.
Replaces: factor base membership probe.

(b) Cost model:
E interval log: 1 | 12 ms | baseline
Pullback to Jac divisor: 1 | 2* divisor add ~2k Fp muls | ~10 us | constant-factor
Smoothness test on 2 coords (two degree-3 polys): 1 trial | ~2 us | vs x(Pi)+x(Pj) 5 us | constant-factor 0.4x
Overall relation slope predicted alpha' =0.55-0.60 if model holds vs measured 0.716 | exponent-level if true

(c) Experiment: Given explicit (2,2)-isogeny matrix on divisor classes, take 1000 random interval-base E points with known 12ms logs, pull back, factor divisor support polynomial f(x) degree 6, test B=1536 smoothness. Measure: smooth fraction vs E x(Pi)+x(Pj) control. Gate: >1.5x higher smooth fraction at same B.

(d) Kill: Pullback divisor support distribution is not uniform in Pic^0: image lies in proper Humbert surface H_4 (product locus) so smoothness not improved; or factorization cost 2x offsets gain, alpha' >=0.71 within noise.

**Experiment.** Using explicit (2,2)-Kani matrix E x E' to Jac(C), sample 1000 interval-log E points (12ms baseline), compute pullback divisors D, factor degree-6 support polynomial over Fp, test B=1536 smoothness vs control x(Pi)+x(Pj) and time per test
**Gates.** pullback <20us per divisor, smoothness fraction >=1.5x control at B=1536 p<0.01 binomial, factorization <5us, estimated alpha' <=0.60 vs 0.716
**Kill.** smooth ratio <1.2x with p>0.05 or alpha' >=0.70 within noise, or Humbert form H4 vanishes on >90% pullbacks proving image lies in product locus not uniform Pic0
**Proof requirements.** Theorem: pullback improves smoothness to B^{-1/2}. Obligations: (i) equidistribution of divisor supports in Jac, (ii) independence of two x-coordinates, (iii) pushforward preserves interval log. Tools: Weil bounds, Chebotarev, GRH. Hardest: (i) ruling out Humbert surface bias
**Proof status.** heuristic-plus-experiment-only

---

## Richelot (2,2)-isogeny superspecial walk as relation walk replacement

*id:* `g2-igusa-isogeny-graphs-safe-1` - *angle:* `g2-igusa-isogeny-graphs-safe` - *judge:* 4 (novelty 3, crazy 1, same_old 0, solid 0) - *tier:* muse

(a) Mechanism: Replace the E-walk on the 11596-cycle l=3 crater with walk on genus-2 superspecial Richelot graph G_2(p). Vertices = Jacobians J_C superspecial; edges = 15 distinct kernels of J[2] isotropic planes. The Jacobian group replaces the E factor base: relations are collected as isogeny steps J->J' via explicit Richelot-Cassels formulas in Igusa/Clebsch invariants, not point additions on E.
(b) Cost model at p=2^31: E walk 111 ms/relation vs generic 170 ms. Richelot step: [Stage: kernel enumeration] 15 subgroups, 4 sqrt in F_p ~ 15*120ns =1800ns; [Stage: codomain Igusa invariants (I2,I4,I6,I10)] 6 mults + 1 inversion ~ 400ns; [Stage: test superspecial/hyperelliptic membership] Igusa I10 !=0 + Mestre conic check ~300ns; Total ~2.5us/step. To replace relation walk need ~200 steps to randomize in G_2(p) (~p^3 vertices ~2^93, Ramanujan) vs ~800 E-steps/relation. Exponent-level: walk cost O(log p) vs O(p^{2/3}) index calculus.
(c) Experiment: Day-1 local: Enumerate all superspecial genus-2 curves over p=2^31-1 via Theta-null enumeration in Sage/magma (p small enough for p^3 scaling test on subset). Measure per Richelot step ns (cProfile) and graph regularity (15-reg) and second eigenvalue lambda_2 via power iteration on induced subgraph of 10k vertices. Gate: mean step <5us and lambda_2 <= 2*sqrt(14)/15 *1.1 and superspecial check <500ns.
(d) Kill: If per-step >10us at p=2^31 due to inversion/sqrt, or graph is disconnected into ~p components requiring p^{1/2} steps to mix, or >30% vertices are nonsuperspecial products requiring Humbert singular locus handling, kill - no gain over 111ms E-walk.

**Experiment.** Enumerate 10k superspecial Jacobians via Richelot-Cassels formulas in Sage, benchmark per step: 15 kernels via 4 sqrt, Igusa invariants via 1 inversion, Mestre check, compute mean step time and second eigenvalue lambda2 via power iteration
**Gates.** mean Richelot step <5us p50 <10us p95, 15-regular on >98% superspecial vertices, lambda2 <=0.69*1.1, superspecial check <500ns
**Kill.** mean step >10us or lambda2 >0.80 or graph disconnected into many components or >30% vertices are product I10=0 requiring singular handling, no gain over 111ms E-walk
**Proof requirements.** Theorem: Richelot superspecial graph is 15-regular Ramanujan mixing O(log p). Obligations: (i) superspecial classification, (ii) Ramanujan bound 2*sqrt14/15, (iii) O(1) Fp cost per step. Tools: automorphic forms, Pizer-Eichler, Weil. Hardest: (ii) explicit spectral gap at p=2^31-1
**Proof status.** heuristic-plus-experiment-only

---

## Quartic CM volcano geometry to beat Omega(p^{2/3}) index calculus floor

*id:* `g2-igusa-isogeny-graphs-safe-5` - *angle:* `g2-igusa-isogeny-graphs-safe` - *judge:* 4 (novelty 2, crazy 1, same_old 0, solid 1) - *tier:* muse

(a) Mechanism: Replace summation-polynomial index calculus floor. For genus-2 Jacobian, factor base size B=1536 corresponds to small Frobenius trace class group Cl(O_K) with K quartic CM (degree 4). Volcano depth = valuation of conductor at p, crater size = class number h_K. If h_K >>11596 and isogeny graph expands, relation slope alpha =0.716 improves to 0.5-0.6 due to larger horizontal search space.
(b) Cost model: [Stage: CM order construction] compute K = Q(pi) where pi = Frobenius of C, conductor f via Tate ~ 50us; [Stage: class number h_K via analytic class number formula] ~ 200us (one-time per isogeny class); [Stage: walk on crater of size h_K] per step 2.5us as in #1. Exponent-level: IC complexity O(p^{2-2/g}) for genus g=2 is O(p^{1}) worst, but volcano walk reduces to O(p^{1/2} / sqrt(h_K)).
(c) Experiment: Sample 100 genus-2 curves over p=2^31-1, compute L-polynomial via point count (p small brute force 2^31 in ~minutes with baby-step giant-step optimization). Compute quartic CM field discriminant and h_K with PARI. Gate: median h_K > 50000 and crater cycle length >11596.
(d) Kill: If typical h_K <5000 (volcano shallow, no gain) or >90% curves have non-maximal End(J) requiring ascending walk cost O(log_p(f)) >100 steps, or point count for p=2^31-1 exceeds 1-day budget due to no acceleration, kill.

*(dev row pending — muse refused the chunk; re-run on mythos after 2027-01-01)*

---

## Kummer surface Richelot spectral gap as factor base replacement

*id:* `g2-igusa-isogeny-graphs-safe-6` - *angle:* `g2-igusa-isogeny-graphs-safe` - *judge:* 4 (novelty 3, crazy 1, same_old 0, solid 0) - *tier:* muse

(a) Mechanism: Replace factor base B=1536 points on E with Kummer surface nodes: 16 nodes on K_C = J_C/±1 in P^3. Richelot graph is 15-regular Ramanujan with lambda_2 <= 2*sqrt(14)/15 ~0.498. Random walk mixes in O(log |V|) ~93 steps vs generic walk on E needs ~ n^{1/2} ~46340 steps. Relations are collisions on Kummer nodes, not divisor sums, bypassing summation polynomial Omega(p^{2/3}) lower bound.
(b) Cost model: [Stage: Kummer point mult] doubling on Kummer via Flynn-Smart doubling formulas 8 mults ~ 120ns vs Cantor 1500ns; [Stage: factor base membership] test if Kummer point lies on tropa (theta divisor) ~ 80ns vs interval-base log 12ms; [Stage: relation yield] expected 1 collision per sqrt(pi * B * |V|)/|V| ~ 1 per 2500 steps ~ 300us vs 111ms charged. Constant-factor 370x if spectral gap holds.
(c) Experiment: Build Richelot graph for p=2^31-1 truncated to 20k Kummer vertices; compute adjacency via explicit (2,2)-formulas (Bianchi-Gaudry) and measure second eigenvalue via Lanczos and collision time for factor base of 1536 Kummer nodes (nodes = 2-torsion images). Gate: mixing time <200 steps and collision time <1ms.
(d) Kill: If Kummer doubling is not compatible with Richelot isogeny (requires lifting to J), or spectral gap collapses due to product locus bottleneck (graph not Ramanujan, lambda_2 >0.9), or B=1536 too small for birthday bound on p^3-sized graph yielding collision rate <1e-4, kill.

Total pricing gate: No lead beats charged 111.19ms baseline unless per-step <5us and yield >1 relation per 500 steps.

*(dev row pending — muse refused the chunk; re-run on mythos after 2027-01-01)*

---

## Kani (n,n)-Gluing E×E → Jac(C) via Anti-Isometry

*id:* `g2-genus2-igusa-richelot-safe2-1` - *angle:* `g2-genus2-igusa-richelot-safe2` - *judge:* 4 (novelty 3, crazy 1, same_old 0, solid 0) - *tier:* muse

Replaces: group representation.

(a) Mechanism. For maximal isotropic G ⊂ E[n]×E[n] given by graph of anti-isometry ψ: E[n]→E[n], ψ* e_n = e_n^{-1}, the quotient (E×E)/G is a principally polarized abelian surface. For generic ψ it is Jac(C) for genus-2 C/F_p with (n,n)-isogeny φ: E×E → Jac(C). DLP on E embeds as P→[(P,0)] and transfers to Jac(C)[n] ≅ (Z/n)^2.

(b) Cost model at p=2^31-1, n≈p. Enumerate ψ up to Sp(2,Z/n) ≅ n choices up to Aut(E).

| Stage | Count | Unit | Total |
|---|---|---|---|
| Find ψ anti-isometric | O(n) candidates, filter by determinant -1 | ~0.5μs det check | ~1ms for 1536 samples |
| Theta nulls → Igusa J(C) | 1 per ψ | ~2·10^4 F_p mults ~ 40μs | 40μs |
| Mestre reconstruction | 1 per ψ | ~300 F_p invs ~ 25μs | 25μs |
| DLP transfer kernel | n^2 search if reducible | negligible | — |

Exterior cost is search, not per-relation. Exponent unchanged if density ≈1/p.

(c) Experiment. In Sage/magma: fix E/F_p, compute E[n] over extension F_{p^k} where k=|p mod n| (≈2-6). Sample 2000 random ψ ∈ GL2(Z/n) with det=-1 and Weil anti-isometry test ⟨ψ(P),ψ(Q)⟩=⟨P,Q⟩^{-1}. For each computable ψ, run analytic theta lift (or algebraic Kani formulas for n=3,5 small model) to J2,J4,J6,J10 mod p. Measure fraction with Mestre conic F_p-soluble. Gate: >1/1000 soluble → F_p-rational C exist.

(d) Kill. If soluble density < 1/p (≈5e-10) for n-prime or every soluble C is singular (J10=0) or Jac(C) ≅ E×E product polarization (Igusa χ10=0), no generic Jacobian receiver exists at this p; transfer reduces to product DLP with no dimension gain.

*(dev row pending — muse refused the chunk; re-run on mythos after 2027-01-01)*

---

## Frey-Kani (2,2)/(3,3)-gluing to genus 2 via Igusa

*id:* `g2-genus3-9-transfer-fw2-2` - *angle:* `g2-genus3-9-transfer-fw2` - *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1) - *tier:* muse

(a) Mechanism. E[3](F_p)=0 but E[3](\bar F_p) Galois-stable. Anti-isometry psi: E[3]->E'[3] for auxiliary E'/F_p gives principal polarization on (E x E')/Graph(psi) which is Jacobian of genus 2 C/F_p. Igusa invariants [I2,I4,I6,I10] of C computed from theta-nulls. Induced embedding i: E -> Jac(C) via (P -> (P,0)). Replaces group representation + descent.
(b) Cost model. Search space: ~p for E'. Transfer i: 1 E-add +1 Mumford compose ~0.8 µs. |Jac(C)(F_p)|~p^2~4.6e18, factor ~p. Factor-base coverage per trial (hyperelliptic g=2): p_s~(B/p)^2/2=2.6e-13. Need ~3.8e12 trials/relation; at 170ms baseline ~2e4 years/relation. Linear algebra for B=1536 ~1536^3/64 ~5e7 ops negligible vs relation search. vs E rho 4.6e4 ops: exponent-level ~1e8x.
(c) Experiment. Sage/Magma 1 day: walk horizontal 3-isogeny crater (11596-cycle, generator norm-3 class) to generate 5000 E' isogenous to E, for each compute genus-2 gluing via Bruinier-type formulas (if E[3] field <=F_{p^2}), compute Igusa and test if Jac(C)(F_p) has n| order via n*D test. Time Igusa construction, measure p_s on 5 surviving C with 2e5 divisor trials. Gate: gluing exists over F_p with p_s>1e-10.
(d) Kill. If zero gluings defined over F_p in crater sample, or measured p_s <1e-11, kill. q=2^31 large => hyperelliptic IC never beats rho per 4850 priced runs.

*(dev row pending — muse refused the chunk; re-run on mythos after 2027-01-01)*

---

## Richelot Volcano Surfing as Relation Factory

*id:* `g2-genus2-igusa-richelot-safe-2` - *angle:* `g2-genus2-igusa-richelot-safe` - *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1) - *tier:* muse

(a) Mechanism: The Richelot (2,2)-graph on supersingular/ordinary genus-2 Jacobians is a 15-regular expander. Starting from any Jac(C0) isogenous to E x E', walk 1-2 Richelot steps to generate ~225 distinct Jacobians with same Weil polynomial mod p. Enge-Gaudry relations collected on any node transfer via Richelot isogeny pullback to E-divisor relations.
Replaces: relation walk diversity.

(b) Cost model:
Richelot step (theta nulls to next Igusa): 1 step | ~20k Fp muls + 3 sqrt | ~120 us | constant-factor
Graph expansion 2 steps: ~225 nodes | 27 ms | constant-factor
Per-node factor base B=512-1536: per node | 111 ms baseline | constant-factor, exponent unchanged (still Omega(p^{2/3}) floor from summation poly)
Amortized yield: if 225 nodes share linear algebra, linear factor 225x at same p^{2-2/g} exponent

(c) Experiment: Take one found C0 from Lead 1, implement Smith Richelot formula (3 quadratic splittings) over Fp, BFS depth 2, count distinct Igusa invariants and Jacobian orders via point count with 2-3 day seec. Gate: >30 distinct Fp-rational Jacobians with B-smooth divisor yield >1.2x single-node yield.

(d) Kill: Richelot graph collapses over Fp due to E[2] trivial => only 3 instead of 15 outgoing edges rational; or all neighbors have I10=0 (singular) at p=2^31-1 density; or Enge-Gaudry per-node cost dominates and no expander speedup.

*(dev row pending — muse refused the chunk; re-run on mythos after 2027-01-01)*

---

## Igusa Modular Correspondence (l,l)-Isogeny via l=3,5 Theta

*id:* `g2-genus2-igusa-richelot-safe-3` - *angle:* `g2-genus2-igusa-richelot-safe` - *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1) - *tier:* muse

(a) Mechanism: Lubicz-Robert theta-coordinate (l,l)-isogeny gives explicit map from Igusa invariants (J2,J4,J6,J10) via genus-2 modular polynomials Phi_l^Igusa. A correspondence phi: S_l -> M2 x M2 parameterizes (3,3) or (5,5) isogenies between Jacobians, generalizing elliptic modular polynomial. If E embeds via gluing, composition gives (3,3)-step that preserves n-torsion.
Replaces: isogeny traversal for descent, instead of horizontal 3-isogeny crater on E alone.

(b) Cost model:
Phi_3 Igusa evaluation: 1 | Phi size ~4MB, 10k monos | ~8 ms | constant-factor
Theta isogeny evaluation (l=3): 1 | O(l^2)=9 theta ops ~30k Fp muls | ~150 us | constant-factor
(l,l)-walk length k: k steps => k*150 us + k*8 ms for modular root finding
Relation prospect: exponent unchanged, constant 2-3x vs E 3-isogeny (111 ms) unless l-smoothness gives better smoothness prob.

(c) Experiment: Implement Streng/Bruin-Smith Phi_3 truncation for j= Igusa(C), solve Phi_3(j, j')=0 over Fp at p=2^31-1 using Sage's modular polynomials for genus 2 (downloaded dataset). Measure: time to find one l=3 neighbor j' rational over Fp. Gate: root found in <50 ms and corresponding C' reconstructable via Mestre.

(d) Kill: No Fp-rational root for l=3,5 on tested C due to 3 nmid n and class group 11596 forbidding rational (l,l)-kernel; or Phi_l discriminant zero at p=2^31-1 requiring extension field >Fp^2 making cost >1 sec.

**Experiment.** Fix 100 random hyperelliptic C/Fp compute Igusa invariants J, load Streng Phi_3 dataset mod p, evaluate Phi_3(J,Y) as univariate degree <=40, factor via Cantor-Zassenhaus, time root finding, attempt Mestre reconstruction for each Fp-rational root over 100 trials
**Gates.** mean Phi_3 evaluation <8ms, root-finding <50ms, >10% trials have >=1 Fp-rational root, Mestre reconstruction succeeds <20ms
**Kill.** zero Fp-rational roots in >95% trials or discriminant zero requiring extension degree >2 or mean time >500ms, indicating (3,3)-kernel not rational when 3 coprime to n=2147487637
**Proof requirements.** Theorem: theta (3,3)-isogeny preserves n-torsion via gluing. Obligations: (i) Phi_3 flat correspondence (Chai-Oort), (ii) kernel rationality via theta nulls, (iii) Igusa reconstruction exists when I10!=0. Tools: Arakelov theory, Mumford theta. Hardest: (iii) existence of Fp-rational C'
**Proof status.** heuristic-plus-experiment-only

---

## Igusa modular polynomials Phi_{l}^{(2)} crater vs product locus

*id:* `g2-igusa-isogeny-graphs-safe-2` - *angle:* `g2-igusa-isogeny-graphs-safe` - *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1) - *tier:* muse

(a) Mechanism: Replaces membership probe. Genus-2 analogue of Phi_3 11596-cycle: compute Humbert modular polynomial H_l(I2,I4,I6,I10; Y) parametrizing (l,l)-isogenies. Root structure over F_p classifies horizontal/vertical steps in 4D quartic-CM volcano, distinguishing Jacobian vs E x E' product vertices (I10=0). Relation collection restricted to Igusa crater where End(J) is maximal order in quartic CM field.
(b) Cost model: [Stage: evaluate H_3 at J] polynomial degree ~ (l^3+l^2+l+1)=40 for l=3, 4 variables degree ~30, evaluation ~40k F_p mults ~ 8us; [Stage: root finding over F_p] degree 40 univariate after specialization ~ Cantor-Zassenhaus ~ 15us; [Stage: crater membership (is horizontal)] gcd with derivative test ~1us. Total probe ~24us vs interval-base log 12ms, but one-time per J. Replaces E[2] trivial test.
(c) Experiment: Compute H_2 and H_3 for genus 2 via Gruenewald package for p=2^31-1 specialization (use precomputed Q-coefficients mod p). For 1000 random Jacobians from Step 1, measure root count distribution (expected 0,1,2,15) and time/eval. Gate: >80% have 0 or 15 roots matching regular graph and eval <30us.
(d) Kill: If H_l coefficient explosion makes evaluation >100us at l=3, or root structure is always 0/1 (no crater, all descending to products), or I10 vanishes identically on whole isogeny class, kill - no horizontal cycle to walk.

**Experiment.** Load precomputed Humbert H2 H3 coefficients mod p, specialize at 1000 random Jacobians, evaluate degree-40 univariate, factor via Cantor-Zassenhaus, measure eval time root count distribution and derivative gcd for horizontal vs descending classification
**Gates.** H3 eval <30us mean, root-finding <20us, >80% vertices show 0 or 15 roots matching regular, derivative test accuracy >95%
**Kill.** eval >100us due to coefficient explosion or root counts always 0 or 1 or I10 identically zero indicating collapse to product locus, no horizontal crater cycle exists
**Proof requirements.** Theorem: H_l degree l^3+l^2+l+1 classifies (l,l)-horizontal crater. Obligations: (i) Humbert modular interpretation, (ii) CM lifting, (iii) derivative test distinguishes horizontal. Tools: Bruinier-Burgos, p-adic lifting. Hardest: (i) explicit H3 construction with bounded coefficients
**Proof status.** provable-with-effort

---

## Richelot (2,2) Splitting Walk to E×E′

*id:* `g2-genus2-igusa-richelot-safe2-2` - *angle:* `g2-genus2-igusa-richelot-safe2` - *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1) - *tier:* muse

Replaces: descent / factor base.

(a) Mechanism. Start from any Jac(C) obtained above. Richelot (2,2)-isogeny corresponds to partition of 6 Weierstrass points into 3 quadratics. Iterating gives Richelot graph 15-regular expander. A vertex where C is splitting, i.e., Jac(C) is (2,2)-isogenous to E1×E2, gives trivial DLP reduction to elliptic factors. Search for splitting neighbours of glued Jacobian.

(b) Cost model.

| Stage | Count | Unit | Total |
|---|---|---|---|
| Richelot step from Mumford | 15 per vertex | ~120 F_p mults + 1 sqrt ~ 0.8μs | 0.8μs/edge |
| Test splitting: J10·Clebsch | 1 per vertex | Igusa absolute invariants ~2μs | 2μs |
| Walk depth d=6 | 15^6≈11M worst, sample 10k | ~8ms for 10k | 8ms |

Constant-factor vs. generic rho. No exponent improvement unless splitting encountered in O(1) steps.

(c) Experiment. Construct one known glued C (or any genus-2 with p≈2^31). Implement Dolgachev-Lehavi Richelot formulas in F_p (Mumford → Rosenhain → new curve). BFS to depth 5, compute Igusa invariants and classify splitting via Igusa-Clebsch invariant Q: Q=0 ⇔ (2,2)-split. Measure splitting hit rate. Gate: ≥1 splitting Jacobian within depth ≤4 from random start.

(d) Kill. If 0 hits in 50k random Richelot vertices at this p, expander not hitting elliptic-product locus (Codim 1 in M2, density ≈1/p); walk cannot replace divisor factor base.

*(dev row pending — muse refused the chunk; re-run on mythos after 2027-01-01)*

---

## (l,l)-Theta Isogeny Surfing via Lubicz–Robert

*id:* `g2-genus2-igusa-richelot-safe2-3` - *angle:* `g2-genus2-igusa-richelot-safe2` - *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1) - *tier:* muse

Replaces: relation walk (isogeny volcano traversal).

(a) Mechanism. For l=3,5 (l∤p), (l,l)-isogenies between Jacobians are computed via level-2/4 theta coordinates with Lubicz-Robert O(l^2) formulas. This navigates the genus-2 isogeny volcano in Igusa coordinates without modular polynomials, targeting Jacobians whose #Jac(C)=p^2+O(p) has n-smooth order (so index calculus factor base smooth).

(b) Cost model.

| Stage | Count | Unit | Total |
|---|---|---|---|
| Theta null setup | 1 | ~5000 F_p mults ~10μs | 10μs |
| (3,3) step | 1 | O(9) theta ops ~30μs | 30μs |
| (5,5) step | 1 | O(25) theta ops ~80μs | 80μs |
| Order test (point count) | 1 | Schoof-Pila for g=2 p≈2^31 ~5ms with naive | 5ms dominating |

Walk cost negligible vs. point counting. Yield only if smooth-order density beats elliptic.

(c) Experiment. Take single Jac(C)/F_p, implement theta (3,3) step using existing theta library (avoids Magma cloud). Compute 40 distinct (3,3)-neighbours, point-count with naive p≈2^31 (Sage's genus2 point count) and factor #Jac. Measure B=1536-smooth cofactor frequency. Gate: ≥1/40 neighbours have #Jac B-smooth up to factor n (i.e., #Jac/n is B-smooth).

(d) Kill. If all #Jac have large prime factor >10^6 (≈>B) — generic for random abelian surface, density ≈exp(-u log u) — then volcano surfing does not create better relation source than elliptic walk; theta cost irrelevant.

*(dev row pending — muse refused the chunk; re-run on mythos after 2027-01-01)*
