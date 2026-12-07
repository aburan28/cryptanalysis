# math_leads — genus 2-9 / Igusa / isogeny round (2026-12-07 20:39 UTC, mythos re-judged)

Generated on muse-spark-open (mythos WIF was quota-capped), then RE-JUDGED
and RE-DEVELOPED on mythos-5-1/5-2 after the budget refresh: the muse judge's
18 keeps narrowed to 9 authoritative mythos keeps, each with a full dev row.
Proposals only [pcc:unverified]; no speed claim.

---

## Interval-Base Log Transfer to Genus-2 Divisor Support

*id:* `g2-genus2-igusa-richelot-safe-4` - *angle:* `g2-genus2-igusa-richelot-safe` - *judge:* 5 (novelty 3, crazy 1, same_old 0, solid 1) - *tier:* mythos

(a) Mechanism: Current E benchmark has interval-base logs at ~12 ms each via small-interval BSGS. For C with Jac(C) (2,2)-isogenous to E x E', map interval [L,R] on E to degree-2 effective divisors D = (P)-inf + (Q)-inf on C via Kani pullback. Divisor addition on Jac is 2-dim, so smoothness test on supp(D) uses two x-coordinates instead of x(Pi)+x(Pj), changing decomposition probability from 1/B to ~1/B^{1/2}.
Replaces: factor base membership probe.

(b) Cost model:
E interval log: 1 | 12 ms | baseline
Pullback to Jac divisor: 1 | 2* divisor add ~2k Fp muls | ~10 us | constant-factor
Smoothness test on 2 coords (two degree-3 polys): 1 trial | ~2 us | vs x(Pi)+x(Pj) 5 us | constant-factor 0.4x
Overall relation slope predicted alpha' =0.55-0.60 if model holds vs measured 0.716 | exponent-level if true

(c) Experiment: Given explicit (2,2)-isogeny matrix on divisor classes, take 1000 random interval-base E points with known 12ms logs, pull back, factor divisor support polynomial f(x) degree 6, test B=1536 smoothness. Measure: smooth fraction vs E x(Pi)+x(Pj) control. Gate: >1.5x higher smooth fraction at same B.

(d) Kill: Pullback divisor support distribution is not uniform in Pic^0: image lies in proper Humbert surface H_4 (product locus) so smoothness not improved; or factorization cost 2x offsets gain, alpha' >=0.71 within noise.

**Experiment.** Scale model: six primes p'∈[2^11,2^15], curves E' with odd order, HLP-glued C' with Jac(C')~E'×E''; exhaustively enumerate reduced divisors of Jac(C')(F_p'), count those whose Mumford u(x) splits with both roots in [1,B'], B'=⌈p'^0.72⌉; compare with #{P∈E'(F_p'): x(P)≤B'}/#E'(F_p'). Fit the exponent of the density ratio in p'.
**Gates.** ratio (Jac smooth density)/(E density) ≥1.5 at all six primes | fitted exponent of the ratio in p' ≥0, i.e. not decaying like B'/p' | pullback divisors equidistributed in Jac(C')(F_p'): chi-square over 50 bins, p-value >0.01 | at p=2^31−1, 10k pullbacks: ≥1 divisor with both support x-coordinates <1536
**Kill.** Ratio ≈2B'/p' (decaying) at all six primes. Predicted: reduced divisors with both support points over a set of size B number ≤2B^2+2B among ≈p^2 classes, density O(B^2/p^2) ≪ B/p; at B=1536, p=2^31−1 this is ~10^{-12}, so zero smooth pullbacks in 10k.
**Proof requirements.** Negative theorem: the number of reduced degree-≤2 divisors on C/F_p with support x-coordinates in S, |S|=B, is ≤2B^2+2B while #Jac(C)(F_p)≈p^2; smooth density is O(B^2/p^2) versus Θ(B/p) on E. Tools: Mumford representation counting, Weil bounds. Equidistribution of pullbacks cannot evade the bound. Hardest: nothing; the claimed 1/B^{1/2} has no derivation.
**Proof status.** provable-now

---

## Humbert Surface Factor Base in Igusa Space

*id:* `g2-igusa-isogeny-graphs-fw2-2` - *angle:* `g2-igusa-isogeny-graphs-fw2` - *judge:* 4 (novelty 2, crazy 1, same_old 0, solid 1) - *tier:* mythos

**(Replaces: factor base)** (a) Mechanism: Define $B_I=\{(J_1,J_2,J_3)\in\mathbb F_p^3: wht(J)<B\}$ with weighted height. Relation is collision $H_{3,3}(J,J')=0$ where $H_{3,3}$ is Gundlach-Rudloff/Siegel modular ideal for $(3,3)$-isogenies (genus-2 analogue of $\Phi_3$). Membership probe is evaluation of $\Psi_{3,3}$ polynomials, no divisor reduction.

(b) Cost model:
| Stage | count | unit | total |
| Precompute $\Psi_{3,3}$ ($J_1$-degree $40$, $J_2$-degree $20$) | 1 | $\approx 12$MB | cache |
| Probe $H_{3,3}(J,J')=0$ | 1 | $\approx 800$ muls $=2.6\mu$s | $2.6\mu$s |
| Enge-Gaudry divisor smooth test on $Jac$ | 1 | $\approx 1500$ muls $=4.8\mu$s + Cantor | $>5\mu$s |
Exponent still $\Omega(p^{2/3})\approx1.6$M probes, but $0.54\times$ constant and probe parallelizable as polynomial evaluation.

(c) Experiment: Import `sieving`/`struc` genus-2 modular polynomials from Milio-Robert, evaluate $10$k random $J$ in $\mathbb F_p$ via NTL/FLINT, time median eval. Gate: median $<5\mu$s and memory $<32$MB L3.

(d) Kill: If median $>20\mu$s or polynomial coefficients cause $>100$ns extra L3 miss, constant win erased vs $111$ms pipeline; if $\Psi_{3,3}$ vanishes identically on our ordinary locus due to $3\nmid n$ Galois-stable kernel condition, factor base empty.

**Experiment.** Obtain Milio–Robert Siegel modular polynomials (ℓ=2 in Igusa invariants, ℓ=3 if downloadable) reduced mod p; measure file size and median evaluation time at 10k random (J1,J2,J3) with FLINT. In parallel, write the explicit derivation turning a root of H_{3,3}(J,J')=0 into a linear relation among discrete logs in one fixed group Jac(C)(F_p).
**Gates.** reduced ℓ=3 polynomial fits in ≤32 MB (published sizes suggest GB-scale) | median evaluation <5 µs with coefficients L3-resident | derivation yields a relation inside a single order-n subgroup without evaluating the (3,3)-isogeny on divisors (≥1500 muls) | relation matrix from 100 synthetic collisions has rank ≥50
**Kill.** No derivation produces a group relation from an isogeny-graph collision (H_{3,3}=0 relates isomorphism classes of Jacobians, not elements of one group), or reduced ℓ=3 polynomial exceeds 32 MB, or median evaluation >20 µs.
**Proof requirements.** Theorem needed: a map from (3,3)-isogenous pairs (J,J') to linear relations among logs in a fixed order-n subgroup with relation density ≥1/B. Tools: Siegel modular polynomials (Milio–Robert), explicit isogeny evaluation (Cosset–Robert) for transport of elements. Hardest and currently unmet: the collision-to-relation map; the mechanism conflates isogeny-graph walks with index calculus.
**Proof status.** heuristic-plus-experiment-only

---

## Hurwitz space param + trigonal covers as descent replacement

*id:* `g2-igusa-isogeny-graphs-safe-4` - *angle:* `g2-igusa-isogeny-graphs-safe` - *judge:* 4 (novelty 2, crazy 1, same_old 0, solid 1) - *tier:* mythos

(a) Mechanism: Replace Prym/determinantal transfer with explicit Hurwitz space H_{2,l} parametrizing genus-2 covers C->P^1 degree l branched at Igusa coordinates. A relation on J_C pulls back to divisor relation on Hurwitz curve; descent from E relation to genus-2 relation is fiber of H->M2. This replaces E[3] trivial kernel issue (Galois-stable not rational) by working with full J[3] isotropic planes over F_p.
(b) Cost model: [Stage: Hurwitz param solve] solve conic for trigonal model y^3 = f(x) with f degree 4, ~2k F_p ops ~ 2us; [Stage: lift divisor to J_C] Cantor addition ~ 1.5us; [Stage: check F_p rationality of kernel plane] determinant of Weil pairing ~ 800ns. Total descent ~4.3us per attempted transfer vs prior two-cover descent >1ms.
(c) Experiment: For l=3, construct 500 random genus-2 curves with (3,3)-split via Brumer-Kramer formulas; test if J[3] plane is F_p-rational despite E[3] trivial, count Hurwitz fibers. Measure ns for cover construction. Gate: >30% of Jacobians have rational (3,3)-kernel and construction <5us.
(d) Kill: If no F_p-rational isotropic plane exists when E[3] trivial (implies all genus-2 J[3] kernels require F_{p^2}), or Hurwitz space is reducible and generic fiber genus >5 making discrete log transfer lossy, kill.

**Experiment.** For l=3, with E and 500 random E' over F_p having E'[3] Galois-module anti-isometric to E[3], build genus-2 C with J_C (3,3)-isogenous to E×E' via Bröker-Howe-Lauter-Stevenhagen/Brumer-Kramer formulas; record whether the gluing kernel is F_p-rational (Galois-stable), construction time, and whether a trigonal y^3=f(x) model exists over F_p.
**Gates.** >30% of 500 trials produce F_p-rational genus-2 C with Galois-stable isotropic plane | construction median <5 us (Magma/Sage timing scaled to C) | transfer verified: 50 random E-relations pull back to correct J_C relations (100% agreement) | resulting genus-2 index calculus relation cost < 111 ms charged (must beat p^{2/3} ~ 2^{21} vs sqrt(n) ~ 2^{15.5})
**Kill.** 0 of 500 Galois-stable planes when E[3](F_p) trivial, or Hurwitz fiber generically has genus >5, or genus-2 index calculus on J_C (O(p^{2/3}) relations) costs more per relation than 111 ms — expected, since transfer to genus 2 raises, not lowers, the exponent.
**Proof requirements.** Theorem: given E, E' over F_p with Galois anti-isometry E[3]≅E'[3], there is a genus-2 curve C/F_p with J_C→E×E' a (3,3)-isogeny whose kernel is Galois-stable (Kani, Frey-Kani). Obligations: existence of anti-isometry when E[3](F_p) trivial (mod-3 Galois representation count), rationality of C (not just J_C), descent map cost. Hardest: counting rational gluings; complexity gain has no tool.
**Proof status.** provable-with-effort

---

## Quartic CM volcano geometry to beat Omega(p^{2/3}) index calculus floor

*id:* `g2-igusa-isogeny-graphs-safe-5` - *angle:* `g2-igusa-isogeny-graphs-safe` - *judge:* 4 (novelty 2, crazy 1, same_old 0, solid 1) - *tier:* mythos

(a) Mechanism: Replace summation-polynomial index calculus floor. For genus-2 Jacobian, factor base size B=1536 corresponds to small Frobenius trace class group Cl(O_K) with K quartic CM (degree 4). Volcano depth = valuation of conductor at p, crater size = class number h_K. If h_K >>11596 and isogeny graph expands, relation slope alpha =0.716 improves to 0.5-0.6 due to larger horizontal search space.
(b) Cost model: [Stage: CM order construction] compute K = Q(pi) where pi = Frobenius of C, conductor f via Tate ~ 50us; [Stage: class number h_K via analytic class number formula] ~ 200us (one-time per isogeny class); [Stage: walk on crater of size h_K] per step 2.5us as in #1. Exponent-level: IC complexity O(p^{2-2/g}) for genus g=2 is O(p^{1}) worst, but volcano walk reduces to O(p^{1/2} / sqrt(h_K)).
(c) Experiment: Sample 100 genus-2 curves over p=2^31-1, compute L-polynomial via point count (p small brute force 2^31 in ~minutes with baby-step giant-step optimization). Compute quartic CM field discriminant and h_K with PARI. Gate: median h_K > 50000 and crater cycle length >11596.
(d) Kill: If typical h_K <5000 (volcano shallow, no gain) or >90% curves have non-maximal End(J) requiring ascending walk cost O(log_p(f)) >100 steps, or point count for p=2^31-1 exceeds 1-day budget due to no acceleration, kill.

**Experiment.** Sample 100 genus-2 curves over F_p; compute #C(F_p) by brute force (2^31 ops, minutes in C), then #J(F_p) by BSGS in the Weil interval (~2^17 ops), recover L-polynomial; PARI bnfinit for K=Q(pi), h_K, conductor of Z[pi,pi-bar]; then run a 1000-step crater walk and count any derived relations among E points.
**Gates.** median h_K > 50000 and >=1 crater cycle length > 11596 confirmed by walk | >=90% of curves have End(J) maximal or ascending walk <100 steps | the 1000-step walk yields >=2 verified relations among factor-base points of E (per-step <5 us, >1 relation per 500 steps) | explicit map crater-vertex -> E-relation written down and checked on 10 instances
**Kill.** median h_K < 5000, or ascending cost >100 steps on >90% of curves, or — decisive — the 1000-step crater walk yields 0 relations among E points, confirming h_K has no mechanism to reduce the sqrt(n) exponent; also kill if point counting exceeds 1 day.
**Proof requirements.** Theorem-shaped claim: DLP on E(F_p) of order n reduces to a walk of O(sqrt(n)/sqrt(h_K)) steps on the crater of Cl(O_K), K quartic CM. Obligations: a map from crater vertices (isomorphism classes of J) to linear relations in E(F_p) (no known tool), expander bound on crater (false: crater is a cycle), class number lower bound (Brauer-Siegel, ineffective). Hardest: the map does not exist in current theory.
**Proof status.** heuristic-plus-experiment-only

---

## Product-Glued Richelot Double Walk

*id:* `g2-igusa-isogeny-graphs-fw2-1` - *angle:* `g2-igusa-isogeny-graphs-fw2` - *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1) - *tier:* mythos

**(Replaces: relation walk)** (a) Mechanism: For $E_i,E_j$ in the 11596-crater, form $C_{ij}: y^2 = h_i(x)h_j(x)$ with $h_i,h_j$ cubics defining $E_i,E_j$ after Howe gluing. Then $Jac(C_{ij})$ is $(2,2)$-isogenous to $E_i\times E_j$. A Richelot $(2,2)$-isogeny $Jac(C_{ij})\to Jac(C_{i+1,j+1})$ is simultaneous $3$-isogeny on both factors. The genus-2 crater is $(C_{11596}\times C_{11596})/\iota$, size $\approx 67$M.

(b) Cost model at $p=2^{31}-1$, Mersenne mul $\approx 3.2$ns:
| Stage | count | unit | total |
| Build $C_{ij}$ from $j(E_i),j(E_j)$ Mestre | 1 | $\approx 2500$ muls $=8.0\mu$s | $8.0\mu$s amort. 1/100 walks |
| Richelot step via Bolza $I_2,I_4,I_6,I_{10}$ | 1 | $\approx 180$ muls $=576$ns | $576$ns |
| Extract $j(E_{i+1}),j(E_{j+1})$ + 2$\times$ interval log | 2 | $12$ms | $24$ms |
Generic $E$ walk pipeline $111$ms/relation. Here $2$ relations / $\approx 24.001$ms $=12$ms/relation $\approx 9.2\times$ constant-factor win if step overhead negligible.

(c) Experiment: Sage+MAGMA day: sample $500$ random pairs $(i,j)$ in crater, Mestre reconstruct $C_{ij}$ over $\mathbb{F}_p$, test $Jac(C_{ij})$ split via Igusa $\to$ elliptic product via `genus2reduction`. Measure Richelot step median with Criterion.rs on laptop. Gate: $>30\%$ gluing yields split Jacobian and median Richelot $<2\mu$s.

(d) Kill: If split rate $<5\%$ (ordinarily $E[2](\mathbb F_p)=0$ blocks rational gluing polynomial with $\mathbb F_p$-rational roots) or median step $>10\mu$s, no doubling.

**Experiment.** HLP-glue 200 crater pairs (E_i,E_j) along the Frobenius-equivariant E_i[2]->E_j[2] isomorphism (cubics irreducible: compute in F_{p^3}, descend to F_p); from each Jac(C_ij) enumerate all 15 Richelot neighbours to depth 6; at every product node E'xE'' record j(E'),j(E'') and compare with {j_i,j_j}; time Richelot steps with Criterion.
**Gates.** ≥95% of pairs give an F_p-rational C_ij (module isomorphism exists via the 3-isogeny chain, Kani excludes products since E_i≇E_j) | ≥1 product node with j(E') ∉ {j_i,j_j} among ≥2000 rational Richelot steps | median Richelot step <2 µs, Mestre/HLP build <10 µs | any new j lies on the 3-crater within distance 3 of i or j
**Kill.** Zero product nodes with a new j-invariant across ≥2000 rational Richelot steps. Predicted certain: a (2,2)-isogeny has degree 4 and cannot induce 3-isogenies; n odd forces every F_p-rational 2-power isogeny from E_i to be [2^m], so all elliptic factors reached are ≅E_i or E_j.
**Proof requirements.** Negative theorem: if #E(F_p) is odd, every F_p-rational 2^k-isogeny from E has kernel E[2^m]; hence each product node reached by rational Richelot walks from (E_i×E_j)/Γ_ψ is ≅E_i×E_j (Kani's criterion identifies product nodes). Obligations: Galois-stable 2-subgroups (elementary), Kani. Hardest: none; the '(2,2)=simultaneous 3-isogeny' claim fails on degree (4≠9).
**Proof status.** provable-now

---

## Hurwitz Bielliptic Descent to Genus 2

*id:* `g2-igusa-isogeny-graphs-fw2-4` - *angle:* `g2-igusa-isogeny-graphs-fw2` - *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1) - *tier:* mythos

**(Replaces: descent)** (a) Mechanism: Hurwitz space $\mathcal H_{E,3}$ parametrizes degree-3 covers $\phi:C\to E$ with $C$ genus 2, Prym isogenous to $E$. Fiber $C$ given by bielliptic $y^2=(x^2-u)(x^4+ax^2+b)$ with elliptic quotient. Then $\phi^*:E(\mathbb F_p)\to Jac(C)(\mathbb F_p)$ transfers synthetic benchmark scalar to $Jac(C)$ where $12$ms interval logs are already priced.

(b) Cost model:
| Stage | count | unit | total |
| Enumerate bielliptic $C(a,b,u)$ | $1$ | $\approx 4000$ muls incl. Igusa $=12.8\mu$s | $12.8\mu$s/try |
| Test $Prym(C)=E$ via trace ($|C(\mathbb F_p)|=p+1-t_{Prym}-t_E$) | $1$ | point count via naive $p=2^{31}-1$ impossible; use Igusa$\to$Euler factor via `hypellfrob` $\approx 4$ms | $4$ms filtered |
| Expected hits density $\approx 1/11596$ (Chebotarev for $Sp_4(\mathbb F_3)$ isotropic) | $\approx 2\times 10^6$ tries | $\approx 25$s + $8000$s filtered | one-time |
After hit: DLP transfer cost $=12$ms per log vs $111$ms direct.

(c) Experiment: Day run: enumerate $500$k bielliptic curves over $p$, compute Igusa invariants, test splitting $Jac(C)\sim E'\times E''$ and $t_{E'}=t_E$ (Frobenius trace match) as proxy for $Prym=E$. Gate: $\ge 1$ hit with $t$-match in $500$k and `hypellfrob` confirms isogeny.

(d) Kill: If $0$ hits in $5$M tries, or $E[2](\mathbb F_p)=0$ forces no $\mathbb F_p$-rational bielliptic involution ($>90\%$ reconstructions need $\mathbb F_{p^2}$), descent never lands in $\mathbb F_p$.

**Experiment.** Before any Hurwitz enumeration: for 1000 random (u,a,b)∈F_p^3 with (x^2−u)(x^4+ax^2+b) squarefree, form both quotients y^2=(t−u)(t^2+at+b) and y^2=t(t−u)(t^2+at+b); record #E_q(F_p) mod 2 via rational 2-torsion, full order via Sage for 100 of them; compare with n=2147487637.
**Gates.** ≥1 quotient with odd group order (necessary for F_p-isogeny to E, n odd) | ≥1 quotient with trace t_E among 500k samples (claimed density ~1/11596) | hypellfrob confirms Jac(C)~E×E' for any hit | DLP transfer cost on Jac(C)(F_p) measured <12 ms per log, not asserted
**Kill.** Every quotient has a rational 2-torsion point (t=u or t=0), hence even order ≠ n: zero hits for any sample size; certain for the stated family. Also these are degree-2 covers, not the degree-3 Hurwitz covers in the title.
**Proof requirements.** Negative lemma (provable): quotients of y^2=f(x^2) by the bielliptic involution carry rational 2-torsion, so are never F_p-isogenous to E with odd n. A positive version needs Frey–Kani degree-3 covers via (3,3)-gluing of crater curves AND a DLP method on Jac(C)(F_p), order ≈p^2, beating rho on E(F_p); hardest: the latter, no known tool.
**Proof status.** provable-now

---

## Theta-constant isogeny-compatible coordinates as group representation replacement

*id:* `g2-igusa-isogeny-graphs-safe-3` - *angle:* `g2-igusa-isogeny-graphs-safe` - *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1) - *tier:* mythos

(a) Mechanism: Replace Igusa invariant representation with level-2 theta constants theta_m(J) in P^9 (Mumford). Richelot (2,2)-isogeny becomes linear Hadamard transform theta' = H(theta) - no inversion, compatible with duplication. This is genus-2 Kummer K_J = J/{+/-1} representation where factor base B=1536 becomes 2-torsion theta divisors.
(b) Cost model: [Stage: Igusa->theta conversion] Thomae formulas 4 sqrts ~ 500ns (one-time); [Stage: Richelot step in theta] 16 additions + 4 mults ~ 60ns vs 2500ns in Igusa; [Stage: back-conversion for relation output] 10 mults ~ 200ns amortized. Constant-factor 25-40x speedup per step; exponent unchanged but brings walk below rho baseline 170ms.
(c) Experiment: Implement Dupont 2008 theta-isogeny formulas in Python/flint for p=2^31-1. Benchmark 10k random Richelot steps theta vs Igusa, measure ns and numerical stability (theta null vanishing = product locus). Gate: theta step <100ns median and <5% product failures.
(d) Kill: If theta-Hadamard requires lifting to F_{p^2} for >20% of steps (bad theta characteristic), or conversion cost dominates walk due to 4 sqrt per vertex, kill - representation change not priced.

**Experiment.** In Python/flint over F_p, p=2^31-1: take 200 genus-2 curves (Rosenhain form, full rational 2-torsion), convert to level-2 theta nulls via Thomae (4 sqrt), run 10k Richelot steps as Hadamard+squaring, back-convert via Igusa; compare against 10k Igusa-coordinate Richelot steps; log ns/step, F_{p^2} lifts, theta-null vanishings.
**Gates.** theta step median <100 ns, Igusa step median measured >1500 ns (ratio >=15x) | fraction of steps needing F_{p^2} square roots <20% of 10k | product-locus (vanishing theta null) failures <5% | Thomae+back-conversion <1 us per vertex, <10% of walk time at 100 steps/vertex | round-trip theta->Igusa->theta exact on 100% of 200 curves
**Kill.** F_{p^2} lifts >20% of steps, or step median >=100 ns, or conversion cost >=10% of walk time; also kill if the 25-40x constant factor cannot be shown to close the 10^3x per-step yield bar (it only rescales 111 ms, never yield).
**Proof requirements.** Theorem: for a genus-2 Jacobian over F_p with J[2] rational, the Hadamard map on level-2 theta nulls computes the (2,2)-isogenous theta nulls over F_p with explicit square-root ambiguity. Obligations: Thomae over finite fields (Mumford, Cosset), sign/rationality of sqrts via quadratic characters of Rosenhain differences, product-locus characterization (Dupont). Hardest: rationality of theta nulls without extension.
**Proof status.** provable-with-effort

---

## Kummer surface Richelot spectral gap as factor base replacement

*id:* `g2-igusa-isogeny-graphs-safe-6` - *angle:* `g2-igusa-isogeny-graphs-safe` - *judge:* 3 (novelty 2, crazy 1, same_old 0, solid 0) - *tier:* mythos

(a) Mechanism: Replace factor base B=1536 points on E with Kummer surface nodes: 16 nodes on K_C = J_C/±1 in P^3. Richelot graph is 15-regular Ramanujan with lambda_2 <= 2*sqrt(14)/15 ~0.498. Random walk mixes in O(log |V|) ~93 steps vs generic walk on E needs ~ n^{1/2} ~46340 steps. Relations are collisions on Kummer nodes, not divisor sums, bypassing summation polynomial Omega(p^{2/3}) lower bound.
(b) Cost model: [Stage: Kummer point mult] doubling on Kummer via Flynn-Smart doubling formulas 8 mults ~ 120ns vs Cantor 1500ns; [Stage: factor base membership] test if Kummer point lies on tropa (theta divisor) ~ 80ns vs interval-base log 12ms; [Stage: relation yield] expected 1 collision per sqrt(pi * B * |V|)/|V| ~ 1 per 2500 steps ~ 300us vs 111ms charged. Constant-factor 370x if spectral gap holds.
(c) Experiment: Build Richelot graph for p=2^31-1 truncated to 20k Kummer vertices; compute adjacency via explicit (2,2)-formulas (Bianchi-Gaudry) and measure second eigenvalue via Lanczos and collision time for factor base of 1536 Kummer nodes (nodes = 2-torsion images). Gate: mixing time <200 steps and collision time <1ms.
(d) Kill: If Kummer doubling is not compatible with Richelot isogeny (requires lifting to J), or spectral gap collapses due to product locus bottleneck (graph not Ramanujan, lambda_2 >0.9), or B=1536 too small for birthday bound on p^3-sized graph yielding collision rate <1e-4, kill.

Total pricing gate: No lead beats charged 111.19ms baseline unless per-step <5us and yield >1 relation per 500 steps.

**Experiment.** From a genus-2 C with J_C ~ E×E', BFS the Richelot (2,2)-graph on Igusa/Kummer vertices to 20k nodes using Bruin-Doerksen formulas over F_p; Lanczos for lambda_2 of the normalized adjacency of the induced subgraph; mark 1536 vertices (2-torsion images); run 10^5-step random walks, log collision times and test whether any collision yields a linear relation in E(F_p).
**Gates.** lambda_2 <= 0.6 on 20k-vertex truncation (compared against a random 15-regular graph control) | mixing time <200 steps by total-variation estimate | collision with marked set <1 ms wall-clock | each collision converts to a verified relation among E factor-base points at rate >1 per 500 steps (mandatory)
**Kill.** lambda_2 > 0.9, or Kummer doubling incompatible with Richelot (needs lift to J), or collision rate <1e-4 per step, or — expected — collisions on the isogeny graph (vertices = curve classes, not group elements) produce 0 relations in E(F_p) over 10^5 steps.
**Proof requirements.** Theorem-shaped claim: the Richelot graph of ordinary genus-2 Jacobians over F_p is an expander with lambda_2 <= 2sqrt(14)/15, and node collisions give relations in E(F_p). Obligations: Ramanujan property (known only for superspecial vertices, Jordan-Zaytman; ordinary graphs are volcanoes, not expanders), relation map from vertex collision to group relation (no tool), birthday analysis. Hardest: the relation map; the expansion claim is false in the ordinary case.
**Proof status.** heuristic-plus-experiment-only

---

## Kani (n,n)-Gluing E×E → Jac(C) via Anti-Isometry

*id:* `g2-genus2-igusa-richelot-safe2-1` - *angle:* `g2-genus2-igusa-richelot-safe2` - *judge:* 3 (novelty 2, crazy 1, same_old 0, solid 0) - *tier:* mythos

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

**Experiment.** In Sage compute k = ord_n(p) (n prime, k | n-1) and p^k bit-size. Then run the mechanism at toy scale: p'≈10^3, n'∈{3,5,7}, build E[n'] over F_{p'^k'}, sample 200 Frobenius-equivariant anti-isometries ψ (ψπ=πψ, det=-1), compute the (n',n')-gluing via theta/avisogenies, count F_p'-rational Jac(C) with χ10≠0, and check φ(E×0) ≅ E as groups.
**Gates.** k = ord_n(p) ≤ 12, so E[n] is defined over F_{p^k} with p^k below 2^372 and computable in under 1 h | extrapolated (n,n)-gluing cost at n = 2147487637 under 10^14 F_p ops (known theta algorithms cost ≥ n^2 ≈ 4.6·10^18) | toy run: ≥ 1/1000 of equivariant ψ yield non-product F_p'-rational Jac(C) with χ10 ≠ 0 and correct 2000-point Igusa checks | resulting log cost in Jac(C)[n] ≤ 12 μs, i.e. the 10^3× bar over 12 ms interval-base logs
**Kill.** Any of: k = ord_n(p) > 12; extrapolated gluing cost > 10^14 ops (over one day); or φ(E×0) is an F_p-isomorphism onto an order-n subgroup of Jac(C)(F_p) of order n^2 with no method below √n ≈ 46340 group ops per log — then transfer is a relabeling with zero exponent gain.
**Proof requirements.** Statement: for n = #E(F_p) prime, π has eigenvalues 1, p on E[n]; equivariant anti-isometries ψ = diag(a, -1/a) exist, G = graph(ψ) descends, Jac(C)/F_p exists (Kani), yet φ|E×0 is an F_p-group isomorphism onto Jac(C)[n]-subgroup, so DLP hardness is preserved. Tools: Kani gluing, Weil pairing, Galois descent. Hardest: any claimed sub-√n algorithm on Jac(C)[n] — not provable, only heuristic.
**Proof status.** provable-now

---

## Kani (2,2)-Gluing Anti-Isometry Transfer E x E' -> Jac(C)

*id:* `g2-genus2-igusa-richelot-safe-1` - *angle:* `g2-genus2-igusa-richelot-safe` - *judge:* 2 (novelty 2, crazy -1, same_old 0, solid 1) - *tier:* mythos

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

---

## Igusa Modular Correspondence (l,l)-Isogeny via l=3,5 Theta

*id:* `g2-genus2-igusa-richelot-safe-3` - *angle:* `g2-genus2-igusa-richelot-safe` - *judge:* 2 (novelty 2, crazy -1, same_old 0, solid 1) - *tier:* mythos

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

*id:* `g2-igusa-isogeny-graphs-safe-2` - *angle:* `g2-igusa-isogeny-graphs-safe` - *judge:* 2 (novelty 2, crazy -1, same_old 0, solid 1) - *tier:* mythos

(a) Mechanism: Replaces membership probe. Genus-2 analogue of Phi_3 11596-cycle: compute Humbert modular polynomial H_l(I2,I4,I6,I10; Y) parametrizing (l,l)-isogenies. Root structure over F_p classifies horizontal/vertical steps in 4D quartic-CM volcano, distinguishing Jacobian vs E x E' product vertices (I10=0). Relation collection restricted to Igusa crater where End(J) is maximal order in quartic CM field.
(b) Cost model: [Stage: evaluate H_3 at J] polynomial degree ~ (l^3+l^2+l+1)=40 for l=3, 4 variables degree ~30, evaluation ~40k F_p mults ~ 8us; [Stage: root finding over F_p] degree 40 univariate after specialization ~ Cantor-Zassenhaus ~ 15us; [Stage: crater membership (is horizontal)] gcd with derivative test ~1us. Total probe ~24us vs interval-base log 12ms, but one-time per J. Replaces E[2] trivial test.
(c) Experiment: Compute H_2 and H_3 for genus 2 via Gruenewald package for p=2^31-1 specialization (use precomputed Q-coefficients mod p). For 1000 random Jacobians from Step 1, measure root count distribution (expected 0,1,2,15) and time/eval. Gate: >80% have 0 or 15 roots matching regular graph and eval <30us.
(d) Kill: If H_l coefficient explosion makes evaluation >100us at l=3, or root structure is always 0/1 (no crater, all descending to products), or I10 vanishes identically on whole isogeny class, kill - no horizontal cycle to walk.

**Experiment.** Load precomputed Humbert H2 H3 coefficients mod p, specialize at 1000 random Jacobians, evaluate degree-40 univariate, factor via Cantor-Zassenhaus, measure eval time root count distribution and derivative gcd for horizontal vs descending classification
**Gates.** H3 eval <30us mean, root-finding <20us, >80% vertices show 0 or 15 roots matching regular, derivative test accuracy >95%
**Kill.** eval >100us due to coefficient explosion or root counts always 0 or 1 or I10 identically zero indicating collapse to product locus, no horizontal crater cycle exists
**Proof requirements.** Theorem: H_l degree l^3+l^2+l+1 classifies (l,l)-horizontal crater. Obligations: (i) Humbert modular interpretation, (ii) CM lifting, (iii) derivative test distinguishes horizontal. Tools: Bruinier-Burgos, p-adic lifting. Hardest: (i) explicit H3 construction with bounded coefficients
**Proof status.** provable-with-effort
