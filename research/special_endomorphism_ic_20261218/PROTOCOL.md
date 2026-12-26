# SEF-IC/v1.2 — Rust-first panel: special endomorphisms and Frobenius in toy index calculus

## 0. Status and changes from v1

Nothing has been run. Every behavioural prediction is **[pcc:unverified]**. Operation counts (§3) are frozen *targets* asserted at build by counters (deterministic gates), not measurements; v1's phrase "verified by counters on 10⁴ inputs" is withdrawn. The existing Rust module is a primitive/orbit test module; every stage below must be implemented before the pilot.

v1.1 resolves: (1) implementation-matched operation counts including square roots; (2) same-base compatibility classes, per-arm C certificates, a quarantine rule; (3) one BLAKE3/ChaCha20 specification and planted scalars from a secret key; (4) upper/lower/band gate types and the paired power formula; (5) Frobenius-fixed entries in C tables; (6) null-arm subgroup construction; (7) the deterministic B table count — v1's (N²+N)/2 and the review's 2N/(N+1) counted unordered class pairs, not table entries; the correct count is N²/2, ratio exactly 2 (derivation §4); (8) numeric end-to-end gates; (9) censoring and multiplicity rules. §1 is unchanged except removal of the false identity x([i]P)=x(−P).

Mechanism B stays split: **B-null** (p≡3 mod 4, i∉F_p; gain exactly 1, mandatory negative control) and **B-active** (p≡1 mod 4; frozen prediction 2 x-only, 4 full-point). Prime-field Frobenius is the identity; the harness asserts k=1 ⇒ no π-arm exists or is reported. At toy sizes no IC arm is expected to beat rho [pcc:unverified]; the panel certifies component ratios, with an end-to-end gate (§5 E) that passes only if an IC arm genuinely beats automorphism-aware rho on the same six targets.

## 1. Objects and exact formulas

E: y²=x³+ax+b over K; G⊂E(K) prime order n>3, cofactor h, generator P. Prime-field panels: base points lie in G, e_i:=log_P(P_i). C panel: base points lie in E(K), e_i:=log_P([h]P_i) (§2).

**A (j=0, a=0).** ζ∈F_p ⇔ p≡1 (mod 3). φ(x,y)=(ζx,y) is the Weierstrass change (u,r,s,t)=(ζ,0,0,0). Aut=⟨−φ⟩≅Z/6. On G, φ=[λ], λ²+λ+1≡0 (mod n), fixed by [λ]P=φ(P). Full orbit {±φ^kP} has size 6 iff x≠0; x-orbit {x,ζx,ζ²x} size 3 iff x≠0; x=0 points are 3-torsion, absent from G. Transport [1−ζ]: degree 3, kernel {O,(0,±√b)}, x([1−ζ]P)=−ζ²(x³+4b)/(3x²) (y by the chord P⊕(−φP)); on G it is [1−λ]; (1−ζ)²=−3ζ; 1+λ≡−λ².

**B (j=1728, b=0).** i∈F_p ⇔ p≡1 (mod 4). ι(x,y)=(−x,iy) is (i,0,0,0); Aut=⟨ι⟩≅Z/4; ι=[μ], μ²≡−1. x(−P)=x(P) and x(ιP)=−x(P): the x-orbit is {x,−x} (size 2), the full orbit {±P,±ιP} (size 4) iff x≠0; "x(ιP)=x(−P)" is false whenever x≠0 (Lean B2). (0,0) is rational 2-torsion ⇒ 2|#E, h≥2, (0,0)∉G. Transport [1+ι]: degree 2, kernel {O,(0,0)}, x([1+ι]P)=−i(x²+a)/(2x); on G it is [1+μ]; (1+ι)(1−ι)=[2].

**C (Frobenius).** E/F_p, j∉{0,1728}; K=F_{p³}=F_p[θ]/(θ³−c), c a non-cube (needs p≡1 mod 3); ω=c^{(p−1)/3}, θ^p=ωθ, π(x₀+x₁θ+x₂θ²)=x₀+ωx₁θ+ω²x₂θ² (2 F_p-M). N₁=p+1−t, N₃=p³+1−(t³−3pt), n:=N₃/N₁=p²+p(t−1)+t²+t+1 (required prime), h=N₁; gcd(N₁,n)=1 asserted (in general it divides 3). π=[λ_π] on G, λ_π²−tλ_π+p≡0, λ_π³≡1, λ_π≠1. Orbit ⟨−1,π⟩ has size 6 iff P∉E(F_p). Lines: W_orb=F_pθ is π-stable; W_raw=F_p(θ+1) is not (ω≠1); W_fix=F_p. **Fact:** for odd k, {P∈E(F_{p^k}): x(P)∈F_p}=E(F_p) (y∈F_{p^k}∩F_{p²}=F_p); its order N₁ is coprime to n, so sums of W_fix points never equal R∈G∖{O}: Fix is structurally rank 0. Any φ/ι/π-fixed point has (λ−1)e≡0 ⇒ e=0. A π-stable F_p-line F_pv needs v^p=ωv with ω³=1; for p≡2 mod 3 only ω=1 exists, so F_p is the only stable line.

**Semaev.** S₃=(x₁−x₂)²x₃²−2[(x₁+x₂)(x₁x₂+a)+2b]x₃+[(x₁x₂−a)²−4b(x₁+x₂)]. a=0: S₃(ζx)=ζS₃(x) (weight-1 semi-invariant, zero set ζ-invariant). b=0: S₃(−x)=S₃(x). S₄:=Res_X(S₃(x₁,x₂,X),S₃(x₃,x₄,X))=(A₂C₀−A₀C₂)²−(A₂C₁−A₁C₂)(A₁C₀−A₀C₁). S₃ is the row-verification identity; S₄ lies on no cost path (static gate only).

**GLV.** k≡k₁+k₂λ, |k_i|≲√n via Gauss-reduced {(α,β):α+βλ≡0}; interleaved wNAF(w=4): ℓ/2 D+≈ℓ/5 A+1 endomorphism vs ℓ D+ℓ/5 A.

## 2. Instances, groups, certification

Shared setup, uncharged; every search is deterministic from the `inst` stream (§7).

**Group conventions.** Prime-field panels (A, B, nulls): base x-classes are accepted only if the point lies in G ([n](x,y)=O; automatic for h=1); x=0 always excluded. Relations then hold in G and yields are h-independent. C panel: base = all x on the line with f(x) a square, x≠0, in E(K); R=P₁+P₂+P₃∈G gives h·a≡e₁+e₂+e₃; since E(K)≅G×E(F_p), a random 3-sum lies in G with probability 1/N₁, so D≈(p³/6)/(n·N₁)≈1/6 decompositions per target [pcc:unverified]; sub-line bases of size p/2^s lose 2^{3s} and are rejected.

**Order certificate (prime-field instances).** Candidate N=p+1−t from the deduplicated CM list; N=h·n with n prime (deterministic Miller–Rabin, <2⁶⁴), h≤12; P₀≠O from the stream, P=[h]P₀≠O, [n]P=O. Since n>4√p, #E is the unique multiple of n in the Hasse interval and must equal N. No order claim rests on random-point tests. C: N₁ by exhaustive Legendre sum (p<2¹³), N₃ by Weil.

**Eigenvalues.** λ, μ, λ_π are the two roots of λ²+λ+1, μ²+1, λ_π²−tλ_π+p in Z/n (one square root mod n), selected by [λ]P=φ(P) (resp. ι, π); no match ⇒ halt. `find_endomorphism_eigenvalue` must reject O and require the certified n.

- **A-inst:** p≡1 (mod 3), p∈[2³¹,2³²); 4p=L²+27M²; twists b_j=g^j; t∈{±L,±(L±9M)/2}; accept h=1. Unit test: y²=x³+1/F₇ has 12 points.
- **A-generic:** random prime-order (a,b) over the same p (Mestre BSGS); NF only.
- **A-unavail:** draw prime n∈[2³¹,2³²), p:=6n−1, accept if prime (p≡2 mod 3, p+1=6n, y²=x³+b supersingular, h=6, any b≠0; ζ∉F_p). φ-arms refused; NF, R0, RHO-neg run.
- **B-inst:** p≡1 (mod 4), p=A²+B², a_j=g^j, orders p+1∓2A, p+1∓2B; accept #E=2n, n prime, −a non-square. Unit test: y²=x³+x/F₅ has 4 points.
- **B-null:** prime n∈[2³¹,2³²), p:=4n−1 prime (p≡3 mod 4, p+1=4n, supersingular, h=4, a≠0 with −a non-square). ι-arms refused; NF, R0, RHO-neg run.
- **C-inst:** p≡1 (mod 3), p∈[2¹²,2¹³); random (A,B); n prime; P=[h]P₀≠O; require `3|N_raw` so exactly `N_raw/3` π-orbits can be sampled for RndC.
- **C-nosub:** p≡2 (mod 3), same window; K=F_p[θ]/(g), g a random irreducible cubic (θ³−c is reducible here); π costs 9 F_p-M; require `3|N_raw`; Orb refused; Raw, RndC, Fix run.

Null size matching: n windows coincide with A-generic's n≈p∈[2³¹,2³²); N=1536 everywhere; W counts field operations, so larger null primes affect wall time only. N_B compares S1–S3, not S0 (S0 carries the deterministic cofactor-membership cost).

**Holdouts (K=6 per instance).** Four natural targets: x from the `holdout` stream until f(x) is a square, canonical y, Q=[h](x,y)≠O (rejections and draws logged). Two planted Q=[s]P with s from K_plant (§7).

**Frozen sizes.** Prime-field bases N=1536 (6|N); C base = full line minus x=0 (N_orb, N_raw instance-determined; 3|N_orb by freeness, §4).

## 3. Arithmetic accounting

Per-stage counters: M, S, I, A, R (square roots), QR (Legendre tests), probes, stream bytes, peak memory, wall. K=F_{p³} operations run on counted F_p arithmetic and are charged in place; their F_p constants are recorded at build and reported. Tonelli–Shanks and Legendre tests likewise run on counted arithmetic, charged in place to the calling stage; R and QR report call counts with attributable M_R, S_R, and c_R=(M_R+0.8S_R)/R is published (predicted ≈1.3⌈log₂p⌉ in F_p [pcc:unverified]). W has no separate square-root term because that would double count. Inversion is the only black box (binary EEA, internals uncounted), weight 60.

Frozen **W = M + 0.8S + 60I + 0.1A + 2·probe**; gate outcomes also reported at I∈{40,100}, headline I=60.

Frozen targets (build gate H_D3; branch-free straight-line programs, no zero-skipping):

| operation | count |
|---|---|
| affine add | 1I+2M+1S |
| affine dbl | 1I+2M+2S (v1 said 1M; the implementation computes slope·inv and slope·(x−x₃)) |
| S₃ coefficient triple | general, a=0: 3M+2S; b=0: 2M+2S |
| S₃ full evaluation | general, a=0: 5M+3S; b=0: 4M+3S |
| S₄ `semaev_s4_slp` | general, a=0: 13M+5S; b=0: 11M+5S; must equal the existing `semaev_s4` oracle (43M+9S / 41M+8S / 41M+9S, uncosted) on 10⁴ stream inputs |
| Jacobian (to be implemented) | dbl a=0 2M+5S; a=−3 3M+5S; general 1M+8S+1M_a; mixed add 7M+4S; add 11M+5S |
| φ; ι; π | 1M; 1M+1neg; 2 F_p-M (ω-basis), 9 (generic basis) |
| canonical rep | A: 2M+≤5 cmp; B: 1neg+cmp; C: 4 F_p-M+cmp |

## 4. Pipeline, tables, arms, certificates

**S0:** [pcc:unverified] QR tests, square roots, G-membership scalar multiplications (h>1), orbit grouping, canonical reps (min of orbit), eigenvalue selection, table build, memory. **S1:** r-adding walk R_{j+1}=R_j+T_{idx(x(R_j))}, r=32, T_i=[t_i]P, a_j tracked mod n, restart every 2¹⁶ steps; 1 or |x-orbit| probes per step; sign-bit matching; recovery x→(rep,k,ε); dedup by canonical row hash (duplicates counted); target law LHS(φ^sR)=λ^s·a (λ_π in C). **S2:** dense Gauss–Jordan over F_n; exact rank; certificate = pivots + solution; every row re-verified in E (explicit sums and S₃=0), every log by [e_i]P=P_i (C: [h]P_i). **S3:** Q_j+[c]P walked to a table hit, s_j solved, [s_j]P=Q_j checked, planted s compared after reveal.

**Pair tables (exact).** Entries = x-values of signed sums: x(P_i±P_j) per unordered class pair plus x([2]P_i) per class: N(N−1)+N=**N²** (NF).
- **A/OI:** the diagonal ⟨φ⟩-action on entries is free (a fixed entry has x=0, i.e. 3-torsion, absent from G) ⇒ **N²/3** canonical entries; probes x_R, ζx_R, ζ²x_R find each decomposition exactly once since x(φ^kT)=ζ^kx(T). Same-class entries P_i+εφP_i=[1+ελ]P_i are one-unknown rows, kept (N/3 orbits). Unknowns N/3.
- **B/OI:** on entries, ι swaps the two signed sums of an antipodal class pair {i,ιi} (ι(P_i+εP_j)=±(P_i−εP_j)), pairs doublings, and moves non-antipodal pairs to distinct pairs; a fixed entry would have x=0 (2-torsion, absent from G). The action is free ⇒ **N²/2** entries, NF/OI ratio **exactly 2**. Antipodal entries [1±μ]P_i are one-unknown rows (N/2 orbits), kept. Verifier asserts fixed-entry count f_B=0. Worked check: y²=x³+x/F₁₃, G={O,(4,±4),(9,±6)} of order 5, N=2: NF entries {9,4,9,4}, two ι-orbits =N²/2. Unknowns N/2.
- **C/Orb:** on classes, π fixes only x=0 (excluded) ⇒ free, 3|N_orb, unknowns **N_orb/3**. On entries, π fixes exactly those with x∈F_p, i.e. P_i±P_j∈E(F_p) (cancelling G-components); expected count ≈N_orb²/n≈1/4 [pcc:unverified]. Burnside: **(N_orb²+2f_C)/3** entries; the verifier recomputes f_C; fixed entries give rows e_i±e_j≡0, kept. Raw: N_raw². m=3 enumeration: per target R, for every class k and sign compute R∓P_k and probe x(π^s(R∓P_k)), s=0,1,2; a hit on canonical T=P_i+εP_j through π^t gives h·a≡±e_k±λ_π^{t−s}(e_i+εe_j).

**Arms.** A-panel (one instance per replicate; bases from the `base` stream): **R0** raw full-point on B_orb (2N point unknowns; pilot only); **NF** negation-folded m=2 on a random base B_rnd of N classes; **OC** B_orb=⟨φ⟩-closure of N/3 random classes, solver ignores φ (null); **OI** B_orb, canonical table, 3 probes, N/3 unknowns (FGHR-style symmetrised m=2); **Rnd3** random N/3 classes; **T** OI plus [1−ζ]-transported rows; **RHO-neg/RHO-aut** same six targets, class size 2/6, r-adding walk on canonical reps, 2-cycle detection with doubling escape, distinguished points at rate 2⁻⁸, shared store across targets (Kuhn–Struik), per-target costs also logged; **GLV** 10⁴ scalar multiplications. B-panel: same with ι (N/2 unknowns, 2 probes, Rnd2, T with [1+ι], class 4). Nulls: NF, R0, RHO-neg, refusal log. C-panel: **Raw** (W_raw), **Orb** (W_orb), **Fix** (W_fix; same step budget as Raw), **RndC** (random π-closed subset of K*∖F_p of size |B_raw|, not a line; 3 probes), **RHO-neg/RHO-π**, **GLV-π**.

**Certificates.** [pcc:unverified] E*_arm: certified rank = U_arm (own unknown set) ∧ every row verified in E ∧ all six holdouts verified. Compatibility classes 𝒞_A={R0,OC,OI,T} and 𝒞_B likewise share the identical ordered B_orb; their logs fold via e(εφ^kP)=ελ^ke(P) to the quotient and must coincide exactly, with common rank r*=U_fold (N/3, N/2). NF, Rnd3/Rnd2 and every C arm receive per-arm certificates only (W_raw, W_orb, W_fix, RndC have no common base and no λ_π identification between them). Disagreement inside a class is an implementation failure: the run is quarantined and reported, the protocol halts until fixed; replicates are never dropped and redrawn. Cost = ΣW(S0–S3); verification W separate; memory and table counts checked exactly.

## 5. Hypotheses and gates (frozen; all predictions [pcc:unverified])

Gate types (δ=0.15; CIs are 95% paired t intervals of log-ratios): **G≥(v,κ)** support iff CI_lo≥v(1−δ), kill iff CI_hi<κ. **G≤(v,κ)** support iff CI_hi≤v(1+δ), kill iff CI_lo>κ. **G=(v,η)** equivalence iff CI⊂[(1−η)v,(1+η)v], fail iff CI∩[(1−η)v,(1+η)v]=∅, else inconclusive. Unparameterized **G=(v)** retains the explicit band [0.91v,1.10v]. **G!** exact equality in every replicate; mismatch = bug, halt. W-ratio predictions derive from frozen weights (NF step ≈64.8, OI-A step ≈70.8, OI-B ≈66.9) and the certified K constants, fixed before the pilot.

| ID | quantity (reference/arm) | prediction | gate |
|---|---|---|---|
| H_A1 | S1 walk steps NF/OI | 3 | G≥(3, 2.0) |
| H_A1W | S1 W NF/OI | ≈2.7 | G≥(2.7, 2.0) |
| H_A2 | table entries NF/OI | 3 | G! |
| H_A3 | S2 M NF/OI (dense; sparse theory 9) | 27 | G≥(27, 9) |
| H_A4 | S3 steps NF/OI (W reported) | 1 | G=(1) |
| H_A5 | OI recovery W / OI S1 W | ≤0.02 | G≤(0.02, 0.10) |
| N_A1 | S1 W NF/OC | 1 | G=(1) |
| N_A2 | Rnd3/NF: steps; table; S2 M | 3; 1/9; 1/27 | G=(3); G!; G=(1/27) |
| N_A3 | rank increment from T rows | 0 | G! |
| H_B1 | S1 steps NF/OI | 2 | G≥(2, 1.4); leak flag iff CI_lo>2.2 |
| H_B1W | S1 W NF/OI | ≈1.9 | G≥(1.9, 1.4); leak iff CI_lo>2.1 |
| H_B2 | table NF/OI | 2 | G! |
| H_B3 | S2 M NF/OI | 8 | G≥(8, 4) |
| N_B | refusal logged; S1 W NF(B-null)/NF(A-generic), NF(A-unavail)/NF(A-generic) | —; 1 | G!; G=(1) |
| H_C1 | targets processed Raw/Orb; S1 W | 3; ≈2.7 | G≥(3, 2.0); G≥(2.7, 2.0) |
| H_C2 | Raw N_raw²; Orb (N_orb²+2f_C)/3; unknowns N_orb/3 | exact | G! |
| H_C3 | S2 M Raw/Orb | 27 | G≥(27, 9) |
| N_C1 | Fix relations; [N₁]P=O for all Fix points | 0; all | G! |
| H_C4 | Raw/RndC targets; Orb/RndC S1 W | 3; 1 | G≥(3, 2.0); G=(1) |
| N_C2 | C-nosub: Orb refused; Raw/RndC targets | —; 3 | G!; G≥(3, 2.0) |
| H_D1 | rho iterations RHO-neg/RHO-aut: A,C; B | √3; √2 | G≥(√3, 1.3); G≥(√2, 1.15) |
| H_D1o | RHO-aut per-iteration W overhead | ≤0.05 | G≤(0.05, 0.10) |
| H_D2 | GLV doublings generic/GLV; total W generic/GLV | 2.0; ≥1.6 | G=(2.0,0.05); G≥(1.6, 1.3) |
| H_D3 | §3 counts | exact | G! |
| E_A, E_C | ρ=W(RHO-aut, 6 targets)/W(OI resp. Orb, cold-to-verified) | ≈10⁻³ | scoped negative iff CI_hi≤0.1; surprise positive iff CI_lo>1; else inconclusive |

Break-even K*=W_IC,fixed/(W_rho,per-target−W_IC,per-target) is reported with CI (predicted O(10³) [pcc:unverified]), never gated. If the denominator is ≤0, report `no finite positive K* under the estimated costs`, not a zero or negative target count. E gates are negative expectations with a frozen surprise-positive criterion; both thresholds are numeric.

## 6. Statistics, censoring, multiplicity

**Power.** Pilot: 6 replicates of every arm including R0; σ̂ = SD of the paired log-ratio per statistical gate; R=clamp(⌈(1.96+1.28)²σ̂_max²/ln(1.1)²⌉, 24, 48) per panel (v1's factor 2 removed: σ̂ is already the paired SD). Frozen before the full run.

**Caps.** Per arm-replicate: W≤2³⁶, memory≤2 GiB, wall≤30 min; exceeding ⇒ censored, with W≥cap known.

**Censoring.** W-cap censoring supplies `W_arm>2³⁶`. Memory/wall censoring supplies only `W_arm≥W_observed_at_stop` when the counter is available; otherwise it supplies no numeric W bound and the replicate is undefined for W-ratio decisions. A ratio involving a censored arm uses the corresponding actual lower bound only when that bound is conservative for the decision under evaluation (e.g. E_A with OI W-censored: ρ<W_rho/2³⁶, usable for the negative claim, and the surprise-positive claim fails outright); otherwise the replicate is undefined for that decision. The W cap is never substituted for memory/wall censoring. Support or kill requires ≥0.9R defined-or-conservative replicates; else "inconclusive (censored)". An arm failing E* (rank deficiency at cap, holdout failure) is a solver failure: undefined for every gate involving it, never redrawn; >10% E* failures ⇒ its gates are "not supported". Complete-case ratios after discarding censored replicates are never reported as support. Censoring and failure counts are published per arm.

**Multiplicity.** Every CI is a per-hypothesis 95% paired interval. Holm–Bonferroni is applied separately to the family of support p-values and the family of kill p-values within each panel (deterministic G! gates excluded); adjusted and unadjusted decisions are both reported. Deterministic equalities use no t test.

## 7. Randomness manifest `experiment-seeds/v1.2`

- master = `7a3e9c1d5b2f8e0a4c6d2b9f1e3a7c5d0b8f6e2a9c4d1b7e3f5a0c8d2e6b4f9a` (public).
- child key = BLAKE3::derive_key(context, master), context = `"experiment-seeds/v1.2 <mech>/<arm>/<instance_idx>/<phase>/<replicate>"`, phases ∈ {inst, base, walk, holdout, rho, glv}. The v1 `planted` phase is removed from the public master.
- stream = ChaCha20 (RFC 8439, nonce 0, counter 0) keyed by the child key. SplitMix64 is removed from every code path. Uniform u64 below m: draw r, accept iff r<2⁶⁴−(2⁶⁴ mod m), return r mod m; field elements below p; points by x-sampling with rejection. Every context logs actual u64 draws and bytes (not 2·attempts).
- **Planted targets.** K_plant (256 bits) is generated by the OS CSPRNG at sealing time and read only by `sefic-plant` and `sefic-reveal`; no solver process has a path to it. s_j and 256-bit blinds ρ_j come from the ChaCha20 stream keyed by BLAKE3::derive_key(`"planted/<instance_idx>/<j>"`, K_plant); the manifest publishes com_j=BLAKE3(s_j‖ρ_j) and Q_j=[s_j]P only. After all solver outputs are frozen (BLAKE3 root of every output JSON published), `sefic-reveal` discloses (s_j,ρ_j); the verifier checks com_j and [s_j]P=Q_j.
- Canonical ordering: bases sorted by x as integers (K elements by (x₂,x₁,x₀)); reps = min of orbit; pairs (i<j); rows sorted by hash.
- **Byte encodings.** ChaCha20 stream bytes are read as little-endian u64 chunks. Each s_j is serialized as exactly 32 little-endian bytes (high bytes zero for toy scalars), each blind ρ_j as exactly 32 bytes, and com_j=BLAKE3(s_j‖ρ_j) over that 64-byte concatenation. Instance, mechanism, phase, and replicate strings are UTF-8 with the exact separators shown above.

## 8. Lean 4 obligations (Mathlib `WeierstrassCurve.Affine.Point`)

**A1** `zeta_hom`; **A2** `S3_semi_inv` (ζ³=1, `ring`); **A3** `S3_sound`: P₁+P₂+P₃=O ⇒ S₃=0 (hardest: explicit `addX` with case split P₁=±P₂); **A4** `eigen_cubic`; **A5** `orbit_six`. **B1** `iota_hom`; **B2** `x_iota_eq_neg` ∧ `example : ¬∀P, x(ιP)=x(−P)`; **B3** `mu_sq`; **B4** `S3_b0_even`; hardest: point-level isomorphism from `VariableChange` (shared with A1). **C1** `frob_hom`; **C2** `stable_line`; **C3** `fixed_subspace_eq_subfield` (odd k; needs F_{p²}∩F_{p^k}=F_p via `IntermediateField` degrees); **C4** zero W_fix decompositions for R∈G∖{O}; **C5** e_{πP}=λ_πe_P; **C6** `free_action_entries`: an entry fixed by the diagonal action has x∈F_p (C) or x=0 (A,B). **D1** Jacobian a=0 doubling equals affine doubling; **D2** `canon` idempotent and orbit-constant; **D3** GLV bounds (hardest: Gauss-reduction norms); **D4** class collision yields a valid ±λ^k relation. **T1** scaling a row by a unit preserves span ⇒ transport increment 0.

## 9. Evidence definitions and prior-art boundaries

**Positive component evidence:** an arm reaches E*_arm, agrees at r* within its compatibility class where one exists, and passes a support gate on a named phase metric with uncensored paired comparisons; it asserts nothing about beating rho. **Positive end-to-end evidence:** the surprise-positive E criterion, both arms uncensored. **Dominated mechanism:** every phase metric matched or beaten by another arm at equal or lower cost (OC by NF; T by OI via N_A3; Rnd3 by OI via N_A2). **Score:** vector of certified phase ratios plus log₂ρ with CI; reporting only. **Scoped negative:** a kill gate or structural zero rank, valid only for this solver family (pair-table enumeration, m≤3, dense LA, frozen sizes, F_p and F_{p³}); not an impossibility claim. OC is predicted to show no gain; OI's gain, if certified, is attributed to the invariant system (fewer unknowns at unchanged yield), never to orbit count.

Automorphism class-walk rho (Wiener–Zuccherato; Gallant–Lambert–Vanstone; Duursma–Gaudry–Morain) is the reproduced baseline, no novelty. GLV decomposition is a measured arithmetic arm only. OI/Orb implement published symmetrisation (Faugère–Gaudry–Huot–Renault); the panel contributes exact accounting, controls and certificates. Frobenius-eigenvalue log relations are known; the distinct claim is the orbit-closure-vs-fixed-subspace separation (H_C4, N_C1, N_C2). Transports [1−ζ], [1+ι] act on G as known scalars and conserve same-labelled relations; N_A3 tests that they add nothing. Symmetrised Gröbner solving of S₄ systems is out of scope.

## 10. Execution order and required Rust corrections

Rust corrections before build gates: (i) rename `prove_j1728_x_only_collapse` → `prove_j1728_x_orbit`, replacing the false identity by x(ιP)=−x(P), x(−P)=x(P), orbit_x={x,−x}, keeping the B2 counterexample; (ii) remove SplitMix64, route all randomness through §7 with draw/byte logging; (iii) add `semaev_s4_slp`, Jacobian arithmetic, R/QR counters, f_B/f_C counting in the table builder, the gcd(N₁,n)=1 and order certificates of §2; (iv) document affine doubling as 1I+2M+2S.

1. Build `[pcc:unverified]`; unit tests (F₇, F₅, F₁₃ counts; H_D3; Lean-stated identities checked numerically; SLP/oracle agreement). Certify implementation constants and freeze every prediction and gate before seeing any pilot outcome.
2. Pilot: 6 replicates of every arm incl. R0; estimate only σ̂ and then freeze R. Use a separate pilot-only planting key and disclose it immediately after pilot outputs are frozen; it is never reused for the confirmatory run.
3. Seal full-run planted targets under a fresh key, then run A, B, C, D with caps; emit certificates (manifest, per-arm JSON with all counters, bytes, instance, base, relation hashes, pivots, logs, holdout checks, f_B/f_C, censoring, BLAKE3 root).
4. Full-run output freeze; `sefic-reveal`; independent `sefic-verify` re-derives instances, re-verifies every row, log, holdout and commitment, recomputes rank with a different pivot order and all table counts, compares hashes; publish manifest, certificates, gate outcomes (unadjusted and Holm-adjusted), scores.
