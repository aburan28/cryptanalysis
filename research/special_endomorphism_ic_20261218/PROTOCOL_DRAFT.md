# SEF‑IC/v1 — Rust‑first panel: special endomorphisms and Frobenius in toy index calculus

## 0. Scope and one correction

Nothing below has been run. Every quantitative prediction is **[pcc:unverified]**.

**Correction to mechanism B.** On E: y²=x³+ax, x(−P)=x(P) and x([i]P)=−x(P). The stated identity "x([i]P)=x(−P)" is false whenever x≠0 (Lean item B2 refutes it). The x‑only ⟨i⟩‑class is {x,−x} (size 2); x‑only i‑folding therefore does *not* collapse to negation. B is split into **B‑null** (p≡3 mod 4, i∉F_p; predicted gain exactly 1) — the mandatory negative control — and **B‑active** (p≡1 mod 4; frozen prediction 2 x‑only, 4 full‑point) — a calibration arm where any gain above 2(1+δ) is a leak, not a result.

Prime‑field Frobenius is the identity; the harness asserts k=1 ⇒ no π‑arm exists or is reported.

At toy sizes neither prime‑field Semaev IC nor F_{p³} IC is expected to beat rho `[pcc:unverified]`; the panel certifies *component* ratios, with an end‑to‑end gate (§7) that can pass only if an IC arm genuinely beats automorphism‑aware rho on the same targets.

## 1. Objects and exact formulas

E: y²=x³+ax+b over K; G⊂E(K) prime order n, cofactor h, generator P. Logs e_i := log_P([h]P_i) ∈ Z/n for base points P_i ∈ E(K) (base points need not lie in G).

**A (j=0, a=0).** Availability: ζ∈F_p ⇔ p≡1 (mod 3). φ(x,y)=(ζx,y) is the Weierstrass change (u,r,s,t)=(ζ,0,0,0) (a₆↦u⁻⁶a₆=b). Aut=⟨−φ⟩≅Z/6. On G, φ=[λ], λ²+λ+1≡0 (mod n), λ fixed by checking [λ]P=φ(P). Full orbit {±φ^kP} has size 6 iff x≠0; x‑orbit {x,ζx,ζ²x} size 3 iff x≠0. x=0 points are 3‑torsion (absent when h=1, n>3). Transport [1−ζ]: degree N(1−ζ)=3, kernel {O,(0,±√b)}, x([1−ζ]P)=−ζ²(x³+4b)/(3x²) (y by the chord P⊕(−φP)); on G it is [1−λ]; (1−ζ)²=−3ζ.

**B (j=1728, b=0).** Availability: i∈F_p ⇔ p≡1 (mod 4). ι(x,y)=(−x,iy) is (u,r,s,t)=(i,0,0,0). Aut=⟨ι⟩≅Z/4; ι=[μ], μ²≡−1. (0,0) is rational 2‑torsion ⇒ 2|#E, h≥2, e_{(0,0)}=0. Full orbit size 4 iff x≠0; x‑orbit {x,−x}. Transport [1+ι]: degree 2, kernel {O,(0,0)}, x([1+ι]P)=−i(x²+a)/(2x); on G it is [1+μ]; (1+ι)(1−ι)=[2].

**C (Frobenius).** E/F_p generic (j∉{0,1728}), K=F_{p³}=F_p[θ]/(θ³−c), c a non‑cube, requiring p≡1 (mod 3); ω=c^{(p−1)/3}, θ^p=ωθ; π(x₀+x₁θ+x₂θ²)=x₀+ωx₁θ+ω²x₂θ² (2 F_p‑M). N₁=#E(F_p)=p+1−t, N₃/N₁ = p²+p(t−1)+t²+t+1 =: n (required prime), h=N₁. π=[λ_π] on G with λ_π²−tλ_π+p≡0, λ_π³≡1, λ_π≠1. Orbit ⟨−1,π⟩ has size 6 iff P∉E(F_p). Lines: W_orb=F_pθ is π‑stable (cθ↦ωcθ); W_raw=F_p(θ+1) is not ((θ+1)^p=ωθ+1∉F_p(θ+1) since ω≠1); W_fix=F_p (π trivial). **Fact:** for odd k, {P∈E(F_{p^k}): x(P)∈F_p}=E(F_p) (y²∈F_p, y∈F_{p^k}∩F_{p²}=F_p), of order N₁ coprime to n, so sums of W_fix‑points never equal R∈G∖{O}: the Fix arm is structurally rank 0. Stabilised orbits (x=0 if B is a square; any π‑fixed point) lie in E(F_p) ⇒ [h]P=O ⇒ e=0; generally a φ/ι/π‑fixed point has (λ−1)e≡0 ⇒ e=0.

**Semaev.** S₃(x₁,x₂,x₃)=(x₁−x₂)²x₃²−2[(x₁+x₂)(x₁x₂+a)+2b]x₃+[(x₁x₂−a)²−4b(x₁+x₂)].
a=0: S₃=(x₁−x₂)²x₃²−2[x₁x₂(x₁+x₂)+2b]x₃+x₁²x₂²−4b(x₁+x₂); S₃(ζx)=ζ·S₃(x) (weight‑1 semi‑invariant; zero set diagonal‑ζ‑invariant).
b=0: S₃=(x₁−x₂)²x₃²−2(x₁+x₂)(x₁x₂+a)x₃+(x₁x₂−a)²; S₃(−x)=S₃(x).
S₄:=Res_X(S₃(x₁,x₂,X),S₃(x₃,x₄,X)) = (A₂C₀−A₀C₂)²−(A₂C₁−A₁C₂)(A₁C₀−A₀C₁).

**Static op counts (verified by counters on 10⁴ random inputs `[pcc:unverified]`).** S₃ coefficient triple: general 3M+2S; a=0: 3M+2S (adds only saved); b=0: 2M+2S. S₄: general 13M+5S; a=0: 13M+5S; b=0: 11M+5S. Affine add 1I+2M+1S, dbl 1I+1M+2S (a‑independent in M). Jacobian dbl: a=0 2M+5S; a=−3 3M+5S; general 1M+8S+1M_a; mixed add 7M+4S; add 11M+5S. φ: 1M; ι: 1M+1neg; π on K: 2 F_p‑M per coordinate (ω‑basis), 9 in a generic basis. Canonical class representative: A 2M+≤5 compares; B 1neg+1M+compares; C 4 F_p‑M+compares. GLV: k≡k₁+k₂λ, |k_i|≲√n via Gauss‑reduced {(α,β):α+βλ≡0}; interleaved wNAF(w=4): ℓ/2 D+≈ℓ/5 A+1 endomorphism vs ℓ D+ℓ/5 A.

## 2. Instances (Rust only; `blake3`, `chacha20`, u64 Montgomery, u128 mulmod)

Instance search is shared setup, not charged to arms. All searches are deterministic from child streams (§5).

- **A‑inst:** p≡1 (mod 3), p∈[2³¹,2³²). Cornacchia: 4p=L²+27M². Twists b_j=g^j (g primitive root, j=0..5); candidate orders p+1−t, t∈{±L,±(L±9M)/2}; identify each twist's order by requiring exactly one candidate N with [N]P=O for 3 random P; accept a twist with n=#E prime (h=1). Unit test: y²=x³+1/F₇ has 12 points (t=−4; 28=1²+27·1²).
- **A‑generic:** random prime‑order (a,b) over the same p (Mestre BSGS, p^{1/4}≈2⁸ steps); NF only — cross‑curve baseline.
- **A‑unavail:** p≡2 (mod 3): y²=x³+b is supersingular, ζ∉F_p; harness must refuse φ‑arms; NF runs.
- **B‑inst:** p≡1 (mod 4), p=A²+B²; a_j=g^j (j=0..3), orders p+1∓2A, p+1∓2B; accept #E=2n, n prime, −a non‑square (h=2). Unit test: y²=x³+x/F₅ has 4 points (t=2).
- **B‑null:** p≡3 (mod 4): supersingular; ι‑arms refused; NF, R0, RHO‑neg run.
- **C‑inst:** p≡1 (mod 3), p∈[2¹²,2¹³); random (A,B); N₁ by Legendre sum; n=N₃/N₁ must pass deterministic Miller–Rabin (<2⁶⁴); P=[h]P₀≠O; λ_π from the quadratic plus check. (Sub‑line bases are rejected: with base size N=p/2^s the m=3 yield falls by 2^{3s}; the full line keeps D≈1/6 relations per target.)
- **C‑nosub:** p≡2 (mod 3): no π‑stable line except F_p; Orb refused; RndC (closure without subspace) still runs.
- **Holdouts per instance:** K=4 natural targets by hash‑to‑curve (x from a child stream until f(x) is a square, canonical y, Q=[h](x,y)≠O; rejections counted) plus 2 planted Q=[s]P with s sealed as BLAKE3(s‖salt) in the manifest, revealed only after the solver outputs. No solver receives s.

Frozen sizes: A/B base N=1536 x‑classes (divisible by 6); C base = full line (≈p/2 classes).

## 3. Pipeline, arms, accounting

Stage counters (each: M,S,I,A, probes, stream bytes, peak memory, wall):

- **S0 cold setup:** [pcc:unverified] membership (QR tests; rejected x counted), y by sqrt, orbit grouping and canonical reps (min of orbit), λ determination (two square roots mod n plus one scalar‑mult check), pair table build (group ops), table memory.
- **S1 relations:** r‑adding target walk R_{j+1}=R_j+T_{idx(x(R_j))}, r=32, T_i=[t_i]P, a_j tracked mod n, restart every 2¹⁶ steps; probes (1 or |orbit| per target); matching (stored sign bit); orbit recovery (map x→(rep,k), sign ε); dedup (canonical row hash; duplicates counted but rank‑irrelevant); target law LHS(φ^sR)=λ^s·a. Relations use R=[a]P only.
- **S2 LA:** dense Gauss–Jordan over F_n; exact rank; certificate = pivot list + solution; independent verification: every row re‑verified in E by point arithmetic, every log checked by [e_i]P=[h]P_i.
- **S3 descent:** Q_j+[c]P walked to a table hit; s_j solved; [s_j]P=Q_j checked; planted s compared after unsealing.

**Endpoint E\*:** [pcc:unverified] certified rank = U_arm (full rank on the arm's own unknown set) ∧ all 6 holdouts verified. **Common certified rank r\*=U_fold:** every finishing arm's logs are pushed to the orbit quotient (via the known λ) and must coincide with identical rank r\*; disagreement voids the replicate. Zero‑rank, rank‑deficient‑at‑cap, or censored arms cannot win. Cost = ΣW over S0–S3; verification W reported separately.

**Pair tables.** NF: all unordered x‑class pairs plus doublings → exactly N² entries (two signed sums per pair). OI (j=0): canonical pair‑orbits under diagonal φ (free action) → N²/3 entries exactly; 3 probes (x_R,ζx_R,ζ²x_R) per target, so every decomposition of R is found exactly once; same‑class pairs {x,ζx} give one‑unknown rows ([1+λ]=[−λ²]) and are kept. B: diagonal action fixes antipodal pairs {x,−x} → N²/2+N/2 entries; stabilised pairs give [1+μ]‑rows, kept. C: m=3 by enumeration: canonical pair table (N²/3) and, per target, a loop over all base k with 3 probes x(π^s(R−P_k)); relations needed N_fold=U_orb.

**Arms.** 
A‑panel (paired on one instance per replicate): **R0** raw full‑point (2N point unknowns, 2N² table, no sign recovery; pilot only); **NF** negation‑folded Semaev m=2; **OC** orbit‑closed base, solver ignores φ (null); **OI** orbit‑invariant (N/3 unknowns, canonical table, target law; this *is* the FGHR‑style symmetrised m=2, i.e. the strongest existing IC in scope); **Rnd3** random base of size N/3 (smaller‑base control); **T** OI plus [1−ζ]‑transported rows (kill test); **RHO‑neg/RHO‑aut** same targets, class size 2/6, 2‑cycle detection with doubling escape, distinguished‑point rate 2⁻⁸; **GLV** micro‑arm (10⁴ scalar mults). 
B‑panel: same with ι (N/2 unknowns, 2 probes, Rnd2, class 4); B‑null runs NF/R0/RHO‑neg plus refusal log. 
C‑panel: **Raw** (W_raw), **Orb** (W_orb, π‑recovery), **Fix** (W_fix; same walk budget as Raw), **RndC** (random π‑closed subset of K* of size |B_raw|, not a line), **RHO‑neg/RHO‑π** (class 2/6), **GLV‑π**.

**Metrics.** M,S,I,A separately; probes; bytes; memory. Frozen combined W=M+0.8S+60I+0.1A+2·probe. Wall time secondary. Per‑replicate paired ratios; geometric mean with 95% t‑CI on log scale.

## 4. Hypotheses, nulls, gates (frozen; all predictions [pcc:unverified])

Gate semantics: *support* if CI_lo ≥ prediction·(1−δ), δ=0.15; *kill* if CI_hi < kill bound; *equivalence* only if CI ⊂ [0.91,1.10]; a CI containing 1 but wider than the band is **inconclusive**. Memory/table counts are deterministic and checked exactly.

| ID | Ratio (reference/arm or as stated) | Prediction | Kill if CI_hi < |
|---|---|---|---|
| H_A1 | S1 W: NF/OI | 3 | 2.0 |
| H_A2 | table entries NF/OI | exactly 3 | deterministic |
| H_A3 | S2 M‑count NF/OI (dense) | 27 (sparse‑LA theory: 9) | 9 |
| H_A4 | S3 W NF/OI | 1 (band) | — |
| H_A5 | OI recovery W / OI S1 W | ≤0.02 | >0.10 |
| N_A1 | NF/OC | 1 (band required) | — |
| N_A2 | S1 walk steps Rnd3/NF; table Rnd3/NF; LA Rnd3/NF | 3; 1/9; 1/27 | — |
| N_A3 | rank increment from T rows | exactly 0 in every replicate | any nonzero = bug |
| H_B1 | S1 W NF/OI (B‑active) | 2 (leak flag if CI_lo>2.2) | 1.4 |
| H_B3 | S2 NF/OI | 8 | 4 |
| N_B | B‑null: refusal + NF(B‑null)/NF(A‑generic same size) | 1 (band) | — |
| H_C1–3 | Raw/Orb: S1 W; table; S2 | 3; 3; 27 | 2.0; —; 9 |
| N_C1 | Fix relations; all Fix points satisfy [N₁]P=O | 0; all | structural |
| H_C4 | Raw/RndC; Orb/RndC | 3; 1 (band) | 2.0; — |
| N_C2 | C‑nosub: Orb refused; Raw/RndC | 3 | 2.0 |
| H_D1 | rho iterations RHO‑neg/RHO‑aut (A,C) / (B) | √3 / √2; per‑iteration W overhead ≤5% | 1.3 / 1.15 |
| H_D2 | GLV doublings, total W: generic/GLV | 2.0±5%; ≥1.6 | 1.3 |
| H_D3 | Jacobian/S₃/S₄ counts | exactly §1 table | deterministic |
| E_A, E_C | end‑to‑end W(RHO‑aut, 6 targets)/W(IC arm) | ≪1 (scoped negative expected); report break‑even K* | — |

Power: pilot 6 replicates estimate σ̂ of log‑ratio; R=clamp(⌈2(1.96+1.28)²σ̂²/ln(1.1)²⌉,24,48). Caps per arm‑replicate: W≤2³⁶, memory≤2 GiB, wall≤30 min → censored.

Replay certificate `[pcc:unverified]`: manifest + per‑arm JSON (all counters, byte accounting, instance, base, relation hashes, pivot list, logs, holdout checks, sealed‑scalar reveal) + BLAKE3 root. `sefic-verify` re‑derives the instance, re‑verifies every row in E, every log, every holdout, recomputes rank with a different pivot order, and compares hashes.

## 5. Seeds manifest `experiment-seeds/v1`

- master = `7a3e9c1d5b2f8e0a4c6d2b9f1e3a7c5d0b8f6e2a9c4d1b7e3f5a0c8d2e6b4f9a` (hex, 32 bytes).
- child key = BLAKE3::derive_key(context, master), context = `"experiment-seeds/v1 <mech>/<arm>/<instance_idx>/<phase>/<replicate>"`, phases ∈ {inst, base, walk, holdout, rho, glv, planted}.
- stream = ChaCha20 (RFC 8439, nonce 0, counter 0) keyed by child key.
- uniform u64 below m: draw r; accept iff r < 2⁶⁴ − (2⁶⁴ mod m); return r mod m. Field elements: below p. Points: x‑sampling with rejection.
- Every context logs bytes consumed; the manifest fixes stream order per phase.
- Canonical ordering: bases sorted by x as integers (K elements by (x₂,x₁,x₀)), reps = min of orbit, pairs (i<j), rows sorted by hash.

## 6. Lean 4 obligations (Mathlib `WeierstrassCurve.Affine.Point`)

- **A1** `zeta_hom`: φ is a group endomorphism. **A2** `S3_semi_inv`: S₃(ζx)=ζS₃(x) from ζ³=1 (`ring`). **A3** `S3_sound`: P₁+P₂+P₃=O ⇒ S₃(x₁,x₂,x₃)=0. **A4** `eigen_cubic`: a nontrivial order‑3 automorphism of a cyclic group of prime order n>3 is [λ] with λ²+λ+1=0 in ZMod n. **A5** `orbit_six`: x≠0 ⇒ six distinct points. *Hardest missing:* A3 — Mathlib has no Semaev material; needs the explicit `addX` formula with case split P₁=±P₂.
- **B1** `iota_hom`. **B2** `x_iota_eq_neg` ∧ `example : ¬∀P, x(ιP)=x(−P)`. **B3** `mu_sq`: μ²=−1. **B4** `S3_b0_even`. *Hardest missing:* point‑level group isomorphism induced by `VariableChange` (shared with A1).
- **C1** `frob_hom`: `Point.map (frobenius K p)` is additive on the base‑changed curve. **C2** `stable_line`: (cθ)^p=cωθ. **C3** `fixed_subspace_eq_subfield`: odd k ⇒ x(P)∈F_p ↔ P∈E(F_p). **C4** zero decompositions into W_fix for R∈G∖{O}. **C5** e_{πP}=λ_πe_P. *Hardest missing:* C3 — requires F_{p²}∩F_{p^k}=F_p via `IntermediateField` degree divisibility.
- **D1** Jacobian a=0 doubling equals affine doubling after dehomogenisation. **D2** `canon` is idempotent and constant on orbits. **D3** GLV bound |k₁|,|k₂|≤C√n. **D4** a class collision yields a valid ±λ^k relation. *Hardest missing:* D3 (Gauss‑reduction norm bounds).
- **T1** scaling a row by a unit of ZMod n preserves row span ⇒ transport increment 0 (`Submodule.span` lemma).

## 7. Evidence definitions

- **Positive component evidence:** [pcc:unverified] an arm reaches E\*, agrees at r\*, passes a support gate on a named phase metric with uncensored paired comparisons; it asserts nothing about beating rho.
- **Positive end‑to‑end evidence:** E_A/E_C gate: cold‑to‑verified W of the IC arm below W of RHO‑aut on the same six targets, CI_lo>1, both uncensored. Expected not to occur at these sizes.
- **Dominated mechanism:** an arm whose every phase metric is matched or beaten by another arm at equal or lower cost (OC by NF; T by OI via N_A3; Rnd3 by OI via N_A2).
- **Score:** per arm the vector of certified phase ratios plus log₂ of the end‑to‑end W ratio to RHO‑aut with CI; used for reporting, never for gating.
- **Scoped negative:** a kill gate or structural zero rank, valid only for this solver family (pair‑table enumeration, m≤3, dense LA, frozen sizes, prime fields and F_{p³}); not an impossibility claim.
- Orbit count alone (OC) is predicted to show no gain; OI's gain, if certified, is attributed to the invariant system (fewer unknowns at unchanged yield), never to orbit count.

## 8. Prior‑art boundaries

Automorphism class‑walk rho (Wiener–Zuccherato; Gallant–Lambert–Vanstone; Duursma–Gaudry–Morain) is reproduced as the baseline, no novelty. GLV decomposition is a measured arithmetic arm only, separated from IC gains. OI/Orb implement published symmetrisation (Faugère–Gaudry–Huot–Renault); the panel contributes exact accounting, controls, and certificates, not a new method. Frobenius‑eigenvalue log relations are known; the panel's distinct claim is the orbit‑closure‑vs‑fixed‑subspace separation (H_C4, N_C1, N_C2). Isogeny transports [1−ζ],[1+ι] act on G as known scalars and conserve same‑labelled relations: N_A3 tests that they add nothing. Symmetrised Gröbner solving of S₄ systems is out of scope (no Gröbner engine).

## 9. Execution order

1. Build + unit tests (F₇, F₅ counts; op‑count tables; Lean‑stated identities checked numerically).
2. Pilot: 6 replicates of every arm incl. R0; estimate σ̂; fix R; freeze.
3. Full run A, B, C, D with caps; emit certificates.
4. Independent `sefic-verify` pass; publish manifest, certificates, gate outcomes, scores.
