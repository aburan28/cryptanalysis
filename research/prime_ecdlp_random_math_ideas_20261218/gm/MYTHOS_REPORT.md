# Prime-field ECDLP — math.GM lane report (Revision 2, bounded output)

**Plan.** Knowledge cutoff: my training data ends around mid-2025; I know nothing after that, and the assessment date is 2026-12-17, so all 2025–2026 literature is covered only by the verification queries at the end. The lane survey (additive combinatorics, exact enumeration, recurrences/EDS, symbolic dynamics, finite differences, incidence structures) found **no constructive sub-√r mechanism**; every elementary construction reduces to *coincidence harvesting* and is provably generic (GM-3). The three cards therefore deliver rigor and executable audits: GM-1 (decomposition spectrum, exact all-target census, Cauchy–Schwarz/Paley–Zygmund occupancy certificate), GM-2 (family-averaged occupancy theorem over the Weierstrass plane via fibered point counts), GM-3 (exchangeable-oracle generic lower bound with a factor-base size threshold even under a free decomposition oracle). Rejected candidates are listed with one-line reasons. No new PCC claim; all predictions are [pcc:unverified].

## 0. Lane principle and rejected mechanisms

Let `G = E(F_p)`, `n = |G|`, target prime-order subgroup `⟨P⟩` of order `r`, factor base `F ⊂ G` defined by coordinates (default `F_I = {P : x(P) ∈ I}`, `|I| = H`). Any "elementary" relation source that is not an algebraic decomposition device produces a relation only when a *generated* point with known coefficients happens to lie in `F`: density `|F|/n` per generated point, hence `≥ n|F|/|F| = n` group operations for the `|F|` relations the linear algebra needs. This is the lane's wall; GM-3 formalizes it. Rejected (all collapse to the wall or to trivial group-law identities):

| Candidate | Reason for rejection |
|---|---|
| Line/conic incidence harvesting (3/6 points summing to `O`) | Points chosen on `E` determine the last one by the group law; new relation only if it coincidentally lies in `F`. |
| EDS / elliptic-net zero sieve `W(m,n)≡0` | Zero lattice `{m+nk≡0}` has determinant `r`; locating it is BSGS/Gaudry–Schost. |
| Lattès doubling itineraries / halving trees | `[2]` and halving are scalar-trivial in a prime-order subgroup; no coordinate information about `k`. |
| QR-signature, smooth-`x`, polynomial-value factor bases | Cheap membership, but no compatibility with addition; coincidence density `|F|/n`. |
| Vieta "companion" roots of `S_3`, fixed-shift difference tables `F ∩ (F−T)` | Yield `|F|²/n` relations per `|F|` ops: cost `n/|F|` per relation. |
| Gray-code enumeration of all `m`-sums, Wagner `k`-list | No homomorphic filter on `E(F_p)`; cost `≥ |F|^{m/2}` per target, total `≥ p^{(m+2)/(2m)}·m! > √p`. |
| Cauchy–Davenport / Kneser coverage floors | Rigorous but vacuous: `|mF| ≥ m|F|−m+1` versus heuristic `|F|^m/m!`. |

## 1. State-of-the-art map (prime-field ECDLP, lane-relevant)

- **Generic baseline.** Pollard rho/kangaroo with `r`-adding walks, distinguished points, batched inversion: `(1+o(1))√(πr/2)` curve additions; rigorous mixing/collision bounds for random-partition walks (Kim–Montenegro–Peres–Tetali 2008/2010). Largest public prime-field solve I know of: 112-bit (Bos–Kaihara–Kleinjung–Lenstra–Montgomery 2009/2012). Shoup (1997) generic lower bound `Ω(√r)`.
- **Prime-field index calculus.** Semaev summation polynomials (2004) with `F_I`, `H ≈ p^{1/m}`; decomposition requires solving `S_{m+1}(x_1,…,x_m, x_Q)=0` with small-root constraints (Gröbner, Coppersmith-type, "half-interval" tricks). Published analyses (Petit–Kosters–Messeng 2016; Amadori–Pintore–Sala 2018; survey Galbraith–Gaudry 2016) find costs above `√p` for every `m`; the `1/m!` decomposition-probability heuristic is per-curve and empirical. Subexponential methods (Gaudry 2009, Diem 2011) need extension-field structure, absent over `F_p`.
- **Additive/analytic structure of coordinate sets.** Kohel–Shparlinski (2000) exponential sums over subgroups of `E(F_q)`; Shparlinski's elliptic sum–product work (c. 2008); pseudorandomness of `x(nP)` sequences. These give square-root cancellation `≪ √p log p`, i.e. nothing below `|F| ≈ √p`, which is the regime where the atlas needs rigor and where only exact enumeration (GM-1/GM-2) speaks.
- **Models and bounds.** Generic-group lower bounds do not address membership/decomposition oracles; the "free decomposition oracle" upper bound `Õ(r^{2/(m+1)})` (relations `N`, tests `N·m!r/N^m`, sparse LA `Õ(N²)`, `N=(m!r)^{1/(m+1)}`) shows the whole question is the decomposition device cost `C_D`.

---

## GM-1 — Decomposition spectrum and the additive-energy occupancy certificate

**1. Object.** For `F ⊂ G` (symmetric: `P∈F ⇒ −P∈F`), characters `χ ∈ Ĝ`:
- spectrum `F̂(χ) = Σ_{P∈F} χ(P)`; bias `β(F) = max_{χ≠1}|F̂(χ)|/|F|`;
- decomposition count `N_m(Q) = #{(P_1,…,P_m)∈F^m : ΣP_i = Q} = n^{-1}Σ_χ F̂(χ)^m χ̄(Q)`;
- `m`-fold energy `E_m(F) = Σ_Q N_m(Q)² = n^{-1}Σ_χ |F̂(χ)|^{2m}`;
- occupancy `Occ_m(F) = #{Q : N_m(Q) ≥ 1}`;
- non-degenerate count `N°_m(Q)` (tuples with `P_i ≠ ±P_j`), unordered `M_m(Q) = N°_m(Q)/m!`.

**Theorem A (unconditional, elementary).** (i) `Σ_Q N_m(Q) = |F|^m`. (ii) `Occ_m(F) ≥ |F|^{2m}/E_m(F)` (Cauchy–Schwarz); Paley–Zygmund: `#{Q : N_m(Q) ≥ θ|F|^m/n} ≥ (1−θ)²|F|^{2m}/E_m(F)`. (iii) `E_m(F) ≤ |F|^{2m}/n + |F|(β|F|)^{2m−2}` (Parseval `n^{-1}Σ_χ|F̂(χ)|² = |F|`), hence `Occ_m ≥ n/(1 + nβ^{2m−2}/|F|)`. (iv) `N_m(Q) − N°_m(Q) ≤ C(m,2)|F|·N_{m−2}(Q) + (same-point terms)`; `N°_m` is computed exactly by inclusion–exclusion over the pair-coincidence poset, each term a convolution of pushforward indicators `1_F∘[d]^{-1}`.

**Theorem B (conditional).** If `|F̂_I(χ)| ≤ C√p log p` for all `χ≠1` (follows from mixed sums `Σ_{P∈G} χ(P) e_p(a·x(P)) ≪ √p` plus Erdős–Turán completion — hypothesis `hβ`), then `Occ_m(F_I) = n(1 − O(p^m(log p)^{2m−2}/|F|^{2m−1}))`. This is nontrivial only for `|F| > p^{m/(2m−1)} > √p`; in the cryptographic regime `|F| ≈ p^{1/m}` the certificate is vacuous and **only exact enumeration applies** — stated as a finding, not hidden.

**2. Construction (exact all-target census, toy).** Input: curve with cyclic `G` (prime `n`) or `Z/n_1×Z/n_2`.
```
setup:  walk generator g: table log[P] for all P ∈ G         (n group ops)
        v[j] := 1 if x(j·g) ∈ I else 0, j ∈ Z/n
census: w := v^{*m} via length-n FFT/NTT (Bluestein for arbitrary n)
        N_m(Q) := w[log Q]  for every Q;  E_m := Σ w², Occ_m := #{w>0}
        β from the spectrum; N°_m by inclusion–exclusion (≤ 2^{C(m,2)} extra convolutions)
```
Exactness: NTT modulo a prime `> |F|^m`, or f64 FFT with rounding margin `|F|^m·n·2^{-53} ≪ 1/2` (true for `n ≤ 2^22`, `m ≤ 4`). The target `Q` enters only as an index `log Q` (toy); in a real descent `Q` enters through `x(Q)` in the Semaev test, and any decomposition is checked by the scalar multiplication `ΣP_i = Q`. Side product: a "Semaev root census" (number of `x`-tuples in `I^m` that are roots of `S_{m+1}(·, x(Q))`) for every `Q`, obtained from `N_m(±Q)` with sign-class bookkeeping — usable to measure the *recall* of Gröbner/Coppersmith solvers in the Coppersmith lane.

**3. Prior art / atlas.** Semaev 2004; heuristic `1/m!` (Gaudry, Diem); prime-field per-target Gröbner audits (PKM 2016, APS 2018). Nearest analytic tool: Kohel–Shparlinski 2000. Advances the atlas record *decomposition-probability audits*: exact all-target census in `O(n log n)` instead of per-target solving, rigorous energy/Paley–Zygmund certificate, explicit degenerate-tuple accounting, and an honest statement of where Fourier rigor dies (`|F| ≈ √p`). Not an attack: distinct from rho and from Semaev solving.

**4. Hypothesis / null.** H1: for `F_I`, `H ≈ p^{1/m}`, the empirical law of `M_m(Q)` over `Q∈G` is Poisson with mean `μ = 2^m·C(|F|/2, m)/n` (dispersion index `1 ± 3σ`, `Occ_m = n(1−e^{−μ})(1±3σ)`), and `β(F_I) ≤ 2√p log p/|F|`. H0: interval structure yields a deviation (dispersion `≠1` at `5σ`, or `β` above bound) absent in random-matched controls. What changes my mind: consistent overdispersion on intervals only ⇒ exploitable additive structure in coordinate sets, reopening constructive ideas; consistent underdispersion ⇒ every prime-field IC cost model must be charged a smaller success rate.

**5. Cost model.** Setup `O(n)` group ops + `O(n log n)` convolution, memory `8n` bytes (`n ≤ 2^26` on a laptop); online cost none. Category: **exact enumeration + rigorous bound** (lower-bound stage), zero ECDLP speedup; rho and IC baselines unaffected. Versus per-target Gröbner audits (minutes per target at `m=3,4`), the census amortizes over all `n` targets. [pcc:unverified]

**6. Experiment (Rust crate `ecdlp-gm1`).** Frozen inputs: the first five primes above `2^22`; for each, the lexicographically first `(a,b)` with `#E` prime (enumerated with the toy point counter); `m ∈ {2,3,4}`, `H = ⌈p^{1/m}⌉`, shifts `I_s = [s, s+H)`, `s ∈ {0, ⌊p/3⌋, ⌊2p/3⌋}`; seed `0x474D31` (SplitMix64). Controls: (C1) random symmetric subset of equal size, seed-matched; (C2) adversarial structured control `F_AP = {jP_0 : 1 ≤ |j| ≤ |F|/2}` (energy must blow up, occupancy collapse — sensitivity check); (C3) shuffled-coordinate control. Support gate: self-check `Σ_Q N_m(Q) = |F|^m` exact, FFT rounding margin `≥ 10×`, `≥ 45` runs. Kill: H1 dies if the dispersion index deviates `> 5σ` on `≥ 1/3` of interval runs while C1 stays within `3σ`, or `Occ_m` misses the Poisson prediction by `> 5σ`. Cap: 2 CPU-h, 8 GB. Artifacts: JSON `(p,a,b,n,gen)`, spectra moments, histograms of `M_m`, energies, seeds, git hash.

**7. Lean 4 plan.** `F : Finset G` over `[AddCommGroup G] [Fintype G] [DecidableEq G]`; `N m Q := ((Fintype.piFinset fun _ : Fin m => F).filter (fun t => ∑ i, t i = Q)).card`; `sum_N : ∑ Q, N m Q = F.card ^ m` by `Finset.card_eq_sum_card_fiberwise`; `E m := ∑ Q, (N m Q)^2`; `occ_lower : (Finset.univ.filter (fun Q => 0 < N m Q)).card * E m ≥ F.card^(2*m)` via `Finset.sum_mul_sq_le_sq_mul_sq`; Paley–Zygmund proved directly. Fourier part via Mathlib `AddChar`/finite-abelian Fourier (file names to verify). Elliptic-curve group: `WeierstrassCurve.Affine.Point` `AddCommGroup` instance (Mathlib), `Fintype` over `ZMod p` via decidable subtype. **Hardest missing lemma:** the mixed character-sum bound `|Σ_P χ(P)e_p(a·x(P))| ≤ C√p` (Bombieri/Weil) — far outside Mathlib; kept as hypothesis `hβ` so Theorem B is formalized conditionally. [pcc:unverified]

---

## GM-2 — Family-averaged occupancy law over the Weierstrass plane via fibered point counts

**1. Object.** `𝓔_p = {(a,b)∈F_p² : 4a³+27b² ≠ 0}`, `|𝓔_p| = p²−p`. Fix `I` (`|I|=H`) and `m`; `F_{a,b} = {P∈E_{a,b}(F_p) : x(P)∈I}`; `E_m(F_{a,b})`, `Occ_m` as in GM-1; family average `⟨·⟩ = |𝓔_p|^{-1}Σ_{(a,b)}`. For `x = (x_1,…,x_{2m}) ∈ I^{2m}` define the fiber varieties
- `W_x = {(a,b,y) ∈ A^{2+2m} : y_i² = x_i³ + a x_i + b, i ≤ 2m}` (a complete intersection of `2m−2` quadrics after eliminating `a,b`; dimension 2);
- `C_x = {(a,b,y) ∈ W_x : Σ_{i≤m}(x_i,y_i) = Σ_{i>m}(x_i,y_i) on E_{a,b}}` (polynomial after clearing chord–tangent denominators; generically a curve).

**Exact double counting:** `⟨E_m(F_{a,b})⟩ = |𝓔_p|^{-1} Σ_{x∈I^{2m}} #C_x(F_p)^{ns}` (superscript: nonsingular `(a,b)` only). Partition `(x, sign)`-configurations into *identically satisfied* types `T_0` (second half is a signed permutation of the first after deleting canceling pairs `{P,−P}` inside a half; the relation holds on every curve, so the fiber is 2-dimensional) and *generic* types.

**Theorem C (shape; whole statement [pcc:unverified], each step standard).**
`⟨E_m⟩ = D_m(H,p) + p·|𝓔_p|^{-1}·Σ_{x generic} c(x) + O_m(H^{2m} p^{-3/2})`,
where `D_m` is the explicit `T_0` contribution (leading term `m!⟨|F|^m⟩`, plus lower-order canceling-pair terms such as `H²` for `m=2`), `c(x) ∈ Z_{≥0}` is the number of `F_p`-rational absolutely irreducible components of `C_x`, and the error constant comes from Lang–Weil with explicit constants (Cafure–Matera) for curves of degree bounded in `m`. **Corollary (Engel/Titu form of Cauchy–Schwarz):** `⟨Occ_m⟩ ≥ ⟨|F|^m⟩²/⟨E_m⟩`. Under the key hypothesis `⟨c(x)⟩_{generic} = 1+o(1)` this gives `⟨Occ_m⟩/n ≥ H^m/(m!p)·(1−o(1))` for `H^m ≪ p`: the `1/m!` law becomes a **theorem on average over curves**, with the constant pinned by `⟨c⟩`. Markov on `⟨E_m⟩` gives the *negative* design result: no interval `I` is relation-rich beyond the random-model constant on a positive fraction of curves.

**2. Construction.** [pcc:unverified]
```
FA(p, I, m):  for (a,b) in 𝓔_p:                      (p²−p curves)
                 points via Legendre symbols            (O(p))
                 E_m(F_{a,b}) by hashed m-sums or GM-1 FFT   (O(|F|^m) or O(p log p))
                 accumulate ⟨E_m⟩, ⟨|F|^m⟩, ⟨Occ_m⟩
FE(x):        for (a,b) in 𝓔_p: test the relation for all 2^{2m} sign patterns
              → #C_x(F_p) exactly;  histogram of #C_x/p estimates c(x)
```
Total `O(p³)` field ops exact for `p ≤ 400`; sampled curves for `p ≤ 10^5`. No target `Q` appears (this is a factor-base/occupancy law); downstream relations are verified by scalar multiplication as usual.

**3. Prior art / atlas.** Per-curve heuristics (Semaev, Gaudry, Diem) and empirical prime-field audits (PKM 2016; APS 2018); Lang–Weil 1954; Cafure–Matera 2006. I know no rigorous curve-family average of decomposition statistics (verification query below). Advances the *decomposition-probability audit* record from per-curve empirical sampling to a theorem-shaped average-case statement with explicit error and degenerate-type bookkeeping; it is the correct threat model (random standardized curve, random target). Distinct from GM-1 (which is per-curve exact) by averaging over the family and by the fibered-geometry reformulation.

**4. Hypothesis / null.** H1: `⟨c⟩ = 1 ± 0.05` for `m∈{2,3}`, `H ∈ {⌈p^{1/3}⌉, ⌈p^{1/2}⌉}`, and `⟨E_m⟩` matches `H^{2m}/p + D_m` within `3×` the Lang–Weil error. H0: `⟨c⟩ ∈ {0, 2, 4, …}` systematically (e.g., `C_x` splits into twist/non-twist or sign-flip components). Change of mind: `⟨c⟩ = 2` would mean interval factor bases decompose twice as often as the Poisson heuristic on average over curves — a constant-factor correction to every prime-field IC cost model; `⟨c⟩ < 1` would tighten them.

**5. Cost model.** Exact run `O(p³)` field ops, `O(p)` memory; sampled run `O(S·p)`; no online cost. Category: **rigorous average-case lower bound + exact enumeration**; no ECDLP speedup; replaces "sample some targets on one curve" by the exact family moment. [pcc:unverified]

**6. Experiment (Rust crate `ecdlp-gm2`).** `p ∈ {101,157,211,307,401}` exact over all curves; `m∈{2,3}`; `I = [0,H)` and `[⌊p/2⌋, ⌊p/2⌋+H)`; `FE` on 2000 `x`-tuples per `(p,m)`, seed `0x474D32`. Controls: random-matched symmetric subset per curve (expected `|F|^{2m}/n + D_m`); adversarial control: `I` replaced by the `x`-set of a group AP (energy must blow up — estimator sensitivity); location null: random `x`-tuples outside `I` must give the same `⟨c⟩`. Support gate: integer identity `Σ_x #C_x = |𝓔_p|·⟨E_m⟩` reproduced exactly. Kill: `⟨c⟩ ∉ [0.8, 1.25]` consistently across `p` beyond `√p` error kills H1 (and triggers component analysis). Cap: 4 CPU-h. Artifacts: per-curve CSV `(a,b,n,|F|,E_m,Occ_m)`, fiber histograms, seeds.

**7. Lean 4 plan.** Points of `WeierstrassCurve.Affine` over `ZMod p` with Mathlib's group instance; `F_I`, `N_m`, `E_m` as finsets; the double-counting identity is a `Finset.sum_comm` / fiberwise-card statement over the finset of `(a,b,y)` tuples (purely combinatorial); the Engel/Titu inequality from `Finset.sum_mul_sq_le_sq_mul_sq`. **Hardest missing lemma:** Lang–Weil/Weil point-count bound for `C_x` and the component count `c(x)` — no Mathlib support; Theorem C is formalized with `c(x)` as a defined integer and the bound as hypothesis `hLW`.

---

## GM-3 — Exchangeable-oracle lower bound: coincidence-based index calculus is generic, with a factor-base threshold under a free decomposition oracle

**1. Object.** Shoup's generic group model: `G = Z/r` (`r` prime), random injective encoding `σ: Z/r → S`, oracles `Add`, `Neg`, equality by string comparison; instance `(σ(1), σ(k))`, `k` uniform. New oracle class: let `h: Z/r → Σ` (finite alphabet) be a random function drawn independently of `(σ,k)` from an **exchangeable** law (`law(h∘π) = law(h)` for every bijection `π` of `Z/r`); `O_h(s)` returns `h(σ^{-1}(s))` (`⊥` off the image). Instances: membership in a uniform subset of size `N` (the standard "random-like" model of `x`-interval sets), random QR-signatures, random smoothness labels, random line/conic incidence labels. Decomposition oracle `D_{F,m}(s)`: all `m`-tuples in `σ(F)^m` summing to `σ^{-1}(s)`, for `F ⊂ Z/r` uniform of size `N`.

**Theorem D (model, unconditional).** For any algorithm making `T` group-oracle queries and arbitrarily many `O_h` queries, `Pr[output = k] ≤ C·T²/r + negl` (Shoup's constant). *Proof.* With `h' := h∘σ^{-1}`, exchangeability gives `(σ, h) ≡ (σ, h'∘σ)` in law with `h'` independent of `σ` and of the same law; hence `O_h` is simulable by lazy sampling keyed on encodings (for a size-`N` subset: hypergeometric conditioning, which needs only `N, r`); the simulated algorithm is a plain generic algorithm; apply Shoup. ∎

**Theorem E.** With `D_{F,m}` in addition: `Pr[success] ≤ C·T²/r + T·N^m/r`. *Proof.* Simulate `D` by answering `∅`; the simulation fails only if a queried element has a genuine decomposition; for uniform `F` of size `N` and any fixed element the expected number of `m`-tuples summing to it is `≤ N^m/r`; union bound over `≤ T` queried elements. ∎ Hence `T ≥ min{Ω(√r), Ω(εr/N^m)}`: **for `N ≤ r^{1/(2m)}` a free decomposition oracle is useless** (`m=3`: `N ≤ r^{1/6}`). Combined with the free-oracle upper bound `Õ(r^{2/(m+1)})` at `N ≈ r^{1/(m+1)}`, the model pins the entire potential of prime-field IC on the cost `C_D` of a *non-exchangeable* decomposition device with `N ∈ [r^{1/(2m)}, r^{1/(m+1)}]`.

**2. Construction / how `Q` enters.** `Q = σ(k)` enters only as an encoding; every oracle output is a function of encodings and of the exchangeable label; an output scalar `k'` is checked by `σ(k') = Q` (one scalar multiplication on a real curve).
```
Simulator S:  map enc → label
  O_h(s): if s stored, return it; else sample from the exchangeable conditional
          (uniform-subset: hypergeometric given previous labels); store; return
  D(s):   return ∅
Claim: A^{O_h, D} and A^{S} have equal transcripts except on an event of probability ≤ T·N^m/r.
```

**3. Prior art / atlas.** Shoup 1997; Maurer 2005; generic models with auxiliary oracles (Jager–Schwenk et al. — verify). Advances the atlas record *generic-oracle bounds* precisely by (i) the exchangeability lemma (random-like coordinate predicates are simulable), (ii) the decomposition-oracle threshold `N ≤ r^{1/(2m)}`, (iii) the charging rule that an IC proposal's only non-generic resource is its decomposition device. Not a duplicate of rho lower bounds (no oracles there) nor of Semaev (this bounds what Semaev-free elementary harvesting can do). I know no stable citation for the exchangeable-oracle lemma; likely folklore.

**4. Hypothesis / null.** H: Theorems D and E hold as stated (elementary proof obligation). Null: a simulation gap (queries on never-obtained encodings — handled by `|S| ≫ r` so guessing is negligible; or conditional sampling needing hidden data — it does not). What changes my mind about *relevance*: GM-1/GM-2 showing non-exchangeable statistics of real `x`-interval sets beyond Poisson (voids the bridge to real curves), or an elementary predicate (lines/conics/EDS) yielding a device with `C_D·m!r/N^m ≪ √r` in the window.

**5. Cost model.** A lower bound; zero algorithmic cost. Output: the charging rule `total ≥ min_N [N·(m!r/N^m)·C_D(N,m) + LA(N)]`, and `≥ Ω(√r)` whenever the device is exchangeable-simulable. For Semaev + Gröbner/Coppersmith over `F_p`, `C_D` is super-polynomial in the window (PKM 2016, APS 2018), consistent with no sub-`√r` attack. Category: **rigorous lower bound (model)**.

**6. Experiment (Rust crate `ecdlp-gm3`, sanity + bridge test).** Generic-group simulator with 64-bit random encodings; three "elementary harvesting" pipelines (interval-membership `m=2` meet-in-the-middle; QR-signature density-`2^{-k}` factor base; conic 6-point incidence harvesting) with `F` defined by simulator labels, plus matched rho; `r` = first primes above `2^20, 2^22, 2^24`; 20 seeds each (base `0x474D33`). Prediction: every pipeline `≥ 0.8√(πr/2)` group ops, scaling `≥ r^{1/2}`. Bridge control: rerun with real toy curves and real `x`-interval predicates of matched density; if the real-curve version beats the simulator version by a factor growing with `r`, exchangeability fails for real coordinates (kills the bridge, not the theorem). Kill for the theorem itself: any pipeline in the pure simulator solving in `< 0.3√r` ops on `≥ 50%` of seeds (bug in proof/model). Cap: 1 CPU-h, 2 GB. Artifacts: op counters, seeds, TeX proof, Lean skeleton. [pcc:unverified]

**7. Lean 4 plan.** Deterministic-transcript generic model (Maurer style): adversary = function from transcripts to next query; state = list of linear forms `(α_i, β_i) ∈ (ZMod r)²`; equality oracle answers `(α_i−α_j) + (β_i−β_j)k = 0`. Lemma 1 (collision): distinct forms agree at `≤ 1` value of `k` (`ZMod r` field, `β_i ≠ β_j`), union bound over `T²` pairs via `Finset.card_filter_le`. Lemma 2 (exchangeability): `PMF.map (fun h => h ∘ σ.symm) (PMF.uniformOfFintype _) = PMF.uniformOfFintype _` using `Equiv.arrowCongr`. Lemma 3: expected count of `m`-tuples from a uniform `Finset` of size `N` summing to `g` is `≤ N^m/r`, counting over `Finset.powersetCard N`. **Hardest missing piece:** the interactive-oracle indistinguishability glue (no Mathlib framework for oracle machines); Lemmas 1–3 are formalizable now. Nothing to reject: here the bound, not a heuristic, is the deliverable.

---

## 2. Ranked table (expected information per unit cost)

| Rank | Item | Category | Cost | Information gained |
|---|---|---|---|---|
| 1 | GM-3 proof + simulator sanity/bridge test | rigorous lower bound (model) | ≤ 1 CPU-h + proof writing | Establishes the charging rule for the whole prime-field IC atlas; threshold `N ≤ r^{1/(2m)}`; bridge test flags any non-exchangeable coordinate effect |
| 2 | GM-1 exact census (m=2,3,4, five primes) | exact enumeration + rigorous bound | ≤ 2 CPU-h, 8 GB | Per-curve Poisson/dispersion/occupancy facts at the relevant `|F|≈p^{1/m}` scale; Semaev root census for solver recall |
| 3 | GM-2 family average (`p ≤ 401`) + fiber estimator | rigorous average-case law | ≤ 4 CPU-h | Pins the constant `⟨c⟩` in the `1/m!` law on average over curves; rigorous negative result on interval design |
| 4 | GM-1 Theorem B regime scan (`|F|` from `p^{1/3}` to `p^{2/3}`) | conditional rigor | ≤ 1 CPU-h | Locates empirically where Fourier rigor becomes non-vacuous |

## 3. Sources checked (stable where known; dates per my training data)

- I. Semaev, "Summation polynomials and the discrete logarithm problem on elliptic curves", IACR ePrint 2004/031. [pcc:unverified]
- P. Gaudry, "Index calculus for abelian varieties of small dimension and the elliptic curve discrete logarithm problem", J. Symbolic Comput. 44 (2009).
- C. Diem, "On the discrete logarithm problem in elliptic curves", Compositio Math. 147 (2011).
- C. Petit, M. Kosters, A. Messeng, "Algebraic approaches for the elliptic curve discrete logarithm problem over prime fields", PKC 2016, LNCS 9615.
- A. Amadori, F. Pintore, M. Sala, "On the discrete logarithm problem for prime-field elliptic curves", Finite Fields Appl. 51 (2018).
- S. Galbraith, P. Gaudry, "Recent progress on the elliptic curve discrete logarithm problem", Des. Codes Cryptogr. 78 (2016).
- V. Shoup, "Lower bounds for discrete logarithms and related problems", EUROCRYPT 1997, LNCS 1233; U. Maurer, "Abstract models of computation in cryptography", IMA C&C 2005.
- J.-H. Kim, R. Montenegro, Y. Peres, P. Tetali, "A birthday paradox for Markov chains with an optimal bound for collision in the Pollard rho algorithm", ANTS-VIII 2008 / Ann. Appl. Probab. 20 (2010).
- D. Kohel, I. Shparlinski, "On exponential sums and group generators for elliptic curves over finite fields", ANTS-IV 2000, LNCS 1838. I. Shparlinski, "On the elliptic curve analogue of the sum-product problem", Finite Fields Appl. 14 (2008) (verify exact title).
- K. Lauter, K. Stange, "The elliptic curve discrete logarithm problem and equivalent hard problems for elliptic divisibility sequences", SAC 2008 (basis for rejecting EDS sieves).
- S. Lang, A. Weil, "Number of points of varieties in finite fields", Amer. J. Math. 76 (1954); A. Cafure, G. Matera, "Improved explicit estimates on the number of solutions of equations over a finite field", Finite Fields Appl. 12 (2006); E. Bombieri, "On exponential sums in finite fields", Amer. J. Math. 88 (1966).
- T. Tao, V. Vu, *Additive Combinatorics*, CUP 2006 (energy, Plünnecke–Ruzsa, Cauchy–Davenport).
- J. Bos, M. Kaihara, T. Kleinjung, A. Lenstra, P. Montgomery, "Solving a 112-bit prime elliptic curve discrete logarithm problem on game consoles", IJACT 2 (2012).
- Mathlib: `WeierstrassCurve.Affine.Point` group instance; `Finset.sum_mul_sq_le_sq_mul_sq`; `PMF.uniformOfFintype`; finite-abelian Fourier files (names to verify).

## 4. Post-cutoff verification queries (to run before any atlas update)

1. "arXiv 2025 2026 additive energy elliptic curve points x-coordinate interval" and "sum-product elliptic curves prime field 2025".
2. "mixed character sums elliptic curve group character additive character x-coordinate bound" (status of Theorem B's hypothesis `hβ`).
3. "generic group model membership oracle index calculus lower bound" / "exchangeable oracle generic algorithm" (folklore status of GM-3).
4. "average over Weierstrass family decomposition probability summation polynomial Lang–Weil" (novelty of GM-2).
5. "prime-field ECDLP record 2025 2026" and "summation polynomial prime field Gröbner 2025" (baseline updates).
6. "Mathlib Lang–Weil / Weil bound / finite abelian Fourier transform 2026" and "Lean 4 generic group model formalization" (Lean plans).
7. "Petit Kosters Messeng follow-up prime field half-interval 2024 2025" (decomposition-device cost `C_D` updates feeding GM-3's charging rule).
