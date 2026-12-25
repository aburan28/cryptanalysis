# Hash-Based Signatures Lane: XMSS/XMSS^MT, WOTS+, LMS/HSS, SLH-DSA/SPHINCS+ — State of the Art and Research Leads

**Assessment date:** 2026-12-17.
**Model knowledge cutoff:** training data through approximately early 2025 (exact boundary uncertain; treat anything dated after ~Q1 2025 as unseen). Everything in §7 must be checked against primary sources for the remainder of 2025–2026.

**Labels used throughout.** [EST] established result with primary source; [VER] claim/bibliographic detail I believe correct but could not re-verify (check before citing); [EXT] extrapolation from established results; [NEW] my proposal; [pcc:unverified] new research assessment or unexecuted prediction. Nothing below should be read as "no attack found ⇒ secure".

---

## 1. Constructions, standardized parameter sets, assumptions, generic baselines

### 1.1 Common building blocks

- **WOTS+ / WOTS-TW (Winternitz OTS).** `len = len1 + len2`, `len1 = ⌈8n / lg w⌉`, `len2 = ⌊log2(len1·(w−1)) / lg w⌋ + 1`. Message digits `b_i ∈ [0, w−1]`; checksum `C = Σ_i (w−1−b_i)` encoded base-w. Signature = chain values at positions `b_i`; verification completes chains to `w−1` and compresses. With `w=16`: `n=16→len=35`, `n=24→len=51`, `n=32→len=67`. Source: Hülsing, "W-OTS+ – Shorter Signatures for Hash-Based Signature Schemes", AFRICACRYPT 2013, ePrint 2017/965 [EST]. The checksum is what makes a *single* signature non-forgeable without a second preimage: any forged digest that dominates (`d_i ≥ b_i` on all message chains) has `C' ≤ C`, and dominance on checksum chains then forces `C' = C`, i.e. `d = b` [EST, folklore argument].
- **LM-OTS** (RFC 8554): same chain principle, `w ∈ {1,2,4,8}` (digits of 1–8 bits), `p ∈ {265,133,67,34}` chains for `n=32`; randomized message hash `Q = H(I‖q‖D_MESG‖C‖M)` with signer-chosen `C`; chain function `H(I‖q‖i‖j‖tmp)` (single SHA-256 compression per step) [EST].
- **Multi-target mitigation (XMSS-T).** Every hash call is keyed/tweaked by a unique address (XMSS: PRF-derived key + bitmask; SPHINCS+/SLH-DSA: tweakable hash `T(PK.seed, ADRS, M)`; LMS: `I‖q‖i‖j` prefix). Purpose: make each of the ~2^h·len·w hash targets a *distinct function* so generic multi-target (second-)preimage search gets no `p`-fold advantage. Source: Hülsing, Rijneveld, Song, "Mitigating Multi-Target Attacks in Hash-based Signatures", PKC 2016, ePrint 2015/1256 [EST].
- **Hypertree (XMSS^MT, HSS, SLH-DSA):** `d` layers of Merkle trees of height `h/d` (`h'`), upper-layer OTS keys sign lower-layer roots. **FORS** (SLH-DSA only): `k` trees of height `a`, digest selects one leaf per tree; FORS root is the WOTS+-signed message at the bottom layer. Few-time security of FORS = "subset resilience"; it is the binding constraint on SLH-DSA parameters [EST].
- **Message digest randomization:** XMSS `r = PRF(SK_PRF, idx)`; LMS random `C`; SLH-DSA `R = PRF_msg(SK.prf, opt_rand, M)` with `opt_rand = PK.seed` (deterministic) or fresh randomness (hedged). In all three, the verifier recomputes the digest from the `r/C/R` *contained in the signature*, so a forger chooses the randomizer freely — this is the attacker's grinding knob in every construction-level attack below [EST].

### 1.2 Standardized parameter sets

**SLH-DSA (FIPS 205, Aug 13 2024; SHA2 and SHAKE families, "simple" instantiation only; "robust" and Haraka variants of the SPHINCS+ submission were dropped) [EST; wording of mode defaults VER].**

| Set | n (B) | h | d | h' | a | k | lg w | m | Cat. | pk (B) | sig (B) | Spec-claimed classical bits @2^64 sigs [VER] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 128s | 16 | 63 | 7 | 9 | 12 | 14 | 4 | 30 | 1 | 32 | 7 856 | ≈133 |
| 128f | 16 | 66 | 22 | 3 | 6 | 33 | 4 | 34 | 1 | 32 | 17 088 | ≈128 |
| 192s | 24 | 63 | 7 | 9 | 14 | 17 | 4 | 39 | 3 | 48 | 16 224 | ≈193 |
| 192f | 24 | 66 | 22 | 3 | 8 | 33 | 4 | 42 | 3 | 48 | 35 664 | ≈194 |
| 256s | 32 | 64 | 8 | 8 | 14 | 22 | 4 | 47 | 5 | 64 | 29 792 | ≈255 |
| 256f | 32 | 68 | 17 | 4 | 9 | 35 | 4 | 49 | 5 | 64 | 49 856 | ≈255 |

Sizes verified by `|sig| = n·(1 + k(a+1) + d·len + h)`; `m = ⌈ka/8⌉ + ⌈(h−h/d)/8⌉ + ⌈(h/d)/8⌉`. Hash instantiation detail that matters for structural analysis: for SHA2-192/256, `H`, `T_l`, `H_msg`, `PRF_msg` use SHA-512 (HMAC-SHA-512 for `PRF_msg`) while `F` and `PRF` use SHA-256; for SHA2-128 everything is SHA-256; SHAKE sets use SHAKE256 throughout [EST; see §2.2 for why]. FIPS 205 also defines pure (`0x00‖len(ctx)‖ctx‖M`) and pre-hash `HashSLH-DSA` (`0x01‖len(ctx)‖ctx‖OID‖PH(M)`) modes; pre-hash reintroduces a collision-resistance requirement on `PH` (§3). [pcc:unverified]

**XMSS / XMSS^MT (RFC 8391, May 2018) [EST].** `n=32` (SHA-256, SHAKE128-based with 256-bit output) and `n=64` (SHA-512, SHAKE256), `w=16`. XMSS heights `h ∈ {10,16,20}`; XMSS^MT `(h,d) ∈ {(20,2),(20,4),(40,2),(40,4),(40,8),(60,3),(60,6),(60,12)}`. Signature `XMSS-SHA2_10_256` = 2 500 B; `_20_256` = 2 820 B. NIST SP 800-208 (Oct 2020) approves only `n=32` SHA-256 and SHAKE256/256 sets plus new `n=24` "SHA-256/192" and "SHAKE256/192" sets, with hard operational requirements (key generation and signing in a validated hardware module, state never exported, index-space splitting as the only key-distribution mechanism) [EST]. SHA-512 and SHAKE128 RFC sets are not SP 800-208-approved [EST]; note that a SHAKE128 (capacity 256) instantiation has only 2^128 generic inner-state collision/second-preimage security, below the 256-bit target of `n=32` [EXT — consistent with but not stated as the rationale in SP 800-208; VER].

**LMS / HSS (RFC 8554, Apr 2019) [EST].** `LMOTS_SHA256_N32_W{1,2,4,8}`, `LMS_SHA256_M32_H{5,10,15,20,25}`, HSS with 1–8 levels. SP 800-208 adds `N24/M24` (SHA-256/192) and SHAKE256-based variants. Signature `LMS H10/W8` ≈ 1 452 B; `H20/W8` ≈ 1 772 B; HSS 2-level H10/H10/W8 ≈ 2 964 B. LMS has no forward security (private seed regenerates all leaves); XMSS as specified with BDS traversal is forward secure [EST]. [pcc:unverified]

### 1.3 Security assumptions and generic baselines

| Property (n-bit output) | Classical (queries) | Quantum (queries) | Notes |
|---|---|---|---|
| Single-target (second-)preimage | 2^n | 2^{n/2} (Grover) | Depth-limited (MAXDEPTH) Grover costs ≈ 2^n / MAXDEPTH gate-equivalents at fixed depth (Zalka parallelization) [EST] |
| p-target, single function (SM-SPR/SM-PRE) | 2^n / p | 2^{n/2} / √p | Realistic communication/memory models limit the quantum √p gain (Banegas–Bernstein, SAC 2017, ePrint 2017/789) [EST] |
| p-target, distinct functions (MM-/DM-SPR, keyed by address) | 2^n | 2^{n/2} | HRS16 lower bound O(q²/2^n) for quantum, no p-gain — the XMSS-T design point [EST] |
| Collision | 2^{n/2} | 2^{n/3} (BHT, needs qRAM) / 2^{2n/5} (Chailloux–Naya-Plasencia–Schrottenloher 2017, low qRAM) | Only relevant in pre-hash mode or if randomizer secret leaks (§2.2) [EST] |
| FORS subset-resilience (q signatures, h, a, k) | `1/Σ_γ Pr[γ]·(1−(1−2^{−a})^γ)^k` H_msg evals | ≈ square root (amplitude amplification), but predicate needs qRAM table of exposed indices | Pr[γ] ≈ Poisson(q/2^h) [EST for formula; qRAM remark EXT] |
| Winternitz 2-signature reuse (w=16, len=67) | ≈ 2^{34…40} grinding for an existential forgery | ≈ half the exponent | My estimate (§2.2), exact value is Lead L3's first deliverable [pcc:unverified] |

Reductions: XMSS/XMSS^MT and SLH-DSA have standard-model-style tight reductions to multi-target second-preimage/undetectability/PRF properties of the tweakable hash (HRS16; Bernstein–Hülsing–Kölbl–Niederhagen–Rijneveld–Schwabe, CCS 2019, ePrint 2019/1086; corrected by Hülsing–Kudinov, ASIACRYPT 2022, ePrint 2022/346); the "simple" instantiation is proven only with the tweakable hash modeled as a (quantum) random oracle [EST]. LMS has (Q)ROM proofs: Katz (SSR 2016), Fluhrer (ePrint 2017/553), Eaton (SAC 2017, ePrint 2017/607) [EST].

---

## 2. Frontier table (strongest relevant results through cutoff)

### 2.1 Security reductions, generic bounds, negative results

| Result | Source | Status | What it says / cost |
|---|---|---|---|
| XMSS-T multi-target mitigation; quantum generic bounds for SM-SPR vs MM-SPR | Hülsing, Rijneveld, Song, PKC 2016, ePrint 2015/1256, https://eprint.iacr.org/2015/1256 | [EST] | Address keying removes multi-target gain; quantum success ≤ O(q²/2^n) for multi-function properties |
| SPR ⇒ PRE via decisional SPR (DSPR) | Bernstein, Hülsing, ASIACRYPT 2019, ePrint 2019/492 | [EST] | Justifies preimage-type security of chains from second-preimage-type assumptions |
| Flaw in original WOTS+/SPHINCS+ tight proof | Kudinov, Kiktenko, Fedorov, arXiv:2002.07419 (2020; journal version 2021 [VER]) | [EST] | Original reduction step invalid; no attack implied |
| Recovered tight proof (WOTS-TW, SM-DSPR, non-adaptive multi-instance) | Hülsing, Kudinov, ASIACRYPT 2022, ePrint 2022/346 | [EST] | Bound recovered up to a factor w loss; new quantum lower bounds for multi-target properties |
| LMS ROM / QROM security | Katz SSR 2016; Fluhrer ePrint 2017/553; Eaton SAC 2017, ePrint 2017/607 | [EST] | Tight-ish ROM bounds; QROM proof for LMS |
| Subset-resilience clarification (HORS/PORS; adaptive attacks) | Aumasson, Endignoux, ePrint 2017/909; CT-RSA 2018, ePrint 2017/933 | [EST] | Adaptive chosen-digest attacks on HORS-type few-time signatures; motivates digest randomization and FORS-style partitioning |
| Two-message attacks on OTS (WOTS+ reuse) | Bruinderink, Hülsing, SAC 2017, ePrint 2016/1042 | [EST, numbers VER] | After two signatures under one WOTS+ key, existential forgery success is non-negligible; exact probabilities per w in paper |
| Quantum-access (superposition signing) security of hash-based signatures | Yuan, Tibouchi, Abe, ACISP 2023, ePrint 2022/1403 [VER] | [VER] | Positive result in a stronger model; not an attack |
| Formally verified tight SPHINCS+ proof (EasyCrypt) | Barbosa, Dupressoir, Hülsing, Meijers, Strub, ASIACRYPT 2024, ePrint 2024/910 [VER] | [VER] | Machine-checked version of the Hülsing–Kudinov argument |

### 2.2 Construction-level attacks (full-round primitives)

| Attack | Target | Cost / assumption | Source | Status |
|---|---|---|---|---|
| FORS grinding (generic subset-resilience): grind `(R, M)` until digest hits a hypertree leaf with γ prior signatures whose revealed FORS leaves cover all k indices; forged FORS sig + copied WOTS+/auth path | All SLH-DSA sets; sets the security claim | ≈2^{128…133} / 2^{193} / 2^{255} H_msg evaluations with 2^64 signatures (spec claims [VER]); no verification cost per trial (coverage check is a table lookup); quantum ≈ square root subject to MAXDEPTH and qRAM for the exposure table | SPHINCS+ spec r3.1 §security evaluation; SPHINCS+ framework paper (CCS 2019) | [EST] generic, parameter-setting attack; my recomputation for 128s gives a per-trial success ≈ 2^{−133.5} dominated by γ ≈ 7–11 [pcc:unverified] |
| Same attack at realistic signature counts | 128s with 2^40 signatures | ≈2^{191} trials (γ=1 dominates) [pcc:unverified, my computation] | — | [EXT] |
| Winternitz state reuse (XMSS/LMS index reuse, two different messages under one OTS key) | XMSS (w=16), LMS (W8, W4, W2, W1) | Forgeable-digest fraction per chain = Σ_j (2j−1)j / w³ (j=1..w): w=16 → 0.697/chain → ≈2^{−33.3} over 64 chains before checksum coupling; w=256 → ≈2/3 → ≈2^{−18.7} over 32 chains; w=2 → 0.875 → ≈2^{−49} over 256 chains; forger grinds `r/C` freely, so chosen-message forgery costs the inverse (≈2^{36} for XMSS, ≈2^{21} for LMS-W8, ≈2^{52} for LMS-W1, checksum coupling adds ~2–4 bits) [pcc:unverified; exact DP in L3] | McGrew et al., "State Management for Hash-Based Signatures", SSR 2016, ePrint 2016/357; Bruinderink–Hülsing 2017 | [EST] catastrophic class; exact numbers VER |
| Structural transfer: Merkle–Damgård internal-state collision across tweaks (Antonov observation → forgery) | SPHINCS+ round-3 SHA-256 instantiations with n ≥ 24 (category 5 analyzed in detail; category 3 affected [VER]) | Reduces concrete classical security by ≈40 bits for cat-5 SHA-256 sets; needs 2^{128}-type internal collision on the 256-bit chaining state shared by distinct `ADRS` prefixes | Perlner, Kelsey, Cooper, "Breaking Category Five SPHINCS+ with SHA-256", PQCrypto 2022, ePrint 2022/1061 | [EST] broken-and-fixed: v3.1 and FIPS 205 use SHA-512 for H/T_l/H_msg/PRF_msg at n ≥ 24 |
| SK.prf leakage (SLH-DSA) → adaptive leaf concentration | 128s | Attacker computes R for any M, grinds messages to land on one chosen leaf (≈2^{h}/q per hit, e.g. 2^{23} with q=2^{40} prior signatures), obtains ≈3·2^a signatures there so coverage → 1, then forges any target message by grinding R to hit that leaf: ≈2^{63} classical (≈2^{32} Grover queries) [pcc:unverified, my derivation] | none (misuse analysis) | [NEW][EXT] |
| SK_PRF leakage (XMSS) → collision-based forgery | XMSS n=32 | Attacker knows future `r`, finds `H_msg(r‖root‖idx, ·)` collision offline: 2^{128} classical (SHA-256) vs 256-bit target | design rationale in RFC 8391 §security; my framing | [EXT] |
| Pre-hash collision forgery | HashSLH-DSA with `PH` weaker than category | 2^{min(n_PH/2, …)} chosen-prefix collision on `PH`; honest signer signs `M`, forgery on `M'` | FIPS 205 §10 guidance [VER section] | [EST] misuse boundary |
| Full-round key recovery / forgery on any FIPS 205, RFC 8391, RFC 8554 parameter set with correct state | — | none known | — | [EST: absence; not a proof] |

### 2.3 Underlying-primitive cryptanalysis (reduced-round; none transfers to the signatures)

| Primitive | Best collision | Best (second-)preimage | Quantum | Sources |
|---|---|---|---|---|
| SHA-256 (64 steps) | 31-step practical collision (≈2^{49.8}); 39-step semi-free-start practical; 38-step SFS via programmatic SAT [VER] | 45-step preimage ≈2^{255.5} (bicliques), 52-step pseudo-preimage [VER] | 38-step collision (Hosoyamada–Sasaki, CRYPTO 2021, ePrint 2021/292) | Li, Liu, Wang, EUROCRYPT 2024, ePrint 2023/349; Mendel, Nad, Schläffer, EUROCRYPT 2013; Khovratovich, Rechberger, Savelieva, FSE 2012, ePrint 2011/286; Alamgir, Nejati, Bright 2024 [VER] |
| SHA-512 (80 steps) | 27/28-step collisions; 31-step SFS | similar biclique-class, ≈2^{511} | 39-step quantum collision [VER] | Dobraunig, Eichlseder, Mendel, ASIACRYPT 2015; Li–Liu–Wang 2024; Hosoyamada–Sasaki 2021 |
| Keccak-f[1600] / SHA-3 / SHAKE (24 rounds) | 5-round SHA3-224/256 and SHAKE128 practical; 6 rounds only for reduced-capacity variants | ≤4 rounds (algebraic/linearization) | — | Dinur, Dunkelman, Shamir, FSE 2012; Song, Liao, Guo, EUROCRYPT 2017; Guo et al., JoC 2020; Liu/Isobe/Meier-line 4-round preimages [VER] |
| MD generic | Kelsey–Schneier long-message second preimage 2^{n−k} for 2^k-block messages (EUROCRYPT 2005) | relevant only to H_msg with gigantic messages; XMSS/LMS/SLH-DSA prefix-key the digest, so the attack targets 256/512-bit states — irrelevant at standardized sizes | — | [EST] |

Bottom line: full-round SHA-256/SHA-512/SHAKE256 have no collision, preimage, or second-preimage attack better than generic; reduced-round results reach ≤39/80 steps and ≤6/24 rounds. Hash-level cryptanalysis is irrelevant to FIPS 205 / RFC 8391 / RFC 8554 security today [EST].

### 2.4 Implementation attacks

| Class | Result | Target / assumption | Source | Status |
|---|---|---|---|---|
| Fault — "grafting trees" | Single transient fault anywhere in subtree-root computation makes an upper-layer WOTS+ key sign a wrong root; with one correct and one faulty signature through the same OTS key, attacker grafts a chosen subtree → universal forgery | SPHINCS/SPHINCS+/SLH-DSA (stateless recomputation each signature); XMSS^MT/HSS only if upper-layer signatures are recomputed rather than cached | Castelnovi, Martinelli, Prest, PQCrypto 2018, ePrint 2018/102 | [EST] practical class |
| Fault — practical | Voltage/clock glitching on Cortex-M4 and FPGA reproduces grafting; large fault window (10^5–10^6 hash calls) | Genêt, Kannwischer, Pelletier, McLauchlan, ePrint 2018/674; Amiet, Leuenberger, Curiger, Zbinden, DSD 2020 | [EST] |
| Fault countermeasure analysis | Several intuitive countermeasures (sign-then-verify, partial redundancy) are insufficient; quantified; recommendations | Genêt, TCHES 2023(2), ePrint 2023/042 | [EST; details VER] |
| DPA on PRF/chain functions | SHA-256 compression leaking during PRF(SEED, ADRS) with attacker-known varying ADRS recovers the secret-dependent chaining value ⇒ full key recovery in lab setting | Kannwischer, Genêt, Butin, Krämer, Buchmann, COSADE 2018, ePrint 2018/673 | [EST] lab-practical on unprotected software |
| DPA on Keccak keyed modes (relevant to SHAKE PRF with SK.seed absorbed alongside varying ADRS) | Taha, Schaumont, "Side-Channel Analysis of MAC-Keccak", HOST 2013 [VER] | [EST class] |
| RNG/seed | Low-entropy SK.seed ⇒ exhaustive key search; low-entropy opt_rand only degrades to deterministic mode | FIPS 205 §9 (3n random bytes at keygen) | [EST] |
| State synchronization | Backups, VM snapshots, HA replicas, crash-before-persist all cause index reuse | McGrew et al. 2016; SP 800-208 §§6–8; Kampanakis–Fluhrer ePrint 2017/349 | [EST] |

---

## 3. Consensus, disagreements, and misleading comparisons

**Actually broken (and status).** (i) SPHINCS+ r3 SHA-256 instantiations with n ≥ 24: concrete security below claim via internal-state collision; fixed in v3.1/FIPS 205 [EST]. (ii) Original SPHINCS+ tight proof: flawed, repaired with factor-w loss; no attack [EST]. (iii) Unprotected implementations: fault grafting (SLH-DSA, stateless) and DPA on PRF (XMSS, SPHINCS) are lab-practical [EST]. (iv) Stateful index reuse: practical forgery at ≈2^{21}–2^{52} grinding depending on w (my estimates; L3 computes exactly) [pcc:unverified].

**Reduced-round or toy-only.** All SHA-2/SHA-3 cryptanalysis (§2.3). No reduced-round *signature* forgery experiments with exact verification exist in the public literature to my knowledge [VER] — L5 fills this.

**Open.** (a) Tightness of quantum multi-target bounds in cost models with MAXDEPTH, qRAM, and communication (the FORS-grinding predicate needs the exposure table). (b) Whether the "simple" instantiations' keyed-MD/sponge constructions are indifferentiable/multi-target-SPR up to 2^n for n=32 with 512-bit states (boundary case: internal collision 2^{256} = 2^n). (c) Exact security of FORS under side information (partial R leakage, index leakage). (d) Fault-robust stateless signing without state. (e) Smaller SLH-DSA parameter sets for bounded signature counts — NIST solicited input ~2024–2025 [VER].

**Disagreements / parameter choices.** 2^64-signature design assumption (conservative for most deployments, forces 8–50 KB signatures) vs bounded-use variants; "s" vs "f"; SHA2 vs SHAKE (SHA-NI speed vs sponge hardware/side-channel profile); XMSS (standard-model proof, bitmasks, ≈6 compressions per chain step by RFC 8391 definitions) vs LMS (ROM proof, 1 compression per step); w=16 fixed in XMSS vs W8 default in LMS (W8 is ≈2^{15} times easier to forge after index reuse than w=16, and W1 ≈2^{16} times harder — robustness-vs-size tradeoff rarely stated) [pcc:unverified]; SP 800-208's hardware-only mandate vs operational reality; CNSA 2.0's restriction to single-tree LMS/XMSS [VER].

**Misleading comparisons to avoid.** (1) Equating SLH-DSA "bits" (hash evaluations, 2^64-signature model) with NIST category gate counts (AES-128 ≈ 2^{143} gates): different units; 128f's ≈128 is not "below category 1". (2) "SHA-256 is 128-bit collision resistant, so SLH-DSA-SHA2-256 is 128-bit": pure mode needs no collision resistance; only pre-hash mode does. (3) Quantum "halves everything": multi-function targets, MAXDEPTH, and qRAM each erode the √ gain. (4) XMSS 2.5 KB vs SLH-DSA 7.9–50 KB without pricing state management. (5) Reduced-step SHA-256 collisions as evidence against SLH-DSA/XMSS. (6) "Deterministic signing is insecure": it is EUF-CMA-secure; the cost is fault/SCA exposure (repeatable computations) — and the grafting attack applies to top hypertree layers regardless of randomization because those OTS keys are shared by all signatures. (7) Comparing a forgery cost that excludes per-trial verification to one that includes it; FORS grinding needs no verification per trial, while reuse-grinding needs only a digit check. [pcc:unverified]

---

## 4. Tooling, reproducible artifacts, gaps

**Reference / production code.** SPHINCS+ reference and optimized C (github.com/sphincs/sphincsplus), PQClean, SUPERCOP/libpqcrypto; xmss-reference (joostrijneveld); Cisco `hash-sigs` (LMS/HSS, Fluhrer); NIST ACVP/CAVP SLH-DSA test vectors; liboqs; OpenSSL ≥3.5 SLH-DSA [VER post-cutoff]. **Rust:** `slh-dsa` (RustCrypto), `fips205`, `hbs-lms` (Fraunhofer AISEC LMS/HSS), `pqcrypto-sphincsplus` bindings; `sha2`/`sha3` crates (no step-reduced variants — must be forked for L5/L3). **Solvers:** CaDiCaL/Kissat (CDCL, programmatic propagation via IPASIR-UP), CryptoMiniSat (Gauss–Jordan XOR), OR-Tools CP-SAT (lazy clause generation + native linear/PB), Bitwuzla (bit-vector SMT), ApproxMC/GANAK (model counting). **Fault/SCA:** ChipWhisperer; no public SLH-DSA/XMSS leakage or fault evaluation suite [VER]. **Parameter evaluation:** the SPHINCS+ team's parameter script (in the spec repository [VER]) computes the subset-resilience formula but not depth-constrained quantum costs or qRAM tradeoffs.

**Gaps.** No public harness that (a) takes partial exposures (reuse, faults, leakage) and emits a signature accepted by an independent standard verifier; (b) computes exact (not Monte-Carlo) post-reuse forgery costs with checksum coupling; (c) models stateful state machines under crash/replica scenarios with executable tests; (d) runs toy/reduced-primitive instantiations with exact verification to measure proof tightness; (e) unifies multi-target classical/quantum accounting across the three standards.

---

## 5. Research leads

All cost models count `H` = one evaluation of the scheme's underlying hash on a ≤2-block input (SHA-256: 1–2 compressions ≈ 2^{12}–2^{13} bit operations); CPU-seconds assume ≈2^{24} H/s per core for SHA-256 with SHA-NI, ≈2^{23} for SHAKE256 [EXT]. All leads are [NEW][pcc:unverified]. Implementation language: Rust (workspace `hbs-cryptanalysis`), with C reference verifiers for cross-checks.

### L1 — MTCAL: Multi-target cost-accounting ledger (classical + depth-constrained quantum)

- **Mechanism / stage replaced.** Replaces the spec's single-number "bit security" with a machine-generated ledger enumerating every target class per parameter set: `H_msg` grinding (FORS), WOTS+ chain nodes (per layer, per chain position), Merkle nodes, FORS leaves/roots, PRF outputs; each tagged single-function vs distinct-function; each priced classically (2^n/p or 2^n), quantum-query (2^{n/2}/√p or 2^{n/2}), and quantum-gate under MAXDEPTH ∈ {2^{40}, 2^{64}, 2^{96}} with parallel-Grover inflation; plus the qRAM size the FORS predicate needs and the probability-mass loss when the exposure table is truncated to the top-T leaves by γ.
- **Prior-art boundary.** HRS16 and Hülsing–Kudinov give the bounds; the SPHINCS+ spec computes FORS only; Banegas–Bernstein price multi-target preimage. No source combines them per parameter set with qRAM/depth tradeoffs or covers XMSS^MT/HSS layers symmetrically.
- **Hypothesis.** For every FIPS 205 set the FORS-grinding line dominates classically by ≥ 2^{20} margin over the next line, but under MAXDEPTH = 2^{40} the quantum ordering changes: table-truncated FORS grinding with T ≤ 2^{20} entries loses ≥ 30 bits of success mass for 128s, making distinct-function WOTS+ preimage (2^{64} Grover, unbounded parallelism) the cheaper quantum line.
- **Cost model.** Setup: implement exact Poisson/binomial sums (big-rational, ~10^3 terms) per set: < 1 CPU-s. Online: none. Memory: negligible.
- **Smallest discriminating experiment.** Reproduce the six spec bit-security numbers to ±0.5 bit; then emit the depth-constrained table for 128s/128f and the T-truncation curve `T ↦ −log2(success per trial)`.
- **Baseline & controls.** Baseline: spec table [VER]. Positive control: 2^64 signatures, unlimited qRAM must reproduce ≈ half the classical exponent. Negative control: a deliberately mis-keyed variant (no PK.seed/ADRS) must show the √p multi-target gain reappear.
- **Support gate.** Ledger reproduces spec numbers; truncation curve shows ≥ 30-bit loss at T = 2^{20} for 128s.
- **Kill.** If the truncation loss is < 8 bits (i.e., mass concentrates in few high-γ leaves), the qRAM argument is moot — record and drop.
- **Resource limit.** 2 engineer-days; no compute.
- **Certificate.** JSON ledger with every term, hashes of inputs, and a Sage/Python recomputation cross-check; replayable by `cargo run -p mtcal -- --set 128s --maxdepth 40`.
- **Proof obligations.** Lemma that each ledger line is an upper bound on adversary success given the corresponding HRS16/HK22 theorem; formal statement of the truncated-table attacker and its success as a sub-sum of the spec formula.

### L2 — TTS: Tree/topology-aware target selection and side-information amplification

- **Mechanism.** Models an adversary that chooses *which* leaf/subtree/OTS key to attack using observable structure: γ-distribution of leaves (exact balls-into-bins, not Poisson approximation), shared top-layer OTS keys in XMSS^MT/HSS/SLH-DSA (an "exposure index" = number of signatures that reuse a given OTS key: 2^{h−h'} for the top layer), and partial side information (leaked SK.prf, leaked `idx_tree`, leaked R bits). Produces, per scheme, the cheapest forgery as a function of (q, leakage model). [pcc:unverified]
- **Prior-art boundary.** Spec formula assumes uniform digests; Aumasson–Endignoux treat adaptive HORS without randomization; no published quantification of SK.prf-leak or partial-R-leak attacks on SLH-DSA; "exposure index" framing for fault targeting is implicit in Genêt 2023 but not computed per parameter set.
- **Hypothesis.** (a) Exact max-load analysis changes the spec numbers by < 0.5 bit (Poisson suffices). (b) With SK.prf known and q = 2^{40} honest signatures, 128s forgery costs ≈ 2^{63}·H online plus ≈ 2^{37}·H and ≈ 2^{14} adaptive signature queries. (c) Leakage of 16 bits of `idx_leaf` per signature (e.g., via timing of FORS/WOTS path) reduces the grinding cost by exactly those 16 bits only if the attacker can also bias R — i.e., not at all for an honest signer; this separates "leakage of index" (harmless) from "leakage of SK.prf" (catastrophic).
- **Cost model.** Setup: exact DP over bins (2^h too large → use Poisson with tail bounds, verified on toy h ≤ 24 by exact computation, 2^{24} bins × 10 ms). Online experiments at toy scale: h=16, a=4, k=6, n=16 lab key: attacker with SK.prf concentrates ≈ 3·2^a = 48 signatures on one leaf (each ≈ 2^{16}/q grinding) then forges in ≈ 2^{16} H: seconds.
- **Smallest discriminating experiment.** Toy SLH-DSA (own Rust implementation parameterized by (n,h,d,a,k)) with FIPS 205 hash instantiation: run the SK.prf-leak attack; forged signature must verify under an unmodified verifier compiled with the toy parameters.
- **Baseline & controls.** Baseline: generic FORS grinding at the same toy parameters (measure trials to forge; compare to formula). Positive control: SK.seed leak (trivial forgery). Negative control: attacker without SK.prf must not beat the formula within 2× (Monte-Carlo 100 runs).
- **Support gate.** Measured trial counts within factor 2 of predictions over 100 trials for both attacks; verified forgery.
- **Kill.** If the SK.prf-leak attack does not beat generic grinding at toy scale by the predicted factor (≥ 2^{(h−a)} … adjust per toy set), the derivation is wrong — publish the correction.
- **Resource limit.** 4 engineer-days, ≤ 100 core-hours.
- **Certificate.** Transcript (key, all signature queries, forged (M, σ)), verifier exit code, seeds; replay script.
- **Proof obligations.** Theorem: EUF-CMA security of SLH-DSA given SK.prf is bounded above by 2^{h}·(cost of hitting a fully-exposed leaf) — i.e., SK.prf is a "security-critical" secret with a proven degradation bound; and a statement that `idx` leakage alone does not reduce the spec bound.

### L3 — CHAINSAT: Exact WOTS+/LM-OTS exposure analysis, and digit-constrained preimage search on reduced-step hashes with SAT/CP/SMT

- **Mechanism.** Two layers. (A) *Exact combinatorics without solvers*: dynamic programming over the checksum value (64 digits × 961 sums × 16 choices ≈ 10^6 operations) gives the exact forgeable fraction `φ(E)` for any exposure pattern E (vector of exposed chain positions, from k ≥ 2 reused signatures or fault-induced partial leakage), for XMSS w=16 and LM-OTS W1–W8, including checksum coupling; this replaces the Monte-Carlo/approximate numbers in the literature and gives chosen-message forgery cost `1/φ(E)` with free `r/C` grinding. (B) *Solver layer*: for reduced-step SHA-256 (and reduced-round Keccak for SHAKE sets), search for a message/randomizer whose digest is *dominated* by E, i.e., a digit-constrained preimage with a linear checksum constraint — a problem where generic grinding costs 2^{−log2 φ(E)} but a solver may exploit the reduced primitive. [pcc:unverified]
  - **Encoding size.** SHA-256 step: ≈9 modular 32-bit additions (≈450 clauses each with full-adder Tseitin), Ch/Maj/Σ ≈ 1k clauses; message schedule ≈ 1.4k ⇒ ≈ 6.5k clauses/step; 24 steps ≈ 160k clauses, ≈ 30k variables. Digit dominance `d_i ≥ m_i`: 4-bit lexicographic comparator per digit, ≈ 10 clauses × 67. Checksum: `Σ(15−d_i)` over 64 digits (range 0..960) equal to `256c2+16c1+c0` with the checksum digits also dominance-constrained — as a PB constraint via sequential weight counter ≈ 60k aux variables, or via a totalizer, or natively in CP-SAT. Keccak-f: θ ≈ 16k, χ ≈ 10k, ρ/π free ⇒ ≈ 30–40k clauses/round; 4 rounds ≈ 150k.
  - **Solver-specific advantages.** CaDiCaL/Kissat with IPASIR-UP programmatic propagation (the technique behind Alamgir–Nejati–Bright's 38-step SFS [VER]) for carry-chain reasoning; CryptoMiniSat's Gauss–Jordan for XOR-dense σ/θ layers; CP-SAT for the integer checksum and lexicographic digit domains (LNS finds dominated digests fast but handles the hash poorly); Bitwuzla for word-level modular addition rewriting before bit-blasting; ApproxMC as a cross-check of φ(E) on toy w.
- **Prior-art boundary.** Bruinderink–Hülsing give two-message probabilities (closed-form/Monte-Carlo [VER]); SAT preimage work on SHA-256 stops around 21–24 steps unconstrained (Nejati et al. 2017 [VER]); no work combines digit-dominance + checksum constraints with reduced-step hashing, nor exact DP with checksum coupling for LM-OTS W1–W8.
- **Hypotheses.** (H1) XMSS w=16, two uniformly random reused signatures: `φ ≈ 2^{−36 ± 2}`; LM-OTS W8: `2^{−21 ± 1}`; W1: `2^{−52 ± 2}`. (H2) For ≤ 20-step SHA-256, CDCL with programmatic propagation finds dominated digests for E with `−log2 φ(E) ≈ 60` (one-signature-plus-partial-fault patterns) in < 24 h where generic grinding needs 2^{60} H ≈ 2^{36} CPU-s; for ≥ 28 steps it fails (expected: reduced-step preimage resistance recovers quickly).
- **Cost model.** (A) < 1 CPU-s per E. (B) per instance: encoding 1 s; solve 10 s–24 h; memory < 8 GB.
- **Smallest discriminating experiment.** (A) Compute φ for XMSS two-message exposure; validate by brute force on a lab key: grind `r` for a chosen message until dominance, assemble forged WOTS+ signature + copied auth path, verify with xmss-reference. (B) 16-step SHA-256 with a 2-signature pattern (≈36 bits): SAT solution vs GPU/CPU brute-force (2^{36} H ≈ 1 CPU-hour) — positive control where both must succeed; then scale steps to find the crossover.
- **Baseline & controls.** Baseline: brute-force grinding with the same constraints (Rust, SHA-NI). Positive: 1-step hash (trivially invertible). Negative: single-signature exposure must be UNSAT except the original digest (checksum lemma) — the solver must prove UNSAT or return the original.
- **Support gate.** (A) forged XMSS signature verified; φ matches brute-force rate within 10% at 10^4 successes. (B) solver beats brute-force wall-clock by ≥ 10× at some step count ≥ 18.
- **Kill.** (B) killed if no solver family beats brute force at ≥ 16 steps; (A) cannot be killed (it is a computation), only published.
- **Resource limit.** 8 engineer-days; 2 000 core-hours; 1 GPU-day for brute-force baselines.
- **Certificate.** DRAT/LRAT proofs for UNSAT single-signature instances (checked with `drat-trim`); satisfying assignments replayed through an independent SHA-256 implementation; forged signatures with verifier exit codes.
- **Proof obligations.** Formal lemma: dominance on all `len` chains with the WOTS+ checksum ⇒ digest equality (machine-checkable in Lean/EasyCrypt); correctness of the DP (φ equals the counted fraction); clear statement that step-reduced results carry no implication for full SHA-256.

### L4 — STATEX: State-reuse/synchronization proof and executable harness on lab keys

- **Mechanism.** A formal state-machine model (TLA+/Alloy) of a stateful signer with persistent index, in-memory BDS state, crash/restart, backup/restore, and multi-replica index splitting (SP 800-208 §7), with the safety property "no index is used twice". Model checking enumerates violating traces; each violating trace is compiled into a Rust test that drives `hbs-lms` or an XMSS implementation through the trace on a lab key, then invokes the L3 forgery pipeline and an independent verifier. Also a verifier-side monitor that flags duplicate `q/idx` under one public key. [pcc:unverified]
- **Prior-art boundary.** McGrew et al. 2016 and SP 800-208 describe hazards prose-style; IETF pquip state-management draft [VER] likewise; no model-checked model with executable forgery tests exists to my knowledge.
- **Hypothesis.** Every "persist-after-release" or "restore-from-snapshot" trace yields index reuse; with the L3 pipeline, a verifying forgery is produced within 2^{22} H for LMS-W8 and 2^{38} H for XMSS lab keys; the index-splitting scheme of SP 800-208 is safe under crash faults but unsafe under a single mis-provisioned overlapping range (model finds it in < 10 s).
- **Cost model.** Modeling: 3 engineer-days. Model checking: minutes. Forgery runs: LMS-W8 ≈ 2^{22} H ≈ seconds; XMSS ≈ 2^{38} H ≈ 2^{14} CPU-s ≈ 5 core-hours.
- **Smallest discriminating experiment.** Single-replica crash-before-persist trace → two LMS signatures with the same `q` on different messages → forgery of an attacker-chosen message verified by Cisco `hash-sigs` verifier.
- **Baseline & controls.** Baseline: correct persist-before-release implementation (model proves property; harness produces no reuse; forgery pipeline must fail within the budget). Positive control: deliberately replayed index. Negative control: same-message reuse (identical signature, no forgery possible — confirms leak is message-dependent).
- **Support gate.** Verified forgery from a model-generated trace; monitor detects it from signatures alone.
- **Kill.** If the model checker cannot express HSM-level persistence semantics faithfully (atomicity assumptions dominate), replace with a Rust property-based harness and retain only the executable part.
- **Resource limit.** 6 engineer-days, 50 core-hours.
- **Certificate.** TLA+ counterexample trace + Rust test transcript + verifier output; lab keys only, published.
- **Proof obligations.** Invariant proof in the model that persist-before-release ⇒ no reuse; theorem relating ≥2 reused signatures to the exposure vector E consumed by L3.

### L5 — REDFORGE: Reduced-primitive and toy-instantiation forgeries with exact verification

- **Mechanism.** Parameterize SLH-DSA/XMSS/LMS Rust implementations by (a) hash output size n ∈ {4,…,8} bytes with the *standard* full-round hash truncated, and (b) step-reduced SHA-256 / round-reduced Keccak; run the known construction-level attacks (FORS grinding; WOTS+ distinct-function preimage via brute force; Perlner–Kelsey–Cooper internal-collision structural attack reproduced on a toy MD hash with 64-bit state) and compare measured costs to the proof bounds — a tightness measurement, not a security claim. Includes the "fix check": the same structural attack against a toy with state ≥ 2× output must fail at the predicted cost. [pcc:unverified]
- **Prior-art boundary.** No published exact-verification forgery experiments at toy scale for SLH-DSA; PKC22 attack was analytical (no implementation reported [VER]).
- **Hypothesis.** Measured FORS-grinding trials match the spec formula within ×2 for toy (h=20, a=6, k=8, n=4); measured distinct-function preimage cost on WOTS+ nodes is 2^{8n} per target independent of the number of targets (±20%) while a deliberately un-keyed variant shows the 1/p gain; the toy MD internal-collision forgery succeeds at ≈ 2^{32} H for a 64-bit state and fails to beat 2^{64} with a 128-bit state.
- **Cost model.** Toy FORS: 2^{20–28} H per forgery, seconds–minutes. Multi-target preimage at n=4: 2^{32} H per target, ≈ 2^{8} CPU-s. Structural attack: 2^{32} H + 2^{32}·16 B memory table (64 GB — use distinguished-point collision search, memory ≪ 1 GB). Step-reduced full-size n=32 experiments: not expected to be practical; included only as negative controls with time-outs.
- **Smallest discriminating experiment.** Toy MD internal-collision forgery with exact verification by the toy verifier (same code path as FIPS 205 Algorithm 20 `slh_verify_internal`, parameterized).
- **Baseline & controls.** Baseline: generic bounds from L1 at toy parameters. Positive: n=4 brute-force preimage. Negative: SHA-512-pattern (state 2×n) toy must not be broken below 2^{8n}.
- **Support gate.** All three measured/predicted ratios in [0.5, 2].
- **Kill.** If toy measurements deviate by > 4× from bounds in the *insecure* direction, there is a modeling error or a real gap — escalate rather than kill; if deviations are in the secure direction, record tightness gap.
- **Resource limit.** 10 engineer-days; 500 core-hours.
- **Certificate.** Forged signatures + toy verifier exit codes + parameter files; distinguished-point collision transcripts.
- **Proof obligations.** Statement that toy results scale only via the proven bounds; a lemma computing the structural-attack cost as a function of state size `s` and output `n` (≈ 2^{s/2} when s < 2n, else ≥ 2^n).

### L6 — ROBUSTCMP: Comparative SLH-DSA / XMSS^MT / HSS robustness under identical failure models

- **Mechanism.** A matrix: failure events {single transient fault in subtree-root computation; stuck-at RNG (opt_rand/C constant); state rollback by 1 and by k; seed with 40 bits of entropy; SK.prf/SK_PRF leak; `idx` leak} × schemes {SLH-DSA-128s/f, XMSS^MT 20/2 and 60/12 with and without cached upper-layer signatures, HSS H10/H10 W8 and W1} → cell = expected attacker cost (H) to a verified forgery + number of required signatures + whether the attack is message-chosen. Fills cells from L1–L5 outputs, with fault experiments simulated in software (bit-flip injection in the Rust hash wrapper). [pcc:unverified]
- **Prior-art boundary.** Genêt 2023 covers faults on SPHINCS+; Kampanakis–Fluhrer compare LMS/XMSS operationally; no unified quantitative matrix exists.
- **Hypothesis.** (a) Stateless SLH-DSA is strictly worse than cached-state XMSS^MT under single faults (≈ 2^{10}-signature window vs none) but immune to rollback where XMSS^MT/HSS fail at ≈ 2^{36}/2^{21} H; (b) W1 LM-OTS is ≥ 2^{30}× more rollback-robust than W8; (c) deterministic SLH-DSA changes fault cost only at non-top layers (top layer shared regardless).
- **Cost model.** Simulated faults: 10^5 signatures × 2^{1} fault positions × 2^{7}-core-s each ≈ 300 core-hours; forgery costs as in L3/L4.
- **Smallest discriminating experiment.** Single-bit fault injected into a random `H` call during SLH-DSA-128f toy signing of two messages whose paths share the top tree; graft a chosen subtree; verify.
- **Baseline & controls.** Baseline: Genêt et al. 2018 success rates [VER]. Positive: fault in the top-tree root for deterministic mode. Negative: fault in the FORS computation only (should not yield OTS reuse).
- **Support gate.** ≥ 90% of cells filled with reproducible numbers; grafting forgeries verified.
- **Kill.** If simulated fault models cannot be mapped to any published physical fault rate, present the matrix as "per-fault" rather than "per-attempt" and drop physical-cost claims.
- **Resource limit.** 8 engineer-days; 400 core-hours.
- **Certificate.** CSV matrix with per-cell transcript hashes; forged signatures.
- **Proof obligations.** For the "cached upper-layer signatures" claim: lemma that a stateful signer emitting at most one signature per OTS key cannot be grafted by root-computation faults (the attack needs two).

### L7 — PRFLEAK: Simulated leakage of address-driven PRFs (SHA-256 vs SHAKE256 instantiations)

- **Mechanism.** Hamming-weight/Hamming-distance leakage simulation (with Gaussian noise) of `PRF(PK.seed, SK.seed, ADRS)` for FIPS 205 SHA2 (SK.seed in the second block with varying ADRS) and SHAKE (single absorb containing PK.seed, ADRS, SK.seed) and of RFC 8391's `PRF(SEED, ADRS)`; CPA on first-round intermediates to recover the secret-dependent state; count traces-to-recovery; evaluate shuffling/masking costs. Software only (no claims about physical devices).
- **Prior-art boundary.** Kannwischer et al. 2018 did real-trace DPA on XMSS/SPHINCS-2015 SHA-256 PRF; FIPS 205 SHA2/SHAKE PRF input layouts differ and were not analyzed in that work; Keccak DPA literature exists (Taha–Schaumont) but not applied to the SLH-DSA address pattern.
- **Hypothesis.** Under equal SNR, the SHAKE layout needs fewer traces (secret meets varying public bits in χ of round 1), the SHA2 layout needs traces proportional to the number of distinct ADRS values seen (≈ 2^{10}–2^{14} at SNR 1); both give full key recovery once the secret state is known.
- **Cost model.** Trace simulation: 2^{16} traces × 2^{10} samples, seconds; CPA: minutes.
- **Smallest discriminating experiment.** SNR sweep for both layouts; report traces-to-80%-success.
- **Baseline & controls.** Baseline: unprotected AES-128 first-round CPA (known trace counts). Positive: known-key verification of recovered state. Negative: random (non-address) inputs — should not change SHA2 results but may for SHAKE.
- **Support gate.** Full SK.seed-equivalent recovery in simulation for both layouts at SNR ≤ 1 within 2^{16} traces.
- **Kill.** If no leakage model yields recovery below 2^{20} traces at SNR 1, publish as negative (simulation-only) result.
- **Resource limit.** 5 engineer-days; 20 core-hours.
- **Certificate.** Simulation seeds, trace generator hash, recovered state equality check.
- **Proof obligations.** None cryptographic; document explicitly that simulation results are not device results.

---

## 6. Prioritized next-action table

| Priority | Action | Lead | Output | Effort |
|---|---|---|---|---|
| 1 | Exact DP for φ(E) (XMSS w=16, LM-OTS W1–W8) + verified XMSS/LMS reuse forgeries on lab keys | L3(A), L4 | numbers replacing §2.2 estimates; forged signatures | 3 days |
| 2 | MTCAL ledger reproducing spec bits; depth/qRAM curves | L1 | JSON ledger, §1.3 refresh | 2 days |
| 3 | Toy SLH-DSA + SK.prf-leak attack + structural-attack reproduction | L2, L5 | verified forgeries, tightness ratios | 6 days |
| 4 | Robustness matrix with simulated faults | L6 | CSV matrix | 8 days |
| 5 | CHAINSAT solver layer on 16–24-step SHA-256 | L3(B) | crossover step count or kill | 8 days |
| 6 | TLA+ state model | L4 | counterexample traces | 3 days |
| 7 | PRF leakage simulation | L7 | traces-to-recovery curves | 5 days |

---

## 7. Post-cutoff verification required (2025–2026)

1. "FIPS 205 errata OR update site:csrc.nist.gov 2025 2026" — confirm no parameter/hash-instantiation changes; confirm wording on deterministic vs hedged default (§1.2 [VER]). [pcc:unverified]
2. "NIST SLH-DSA additional parameter sets fewer signatures" (pqc-forum, csrc.nist.gov 2025–2026) — status of small-signature/bounded-use variants.
3. "SP 800-208 revision 2025 2026" and "CNSA 2.0 FAQ LMS XMSS multi-tree" — operational requirements and HSS/XMSS^MT status.
4. IACR ePrint 2025–2026 queries: "SLH-DSA", "SPHINCS+", "FORS", "XMSS", "LMS", "hash-based signature fault", "hash-based signature side-channel", "subset resilience", "multi-target quantum preimage".
5. "SHA-256 collision steps record 2025 2026" (EUROCRYPT/CRYPTO/ASIACRYPT/FSE 2025–2026) and "SHA-3 preimage rounds 2025 2026" — update §2.3.
6. "Alamgir Nejati Bright SHA-256 programmatic SAT" — venue and step count [VER].
7. "Bruinderink Hülsing Oops I did it again WOTS+ w=16 probability" — exact two-message figures to replace estimates.
8. "Perlner Kelsey Cooper category three SHA-256 SPHINCS+" — whether n=24 sets were quantified.
9. RFC numbers for: SLH-DSA in CMS and X.509 (LAMPS), HSS/XMSS in X.509 (RFC 9708 [VER]), "Additional Parameter Sets for LMS" (Fluhrer–Dang) [VER]; IETF pquip hash-based-signature state management draft status [VER].
10. "Barbosa Dupressoir Hülsing Meijers Strub SPHINCS+ formally verified" and any 2025–2026 Jasmin/EasyCrypt verified XMSS/SLH-DSA implementations [VER].
11. "Yuan Tibouchi Abe quantum-access hash-based signatures" — venue/ePrint id [VER].
12. "OpenSSL 3.5 SLH-DSA", "BoringSSL SLH-DSA", "Go crypto slhdsa", "RustCrypto slh-dsa release" — tooling §4.
13. "SPHINCS+ parameter evaluation script repository" — existence/location [VER].
14. "ISO/IEC 14888-4 hash-based signatures" status [VER].
15. Any disclosed real-world state-reuse incidents (LMS/XMSS) 2025–2026.

---

## 8. Sources checked (from memory; verify stable URLs)

- RFC 8391 (XMSS), Hülsing, Butin, Gazdag, Rijneveld, Mohaisen, 2018, https://www.rfc-editor.org/rfc/rfc8391 [EST]
- RFC 8554 (LMS/HSS), McGrew, Curcio, Fluhrer, 2019, https://www.rfc-editor.org/rfc/rfc8554 [EST]
- NIST SP 800-208, Cooper, Apon, Dang, Davidson, Dworkin, Miller, 2020, https://doi.org/10.6028/NIST.SP.800-208 [EST]
- NIST FIPS 205, 2024, https://doi.org/10.6028/NIST.FIPS.205 [EST]
- SPHINCS+ specification v3.1, 2022, https://sphincs.org/data/sphincs+-r3.1-specification.pdf [EST]
- Bernstein et al., "SPHINCS: practical stateless hash-based signatures", EUROCRYPT 2015, ePrint 2014/795 [EST]
- Bernstein, Hülsing, Kölbl, Niederhagen, Rijneveld, Schwabe, "The SPHINCS+ Signature Framework", CCS 2019, ePrint 2019/1086 [EST]
- Hülsing, "W-OTS+", AFRICACRYPT 2013, ePrint 2017/965 [EST]
- Buchmann, Dahmen, Hülsing, "XMSS", PQCrypto 2011, ePrint 2011/484 [EST]
- Hülsing, Rausch, Buchmann, "Optimal Parameters for XMSS^MT", CD-ARES 2013, ePrint 2017/966 [EST]
- Hülsing, Rijneveld, Song, "Mitigating Multi-Target Attacks in Hash-based Signatures", PKC 2016, ePrint 2015/1256 [EST]
- Bernstein, Hülsing, "Decisional second-preimage resistance", ASIACRYPT 2019, ePrint 2019/492 [EST]
- Kudinov, Kiktenko, Fedorov, arXiv:2002.07419 [EST; journal VER]
- Hülsing, Kudinov, "Recovering the Tight Security Proof of SPHINCS+", ASIACRYPT 2022, ePrint 2022/346 [EST]
- Perlner, Kelsey, Cooper, "Breaking Category Five SPHINCS+ with SHA-256", PQCrypto 2022, ePrint 2022/1061 [EST]
- Kudinov, Hülsing, Ronen, Yogev, "SPHINCS+C", ePrint 2022/778 [EST]
- Zhang, Cui, Yu, "SPHINCS-α", IEEE S&P 2023, ePrint 2022/059 [EST]
- Aumasson, Endignoux, ePrint 2017/909 and CT-RSA 2018 / ePrint 2017/933 [EST]
- Bruinderink, Hülsing, SAC 2017, ePrint 2016/1042 [EST; figures VER]
- McGrew, Kampanakis, Fluhrer, Gazdag, Butin, Buchmann, SSR 2016, ePrint 2016/357 [EST]
- Kampanakis, Fluhrer, "LMS vs XMSS", ePrint 2017/349 [EST]
- Katz, SSR 2016; Fluhrer, ePrint 2017/553; Eaton, SAC 2017, ePrint 2017/607 [EST]
- Castelnovi, Martinelli, Prest, PQCrypto 2018, ePrint 2018/102; Genêt et al., ePrint 2018/674; Genêt, TCHES 2023, ePrint 2023/042; Amiet et al., DSD 2020 [EST]
- Kannwischer, Genêt, Butin, Krämer, Buchmann, COSADE 2018, ePrint 2018/673 [EST]; Taha, Schaumont, HOST 2013 [VER]
- Banegas, Bernstein, SAC 2017, ePrint 2017/789; Bernstein, SHARCS 2009; Chailloux, Naya-Plasencia, Schrottenloher, ASIACRYPT 2017, ePrint 2017/847 [EST]
- Li, Liu, Wang, EUROCRYPT 2024, ePrint 2023/349; Mendel, Nad, Schläffer, EUROCRYPT 2013; Khovratovich, Rechberger, Savelieva, FSE 2012, ePrint 2011/286; Dobraunig, Eichlseder, Mendel, ASIACRYPT 2015; Hosoyamada, Sasaki, CRYPTO 2021, ePrint 2021/292; Dinur, Dunkelman, Shamir, FSE 2012; Song, Liao, Guo, EUROCRYPT 2017; Guo et al., JoC 2020; Kelsey, Schneier, EUROCRYPT 2005, ePrint 2004/304 [EST; some step counts VER]
- Alamgir, Nejati, Bright, 2024 [VER]; Nejati et al., VSTTE 2017 [VER]; Barbosa et al., ePrint 2024/910 [VER]; Yuan, Tibouchi, Abe [VER]
- Tooling: github.com/sphincs/sphincsplus, PQClean, xmss-reference, github.com/cisco/hash-sigs, RustCrypto `slh-dsa`, `fips205`, `hbs-lms`, NIST ACVP [EST existence; versions VER]

*All quantitative statements not attributed to a source are my own derivations and are labeled [pcc:unverified]; none constitutes an attack on any production key or a security proof.*
