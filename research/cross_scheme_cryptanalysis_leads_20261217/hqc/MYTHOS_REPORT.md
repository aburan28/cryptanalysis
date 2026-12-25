# HQC and Code-Based Cryptanalysis — Research Lead Note (Lane: HQC / QC-MDPC-style codes)

**Assessment date:** 2026-12-17. **Model knowledge cutoff:** approximately mid-2025. Everything dated after that is unknown to me and is listed in §9 for verification. No experiments were run and no tools or browsing were used in preparing this note; every number below is either (a) quoted from a primary source as I remember it (bibliographic details flagged where uncertain), or (b) a derivation/extrapolation that I label **[pcc:unverified]**.

**Labeling convention.** `[EST]` = established result in primary literature; `[VERIFY]` = result/citation I believe exists but whose details must be checked; `[EXTRAP]` = my extrapolation from established results; `[PROPOSAL]` = new lead. All `[EXTRAP]` and `[PROPOSAL]` items are **[pcc:unverified]**.

---

## 1. Scheme construction, parameter sets, standardization status

### 1.1 HQC-PKE core (Aguilar Melchor, Blazy, Deneuville, Gaborit, Zémor; IEEE Trans. IT 2018, ePrint 2016/1194) `[EST]`

Ring `R = F2[X]/(X^n − 1)` with `n` prime and 2 a primitive root mod `n`, so `X^n − 1 = (X−1)·Φ(X)` with `Φ` irreducible; `R ≅ F2 × F2^(n−1)` has no small ideals (blocks squaring/folding attacks). Elements are identified with length-`n` binary vectors; multiplication is circulant.

- **KeyGen:** `h ← R` (uniform, from seed); `x, y ← R` each of Hamming weight `w`; `s = x + h·y`. `pk = (seed_h, s)`, `sk = (x, y)` (+ a rejection string `σ` in the KEM).
- **Encrypt(m):** `r1, r2 ← R` weight `w_r`; `e ← R` weight `w_e`; `u = r1 + h·r2`; `v = trunc_{n1·n2}( m·G + s·r2 + e )`, where `G` generates the public concatenated code `C` of dimension `k` and length `n1·n2 ≤ n` (the last `n − n1·n2` bits of `v` are dropped).
- **Decrypt:** compute `v − u·y = m·G + (x·r2 − r1·y + e)`, i.e. a codeword of `C` plus the error `e' = x·r2 + r1·y + e` (chars 2, so signs irrelevant), then run the deterministic decoder of `C`.

The decoder of `C` sees an error of density ≈ 0.33–0.35 (my computation below), far beyond any bounded-distance algebraic decoder of a single code; this is why `C` is a *concatenated* code with a very low rate and an inner ML decoder.

### 1.2 The concatenated Reed–Muller/Reed–Solomon code (RMRS, since round 3) `[EST]`

- **Outer code:** Reed–Solomon `[n1, k, n1−k+1]` over `GF(2^8)`, bounded-distance decoded up to `t = ⌊(n1−k)/2⌋` symbol errors (syndromes → error-locator via a Berlekamp–Massey-type step → root search by exhaustive Chien-style evaluation → error values via Forney). The reference code is written to be constant-time; whether every step is data-oblivious is an implementation question (§4, L6).
- **Inner code:** duplicated first-order Reed–Muller `RM(1,7) = [128, 8, 64]`, repeated `mult` times (`mult = 3` → `[384, 8, 192]`; `mult = 5` → `[640, 8, 320]`), ML-decoded via a fast Hadamard transform on the integer sum of the `mult` copies (soft-combining, then take the coefficient of maximal absolute value → 8-bit symbol). ML decoding of RM(1,7) corrects well beyond half the minimum distance on average; the per-symbol error probability under BSC(p) is what drives the DFR.
- Decoding of `C`: inner ML per symbol (hard output), then outer RS bounded-distance decoding; failure iff more than `t` inner symbols are wrong (or an RS miscorrection, probability negligibly small but nonzero).

### 1.3 Parameter sets (round 4 / selected version; unchanged since round 3) `[EST, sizes partly VERIFY]`

| Set | `n` | `n1` (RS len) | `k` (bits) | RS `t` | `n2` | `mult` | `n1·n2` | dropped bits | `w` | `w_r = w_e` | DFR target | NIST cat. |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| hqc-128 | 17,669 | 46 | 128 | 15 | 384 | 3 | 17,664 | 5 | 66 | 75 | < 2^−128 | 1 |
| hqc-192 | 35,851 | 56 | 192 | 16 | 640 | 5 | 35,840 | 11 | 100 | 114 | < 2^−192 | 3 |
| hqc-256 | 57,637 | 90 | 256 | 29 | 640 | 5 | 57,600 | 37 | 131 | 149 | < 2^−256 | 5 |

Sizes (bytes; self-consistent reconstruction, verify against the final spec/FIPS): pk = 40 + ⌈n/8⌉ → 2,249 / 4,522 / 7,245. Round-3 ciphertext `u‖v‖d` → 4,481 / 9,026 / 14,469. The 2023-04-30 update added a 16-byte salt (→ 4,497 / 9,042 / 14,485) and a 16-byte `σ` to `sk` (→ 2,305 / 4,586 / 7,301). I recall a later update (2025-02, `[VERIFY]`) removing the 64-byte hash `d` (→ 4,433 / 8,978 / 14,421). Shared secret: 64 bytes.

### 1.4 CCA transform (KEM) `[EST for structure; exact 2025 details VERIFY]`

HQC-KEM applies a Hofheinz–Hövelmanns–Kiltz-style FO transform (HHK, TCC 2017). Pre-2023: explicit rejection with hash confirmation `d = H(m)` in the ciphertext. Since 2023-04-30: **implicit rejection** (`K = K(σ, c)` on re-encryption mismatch), randomness derivation `θ = G(m ‖ [pk fragment] ‖ salt)` with a sender-chosen 128-bit salt in the ciphertext (motivated by multi-ciphertext/multi-user considerations), and the fixed-weight vectors `(r1, r2, e)` and `(x, y)` sampled with Sendrier's constant-time fixed-weight sampler (ePrint 2021/1631) replacing the rejection sampler that enabled the 2022 timing attack (§2). I recall a February-2025 revision repairing an issue in the IND-CCA reduction (binding of the shared secret / randomness derivation) `[VERIFY]`; the 2026 draft standard may contain further editorial or cryptographic changes `[VERIFY]`.

**Consequence for oracle analysis.** With implicit rejection a decapsulation failure is invisible at the KEM API but observable at the protocol layer by anyone who knows the correct key (i.e., the sender of an honestly generated ciphertext). So "DFR is only a correctness issue" is false: it is a *reaction-oracle* issue for CCA adversaries, exactly as for lattice KEMs (D'Anvers et al., PKC 2019) and QC-MDPC (Guo–Johansson–Stankovski, ASIACRYPT 2016).

### 1.5 Standardization status as of my cutoff `[EST through March 2025; later VERIFY]`

- NIST IR 8545, *Status Report on the Fourth Round of the NIST PQC Standardization Process* (March 2025, https://doi.org/10.6028/NIST.IR.8545): **HQC selected** for standardization as a second (non-lattice) KEM alongside ML-KEM (FIPS 203); **BIKE and Classic McEliece not selected**. NIST stated a draft standard in roughly one year and a final standard in 2027. The FIPS number, the normative parameter-set names, hash/XOF choices and ciphertext layout in the draft are post-cutoff items (§9).
- Classic McEliece: NIST deferred, noting the ISO/IEC standardization track (ISO/IEC 18033-2 amendment, `[VERIFY status]`). BIKE: no NIST path; team may continue independently `[VERIFY]`.
- Pre-selection variants that must not be conflated with the current design: round-1/2 **BCH⊗repetition** tensor-code variants (e.g., round-2 hqc-128-1 with `n = 24,677`; several `-1/-2/-3` sets per level, some with looser DFR targets than `2^−λ`, `[VERIFY exact values]`), the 2020 introduction of RMRS, round-3 (2020-10) adoption of RMRS only, the 2022 round-4 submission, the 2023-04-30 CCA/sampling overhaul, and 2024/2025 revisions. Attacks published against BCH-repetition HQC or against the rejection-sampling implementation do **not** apply as-is to the current scheme.

### 1.6 Security assumptions and generic baseline

- IND-CPA of HQC-PKE reduces (tightly, standard argument) to decisional **2-QCSD** (public key `(h, s)` vs. uniform; parity-check `(I | rot(h))`, solution `(x, y)` of block weights `(w, w)`) and decisional **3-QCSD with parity** (ciphertext `(u, v)` vs. uniform; the fixed weights force known parities of `u` and `v` via evaluation at `X = 1`, so the problem is stated with fixed parity to avoid a trivial distinguisher). The decoder's DFR enters the KEM's IND-CCA bound as a correctness term (HHK; and see Hövelmanns–Hülsing–Majenz, "Failing gracefully", ASIACRYPT 2022, on how adversarial choice of messages/randomness enters that term).
- **Search problems that bind the security.** Key recovery: 2-QCSD, length `2n`, dimension `n`, weight `2w` split `(w, w)`; **unique solution up to the `n` cyclic shifts**. Message recovery: from `u = r1 + h·r2` alone, a 2-QCSD instance with weights `(w_r, w_r)`; `e` and `m` follow. Because `w < w_r`, key recovery is the binding instance for all three sets. Stating message recovery as a 3-block instance of weight `2w_r + w_e` (225 for hqc-128) overstates its cost `[EXTRAP]`.
- **Generic baseline = ISD with DOOM.** Sendrier's Decoding-One-Out-of-Many (PQCrypto 2011) uses the `n` shifted syndromes `X^i·s` as `n` targets, giving a gain of up to ≈ √n ≈ 2^7–2^8 for Stern/Dumer-type algorithms. Prange-level sanity bound `[EXTRAP]`: iterations ≈ `C(2n, 2w)/C(n, 2w) ≈ 2^{2w}·exp((2w)^2/(4n))` → 2^132.4 / 2^200.4 / 2^262.4; Gaussian elimination ≈ 2^43 / 2^46 / 2^48 bit-ops per iteration; DOOM −7 / −7.6 / −7.9 bits → Prange ≈ 2^168 / 2^239 / 2^302. Advanced ISD (Dumer/May–Ozerov, BJMM, Both–May) in this very-low-weight regime (w/n ≈ 0.0037) typically saves 2^20–2^35 over Prange at these sizes, placing key recovery around **2^140±10 / 2^205±10 / 2^265±10 bit operations** `[EXTRAP]`. These must be replaced by estimator outputs (Esser–Bellini SD estimator; CryptAttackTester) and the submission's own table before being quoted. NIST's category floors are gate counts for AES key search: 2^143 (Cat 1), 2^207 (Cat 3), 2^272 (Cat 5); bit-operation and gate metrics are not interchangeable (§3).
- **Noise level seen by the decoder** `[EXTRAP]`: for hqc-128, `x·r2` has `66·75 = 4,950` product terms, `r1·y` another 4,950; modeling positions as uniform, the density of `x·r2 + r1·y` is `(1 − (1 − 2/n)^{9900})/2 ≈ 0.337`, plus 75 bits of `e` → p* ≈ 0.34. Union bound for the inner `[384, 8, 192]` code at p ≈ 0.34: per-symbol error ≈ 254·Pr[Bin(192, 0.34) ≥ 96] ≈ 2^−11; RS failure ≈ Pr[≥ 16 of 46 symbols wrong] ≈ 2^−107 by the crude union bound — in the right neighborhood of the claimed 2^−128 (the submission's exact computation uses the exact RM(1,7)×3 decoding profile, not a union bound). The point is that the claim is a **model-based estimate** (independence of the bits of `e'`, averaged over keys and randomness), not a proof, and its two weakest links are (i) correlations in `e'` and (ii) key- and randomness-dependence of the failure probability.

---

## 2. Frontier table (strongest relevant results through my cutoff)

Columns: C/Q = classical/quantum; the "Applies to current HQC?" column is my assessment `[pcc:unverified]` where marked.

| # | Area | Result (authors, venue/year, identifier) | Target | Type | Cost / metric (as reported or as I recall) | C/Q | Status | Applies to current HQC? |
|---|---|---|---|---|---|---|---|---|
| 1 | ISD (generic) | Prange 1962; Lee–Brickell 1988; Stern 1989 / Dumer 1991; Finiasz–Sendrier (ASIACRYPT 2009); May–Meurer–Thomae (ASIACRYPT 2011, 2^{0.054n} full-distance); Becker–Joux–May–Meurer (EUROCRYPT 2012, 2^{0.049n}); May–Ozerov (EUROCRYPT 2015, NN search); Both–May (PQCrypto 2018) | random linear codes | key/message recovery | exponents at full distance; in HQC's low-weight regime the improvements over Dumer are small (2^5–2^15) `[EXTRAP]` | C | `[EST]` | Yes — defines baseline |
| 2 | ISD estimators | Esser–Bellini, "Syndrome Decoding Estimator", PKC 2022 (ePrint 2021/1243); Esser–Verbel–Zweydinger–Bellini, *CryptographicEstimators* (ePrint 2023/589) | all code-based NIST schemes | cost model | bit-op estimates with memory-access models; HQC entries present | C | `[EST]`, exact HQC numbers `[VERIFY]` | Yes |
| 3 | Gate-exact ISD | Bernstein–Chou, "CryptAttackTester: high-assurance attack analysis", CRYPTO 2024 (ePrint 2023/1309 `[VERIFY id]`) | McEliece-type SD | cost model with verified circuit counts | gate counts; notes discrepancies vs. asymptotic estimators | C | `[EST]` | Transfer: same method should be applied to QCSD with DOOM (L1) |
| 4 | ISD practice / records | Esser–May–Zweydinger, "McEliece Needs a Break", EUROCRYPT 2022 (ePrint 2021/1634): solved McEliece-1284 and **QC-2918** challenges; Esser–Zweydinger, EUROCRYPT 2023 (subset-sum TMTO ISD); later GPU records (Narisada et al. 2023–24 `[VERIFY sizes]`); decodingchallenge.org (Aragon–Lavauzelle–Lequesne 2019) | challenge instances | practical | QC-2918 at ~2^{40+} ops range; records are ~100 bits below HQC | C | `[EST]` | Calibration data for L1; not a threat |
| 5 | QC structure | Sendrier, "Decoding One Out of Many", PQCrypto 2011 (ePrint 2011/367) | QC codes / many syndromes | speed-up | ≈ √N for N targets | C | `[EST]` | Yes (n shifts; also N ciphertexts, L7) |
| 6 | QC structure (negative for attacker) | Löndahl–Johansson–Shooshtari–Ahmadian-Attari–Aref, "Squaring attacks…", DCC 2016 | QC codes with even n | key recovery | polynomial folding | C | `[EST]` | No — HQC's n prime, 2 primitive |
| 7 | Statistical / dual decoding | Al Jabri 2001; Overbeck 2006; Debris-Alazard–Tillich, ISIT 2017; Carrier–Debris-Alazard–Meyer-Hillairet–Tillich, "Statistical Decoding 2.0: Reducing Decoding to LPN", ASIACRYPT 2022; same authors, "Dual Attack 3.0", EUROCRYPT 2024 | random codes | asymptotic exponents | beats ISD only at rate ≲ 0.3–0.4 and GV-distance noise; heuristic independence assumptions | C | `[EST]` (asymptotic) | Not at HQC's weight (w/n ≈ 0.004) `[EXTRAP]` |
| 8 | Sieving for codes | Guo–Johansson–Nguyen, "A new sieving-style ISD", ePrint 2023/247 `[VERIFY venue]`; Ducas–Esser–Etinski–Kirshanova, "Asymptotics and Improvements of Sieving for Codes", EUROCRYPT 2024 | random codes | exponents / practice | competitive at higher relative weights; no gain reported for HQC regime | C | `[EST]` | Unlikely; quantify (L5) |
| 9 | Lattice view | Debris-Alazard–Ducas–van Woerden, "An algorithmic reduction theory for binary codes: LLL and more", IEEE TIT 2022 | codes | reduction theory | no cryptanalytic gain over ISD | C | `[EST]` | No; Construction-A uSVP estimate hopeless (L5) |
| 10 | Reaction / DFR | Guo–Johansson–Stankovski, ASIACRYPT 2016 (QC-MDPC distance-spectrum attack) | QC-MDPC (BIKE ancestor) | key recovery via failures | thousands of failures at DFR ≈ 2^−10…2^−20 | C | `[EST]` | Transfer principle only |
| 11 | Reaction / DFR on HQC | Guo–Johansson, "A New Decryption Failure Attack Against HQC", ASIACRYPT 2020 | HQC round 2 (BCH-rep) | key recovery | uses honestly generated failing ciphertexts; exact query counts `[VERIFY]` | C | `[EST]` | Pre-selection target; principle applies if real DFR ≫ 2^−λ |
| 12 | Failure boosting (transfer) | D'Anvers–Guo–Johansson–Nilsson–Vercauteren–Verbauwhede, PKC 2019; D'Anvers–Rossi–Virdia, EUROCRYPT 2020; Hövelmanns–Hülsing–Majenz, ASIACRYPT 2022 | lattice KEMs / FO | failure search; FO correctness term | adversarial grinding of randomness | C/Q | `[EST]` | Open for HQC (L2) |
| 13 | Timing (decoder) | Wafo-Tapa–Bettaieb–Bidoux–Gaborit–Marcatel, ePrint 2019/909 (later AMC); Paiva–Terada, SAC 2019; D'Anvers–Tiepelt–Vercauteren–Verbauwhede, TIS@CCS 2019 | HQC rounds 1–2 (BCH decoder) | key/message recovery | thousands of timed decapsulations | C (impl.) | `[EST]` | No (RMRS + constant-time decoder) |
| 14 | Timing (sampler) | Guo–Hlauschek–Johansson–Lahr–Nilsson–Schröder, "Don't Reject This…", TCHES 2022(3) (ePrint 2021/1485 `[VERIFY]`) | HQC round 3 and BIKE reference code | key recovery via timing of rejection sampling in re-encryption | ≈ 10^5–10^6 timed queries for hqc-128 (I recall ≈ 866k, `[VERIFY]`) | C (impl.) | `[EST]` | Fixed by Sendrier sampler; re-test (L6) |
| 15 | Power (RM decoder) | Schamberger–Renner–Sigl–Wachter-Zeh, CARDIS 2020 (BCH-rep version); Schamberger–Holzbaur–Renner–Wachter-Zeh–Sigl, PQCrypto 2022 (RMRS version) | HQC reference on Cortex-M4 | message recovery (hence key via CCA oracle) | few traces per symbol; profiled | C (SCA) | `[EST]` | Yes, unprotected implementations |
| 16 | Power (RS decoder, chosen ct) | Goy–Loiseau–Gaborit, PQCrypto 2022 | HQC round 3/4 | key recovery | chosen-ciphertext oracle from RS-decoder leakage; trace counts `[VERIFY]` | C (SCA) | `[EST]` | Yes, unprotected |
| 17 | Cache-timing | Huang–Sim–Chuengsatiansup–Guo–Eisenbarth, "Cache-Timing Attack Against HQC", TCHES 2024 `[VERIFY issue]` | HQC reference & optimized | key recovery | secret-dependent memory access (sparse operand / sampler), query counts `[VERIFY]` | C (µarch) | `[EST]` | Yes unless implementation hardened |
| 18 | Fault | Xagawa–Ito–Ueno–Takahashi–Homma, ASIACRYPT 2021 | all round-3 KEMs incl. HQC | skip re-encryption check → CCA attack | single instruction-skip | C (fault) | `[EST]` | Yes, generic |
| 19 | Fault / SCA on McEliece (transfer) | Cayrel–Colombier–Drăgoi–Menu–Bossuet, EUROCRYPT 2021 (laser, message recovery); Colombier et al., IEEE TIFS 2022 (profiled syndrome leakage) | Classic McEliece | message recovery | single-trace / few faults | C | `[EST]` | Transfer to HQC's `u·y`, `s·r2` products (L6) |
| 20 | Weak keys (transfer) | Sendrier–Vasseur, ePrint 2020/1232; Vasseur PhD 2021; Nosouhi et al., IEEE TIFS 2023 (BIKE weak keys) `[VERIFY]`; Apon–Perlner–Robinson–Santini, CRYPTO 2020 (LEDAcrypt) | QC-MDPC / LEDAcrypt | DFR-raising or ISD-easier key classes | fractions ≈ 2^−30…2^−60 of keys | C | `[EST]` | Open for HQC (L2/L1) |
| 21 | Algebraic structural (transfer) | Faugère–Gauthier–Otmani–Perret–Tillich (2011/2013 distinguisher); Bardet–Mora–Tillich 2023; Couvreur–Mora–Tillich, ASIACRYPT 2023 | high-rate alternant/Goppa | key recovery | polynomial for high rate only | C | `[EST]` | No — HQC has no hidden code |
| 22 | Quantum ISD | Bernstein, PQCrypto 2010 (Grover+Prange); Kachigar–Tillich, PQCrypto 2017; Kirshanova, PQCrypto 2018; Esser–Ramos-Calderer–Bellini–Latorre–Manzano, ePrint 2021/1608; Perriello–Barenghi–Pelosi 2023 `[VERIFY venue]` | random codes | exponent ≈ half of Prange's; circuit costs | large depth/width; MAXDEPTH penalties | Q | `[EST]` | hqc-128 Grover-ISD ≈ 2^66 iterations × 2^44+ gates ≫ AES-128 Grover under MAXDEPTH `[EXTRAP]` |
| 23 | CCA theory | HHK, TCC 2017; Bindel–Hamburg–Hövelmanns–Hülsing–Persichetti, TCC 2019 (QROM implicit rejection); Hövelmanns–Hülsing–Majenz 2022 | FO KEMs | reductions | DFR term `q_G·δ`-type | C/Q | `[EST]` | Yes; the HQC-specific 2025 proof fix `[VERIFY]` |
| 24 | Binding properties | Cremers–Dax–Medinger, "Keeping Up with the KEMs", CCS 2024 `[VERIFY]` | KEMs incl. HQC? | protocol misuse | binding notions (CT/PK) | C | `[VERIFY whether HQC analyzed]` | Protocol relevance (L7) |

**Negative / reduction results relevant to HQC** `[EST]`: (i) prime `n` with 2 primitive removes ring-structure attacks (#6); (ii) the key-recovery instance has a unique solution class, so ISD cost models are the "search" ones, not the GV-distance list-decoding regime where statistical/sieving methods gain (#7, #8); (iii) the FO reductions make the KEM's IND-CCA bound depend on `δ` only through the correctness term — there is no known attack path from the DFR other than observing failures (#11, #12).

---

## 3. Consensus, disagreements, misleading comparisons

**Actually broken (pre-selection / implementations only):** BCH-repetition HQC decoders (timing, #13); round-3 reference rejection sampler (#14); unprotected power/EM implementations of the RM and RS decoders (#15, #16); cache-timing on unhardened sparse multiplication (#17); unprotected re-encryption check against instruction skips (#18). None of these is a mathematical break of current full-parameter HQC. **No full-round, full-parameter mathematical attack on hqc-128/192/256 is known as of my cutoff**, and this note must not be read as implying one. The absence of an attack is not a proof; the IND-CPA security rests on the 2-/3-QCSD assumptions, and IND-CCA additionally on the DFR estimate. [pcc:unverified]

**Reduced-size / toy-only:** everything on decodingchallenge.org (QC-2918 is ~2^{100} below hqc-128); SAT/CP attacks (only ever demonstrated at n ≲ 10^3); all DFR *measurements* (scaled-down parameters, extrapolated by model).

**Open questions (consensus view):** [pcc:unverified]
1. Tightness of the DFR model: dependence of failure probability on the key `(x, y)` and on the randomness `(r1, r2, e)`; adversarial salt/message grinding ("failure boosting" transfer, #12).
2. Exact gate-level cost of QC-aware ISD with DOOM, realistic memory, and the balanced `(w, w)` weight split — HQC's margin above the Cat-1/3/5 gate floors is believed to be comfortable but is quoted in heterogeneous units.
3. Multi-ciphertext DOOM for message recovery (one-out-of-N ciphertexts under a fixed key): the √N gain is real (#5) but bounded by storage; the current spec's multi-target discussion should be verified.
4. Whether the 2025/2026 CCA transform revisions are provably secure in the QROM with the implicit-rejection + salt structure; which binding notions hold.
5. Side-channel-protected (masked) HQC: no complete masked implementation of RM/RS decoding with security proof existed at my cutoff `[VERIFY]`.

**Disagreements / misleading comparisons:**
- *Bit operations vs. gates vs. cycles.* Submission tables (bit-op counts from asymptotic estimators), NIST floors (gate counts for AES), and challenge records (CPU-core-years) are three different metrics. Only CryptAttackTester-style accounting is directly comparable to NIST floors.
- *"BIKE and HQC have the same DFR confidence."* BIKE's bit-flipping DFR is purely empirical (simulation + extrapolation of a curve); HQC's is a closed-form computation given an error model, validated at small scale. Both are extrapolations, but of different kinds; NIST IR 8545 cites the maturity of HQC's analysis `[VERIFY wording]`.
- *"Quantum ISD halves the exponent, so hqc-128 has ~70-bit quantum security."* Grover-type ISD halves only the iteration count, keeps the per-iteration circuit, and is penalized by MAXDEPTH; the comparison point is AES-128 under Grover (NIST's 2^{170}/MAXDEPTH-type gate figure), not 2^{128}.
- *"HQC is lattice-like (NTRU-shaped key), so lattice attacks apply."* The Construction-A embedding of the `[2n, n]` code has dimension ≈ 35k with the secret only ≈ 5–6× below the Gaussian heuristic; BKZ would need block sizes near the dimension (L5 quantifies). ISD is the correct baseline.
- *Message recovery at weight `2w_r + w_e`.* Overstates cost; the `u`-equation alone is a `(w_r, w_r)` 2-QCSD instance (§1.6).
- *Side-channel attacks on obsolete code.* Results #13–#14 are often cited as if they apply to the 2023+ implementation; they target removed components. The right statement is "the attack *class* (plaintext-checking / failure oracles from leakage) applies to any unprotected implementation".
- *"DFR 2^−128 is only a correctness matter."* False in the CCA setting with implicit rejection: sender-observable failures constitute a reaction oracle (§1.4).

---

## 4. Tooling, reproducible artifacts, and gaps

| Artifact | What it gives | Gap vs. real attack evaluation |
|---|---|---|
| HQC reference & optimized (AVX2) C implementations, KATs (pqc-hqc.org) | Functional spec, constant-time claims, DFR scripts `[VERIFY availability of DFR computation code]` | No leakage harness; DFR not measurable at full size; decoder internals not exposed for certificates |
| PQClean `hqc-*` and liboqs `[VERIFY: liboqs disabled HQC by default in a 2025 release pending the updated spec; check whether re-enabled]`; Rust `pqcrypto` crate (PQClean wrapper) | Portable builds; Rust FFI | Versions may lag the 2025/2026 spec; FFI hides decoder state |
| Esser–Bellini SD estimator; CryptographicEstimators (Sage/Python) | Bit-op estimates incl. memory models, QC/DOOM switches `[VERIFY DOOM handling]` | No gate-level or QC-elimination amortization; no multi-ciphertext DOOM; no leakage integration |
| CryptAttackTester (Bernstein–Chou) | Verified gate counts for ISD on McEliece-like instances | No QCSD/DOOM module as of my cutoff `[VERIFY]` |
| decodingchallenge.org + EMZ 2022 solver code | Ground truth on practical ISD at n ≈ 1–3k | Scale gap ~2^{100}; no HQC-shaped (balanced two-block, prime n) challenge family at intermediate sizes `[VERIFY]` |
| CryptoMiniSat (XOR+Gauss), kissat/CaDiCaL, RoundingSat (PB), OR-Tools CP-SAT, MaxSAT solvers | Exact small-instance solving; leakage-augmented decoding | No published HQC-shaped encodings/benchmarks |
| dudect-style timing tests, ctgrind/valgrind taint, ChipWhisperer traces; the Schamberger/Goy attack artifacts `[VERIFY public code]` | Leakage assessment | No public leakage harness for the 2023+ constant-time HQC; no masked reference |

**Main gaps:** (1) no public, gate-exact, QC-aware ISD cost for HQC in NIST's units; (2) no public replayable DFR/failure certificate format; (3) no randomness-/key-conditioned DFR study; (4) no leakage-evaluation harness bound to the current implementation; (5) no SAT/CP benchmark family. The leads below target exactly these.

---

## 5. Research leads `[PROPOSAL, pcc:unverified]`

Common conventions: implementation language Rust (crate `hqc-lab` in the cryptanalysis suite; `no_std`-clean core, `rayon` parallelism, deterministic seeding via SHAKE256 domain-separated seeds; all random choices logged). Costs are quoted as **setup** (one-time) and **online** (per experiment), in CPU-core-hours (CPU-h), GB of RAM, and, where relevant, modeled bit-operations/gates. Every lead carries a **replay certificate**: a JSON record sufficient for an independent re-run with bit-identical output.

### L1 — QC-aware, gate-exact ISD cost model for 2-/3-QCSD with DOOM (replaces the "bit-op estimate" stage of the security claim)

**Mechanism.** Build a Rust estimator+implementation pair: (a) an *implementation* of Dumer/Stern, May–Ozerov NN, and BJMM-depth-2 ISD specialized to `(I | rot(h))` with (i) DOOM over the `n` shifts, (ii) balanced `(w, w)` per-block weight constraints (the information set is chosen per block so the expected per-block weight in the redundant part is controlled), (iii) Canteaut–Chabaud single-column-swap elimination amortization and quasi-cyclic sliding-window information sets, (iv) explicit RAM-access cost; (b) a CryptAttackTester-style *circuit counter* that computes gates for the same algorithm; (c) calibration of the implementation against decodingchallenge QC records (EMZ QC-2918) and against new HQC-shaped instances (prime `n`, 2 primitive, balanced weights) at `n ∈ {500 … 4000}`. [pcc:unverified]
**Prior art boundary.** Sendrier 2011 (DOOM), EMZ 2022 (QC practice), Esser–Bellini (estimator), Bernstein–Chou (gate accounting). New: the combination (balanced-block + DOOM + amortized QC elimination) with measured-vs-modeled calibration curves on HQC-shaped instances, and multi-ciphertext DOOM for message recovery.
**Hypothesis.** `H1`: the measured cost of the best implemented algorithm on HQC-shaped instances for `n ≤ 4000` matches the model within a factor 4; extrapolating the calibrated model to hqc-128 yields key recovery ≥ 2^{143} gates (with DOOM, with `M ≤ 2^{80}` bits memory) and message recovery ≥ 2^{143 − ½·log2(N·n)} gates for `N` ciphertexts. The alternative `¬H1` (model/measurement gap > 2^4, or extrapolated cost < 2^{143}) would be a reportable finding, not a break.
**Cost model.** Setup: implementation 300 CPU-h engineer-time equivalent (not counted), calibration runs: 2,000 CPU-h on `n ≤ 2000` (expected solve times 1 s – 50 h per instance), 10,000 CPU-h for one `n ≈ 3000–3500` QC-HQC-shaped instance (≈ EMZ scale), RAM ≤ 256 GB. Online: estimator evaluation < 1 s.
**Smallest discriminating experiment.** 30 random HQC-shaped instances at `n = 701, 1021, 1511` with `w` chosen so that modeled cost spans 2^{30}–2^{45}; compare measured median time to model.
**Baseline & controls.** Baseline: Esser–Bellini estimator numbers (Dumer/MO/BJMM) and plain (non-QC) implementation. Positive control: instances with planted solution and `w` small enough for Prange in seconds. Negative control: non-QC random codes of the same `(2n, n, 2w)` — the QC-aware code must not run faster than the non-QC baseline on them (otherwise the "QC gain" is a bug).
**Support gate.** Measured/model ratio within [0.25, 4] for ≥ 90% of instances across three sizes; DOOM gain measured ≥ 0.7·√n.
**Kill criterion.** If the calibrated model deviates from Esser–Bellini by > 2^{10} at hqc-128 and the deviation cannot be attributed to a documented accounting difference within 100 engineer-hours, abandon the model variant.
**Resource limit.** 12,000 CPU-h, 3 months.
**Certificate.** For every solved instance: seed, `h`, `s`, found `(x, y)`, shift index, iteration count, wall-clock, RAM, hash of binary; verifier recomputes `x + h·y = s` and weights in < 1 s.
**Proof/formalization obligations.** Machine-checkable gate-count derivation (as in CryptAttackTester) for the per-iteration circuit; formal statement of the DOOM success-probability bound used; documented conversion from bit-ops to gates.

### L2 — DFR model validation on synthetic scaled keys: key-dependence, randomness-dependence, failure boosting (replaces the "i.i.d. average DFR" stage)

**Mechanism.** Parametric family `HQC(n', n1', n2', mult', w', w_r', k')` preserving p* ≈ 0.34 and the RS/RM ratio but shrinking `n'` to make DFR ∈ [2^−25, 2^−8] measurable; implement exact HQC encryption/decryption in Rust with instrumented decoder. Measure: (i) global DFR vs. the submission's model recomputed at the scaled parameters; (ii) per-key DFR distribution over 10^4 keys (fit lognormal; tail quantiles); (iii) per-randomness conditional failure probability `P_fail(r1, r2, e)` over 10^4 random keys for 10^3 randomness triples, and the effect of adversarial grinding by features (repeated-difference count of supports, clustering of `e` into RM blocks); (iv) bit-correlation structure of `e'` (pairwise and within-RM-block correlations) to quantify the independence approximation.
**Prior art boundary.** HQC submission DFR analysis (independence model + small-scale validation); GJS/Guo–Johansson reaction attacks; lattice failure-boosting (D'Anvers et al.). New: the randomness-conditioned tail of `P_fail` and salt-grinding amplification for HQC's RMRS decoder; key-dependent tails for the current parameters' scaled family.
**Hypothesis.** `H2a`: measured DFR within factor 4 of the model at three scales; `H2b`: the 99.9% key quantile of per-key DFR is within 2^6 of the median; `H2c`: the best of 2^20 ground randomness triples (by any cheap feature) raises failure probability by < 2^8. Expected outcome: all three hold (negative result strengthens the claim); if `H2c` fails, a failure-boosting reaction attack becomes a candidate and must be costed at full parameters (grinding cost 2^20 per boosted ciphertext times 2^{128−boost} required ciphertexts — still infeasible unless boost ≳ 2^{80}, which would be astonishing).
**Cost model.** Setup: decoder port 1 week; simulation throughput ~2·10^5 decryptions/s/core at `n' ≈ 2000` → 2^30 decryptions ≈ 1.5 CPU-h; full program ≈ 5,000 CPU-h; RAM < 8 GB.
**Smallest discriminating experiment.** One scale (`n' ≈ 1500`, DFR ≈ 2^−12), 2^28 decryptions, 1,000 keys: compare measured vs. modeled DFR and per-key spread.
**Baseline & controls.** Baseline: submission model code (re-derived) at the scaled parameters. Positive control: artificially inflated `w'` where model and measurement must both show DFR ≈ 2^−3. Negative control: replace `x·r2 + r1·y` with i.i.d. Bernoulli(p*) noise — this must reproduce the model exactly (validates the simulator and isolates correlation effects).
**Support gate.** `H2a`–`H2c` pass at three scales with 95% CIs.
**Kill criterion.** If the i.i.d.-noise control fails to match the model (bug), stop and fix; if `H2a` fails by > 2^{10} at any scale, escalate to full-parameter re-estimation and notify (no attack claim without L1-level costing).
**Resource limit.** 6,000 CPU-h, 2 months.
**Certificate.** Per failing ciphertext: `(seed_key, seed_m, salt)`, `e'` weight, per-symbol RM margins, RS error count; replayable by L3.
**Proof obligations.** Derive the correlation-corrected per-block error probability (e.g., via the exact distribution of the number of product collisions) and show when the i.i.d. model is an upper bound; state the FO correctness term with the measured randomness-conditioned δ (Failing-gracefully form).

### L3 — Exact decoding-failure replay and decoder-differential certificate (replaces ad-hoc "the decoder failed" reports)

**Mechanism.** Define `CertFail v1`: `(spec_version, seeds, x, y, r1, r2, e, u, v, e' = x·r2 + r1·y + e, per-symbol Hadamard argmax & margin, RS syndromes, ELP coefficients, root count, output m')`. Implement an independent Rust decoder (clean-room from the spec) and a differential harness against the C reference (via FFI) and against PQClean; classify every mismatch as {RS failure, RS miscorrection, RM inner error, implementation divergence}. Fuzz the decoders with structured `e'` (adversarial block-clustered errors, exactly-`t`/`t+1` RS error counts, zero-margin Hadamard ties) to find data-dependent behavior or incorrect bounded-distance decoding. [pcc:unverified]
**Prior art boundary.** KATs test only honest paths; prior timing attacks found decoder data-dependence (#13). New: a certificate format plus a tie/edge fuzzer specific to RMRS.
**Hypothesis.** `H3`: the three decoders agree on 10^9 random and 10^7 adversarial inputs; any disagreement is a bug in one implementation (reportable to the team / NIST).
**Cost model.** 1 week port; 200 CPU-h fuzzing; RAM < 2 GB.
**Smallest discriminating experiment.** 10^6 random + 10^4 tie-constructed inputs at hqc-128.
**Baseline & controls.** Baseline: reference C decoder. Positive control: known-failing certificates from L2 (scaled) and constructed full-size failures (choose `e'` directly with 16 wrong symbols) must be flagged by all. Negative control: honest ciphertexts (DFR < 2^−128) must never fail.
**Support gate.** Zero unexplained divergences; certificate verification < 10 ms.
**Kill criterion.** None (this is infrastructure); deprioritize after 200 CPU-h without findings.
**Resource limit.** 300 CPU-h.
**Certificate.** The format itself; include binary hashes.
**Proof obligations.** Prove the Rust RS decoder is a correct bounded-distance decoder (property test + proof sketch of BM/Chien/Forney steps); prove ML-ness of the Hadamard RM decoder including tie-breaking rule.

### L4 — SAT / PB / CP encodings for leakage-augmented QCSD and for reduced HQC codes (the "serious SAT lead")

**Mechanism.** Three encodings, benchmarked on HQC-shaped instances `n ∈ [127, 1511]`: [pcc:unverified]
- **E1 (XOR-native CNF, CryptoMiniSat):** variables `x_0..x_{n−1}, y_0..y_{n−1}`; `n` XOR constraints `s_i = x_i ⊕ ⊕_{j∈supp(h)} y_{i−j}`, each of length ≈ n/2 + 1 (total ≈ n²/2 literal occurrences: 0.5·10^6 at n = 1021); cardinality `Σx = w`, `Σy = w` via Sinz sequential counters (≈ 2·n·w auxiliary variables and ≈ 4·n·w clauses; 1.5·10^5 clauses at n = 1021, w = 36). Solver-specific advantage: CryptoMiniSat's Gauss–Jordan elimination on the XOR system performs, in effect, dynamic information-set changes; cardinality propagation with phase-saving "all false" imitates sparse-support branching. Expectation: scaling ≈ ISD-Prange-like exponent with better constants only at tiny sizes.
- **E2 (pseudo-Boolean, RoundingSat):** same linear system via Tseitin-chained XORs (≈ 2·n² clauses: 2·10^6 at n = 1021; 6·10^8 at n = 17,669 → ≈ 30 GB, infeasible to solve but feasible to *emit*), native cardinality (no aux vars) with cutting-planes reasoning; advantage: strong propagation on *sum-type* leakage constraints `Σ_{i∈B} y_i = c_B` (block Hamming weights), which CDCL handles poorly.
- **E3 (CP-SAT / MaxSAT):** integer model of the inner RM decoder (Hadamard sums) for leakage replay: given a noisy observation of per-symbol Hadamard margins (power model), maximize likelihood of `e'` restricted to the ciphertext constraints; MaxSAT weights = log-likelihoods. Advantage: direct integration of soft leakage, which ISD cannot use without bespoke reduction.
**Prior art boundary.** SAT for LPN/SD at small scale is folklore; Esser–May–Verbel–Wen (CRYPTO 2022) give ISD with partial key exposure (the honest baseline for erasure-type leakage). New: HQC-shaped benchmark family; sum-type leakage comparison; MaxSAT decoder-leakage model.
**Hypothesis.** `H4a`: for erasure-type leakage (fraction `ρ` of coordinates of `y` known), partial-key-exposure ISD beats all SAT encodings for `n ≥ 500` at every `ρ < 0.9`. `H4b`: for sum-type leakage (block weights with blocks of size `b ≤ 64`), E2 solves hqc-shaped `n = 1021` instances in < 10 h where the ISD baseline needs > 100 h, and the crossover extrapolates to full hqc-128 with `b ≤ 64` requiring < 2^{50} solver-steps `[EXTRAP]` — i.e., such leakage would be catastrophic, quantifying a countermeasure requirement for L6.
**Cost model.** Encoding generation: O(n²) time, < 1 min at n = 1511; solving budget 48 h per instance; total 3,000 CPU-h (plus 500 GB-h RAM); E3: 500 CPU-h.
**Smallest discriminating experiment.** n = 509, w = 24: 20 instances × {E1, E2} × leakage ∈ {none, erasure ρ=0.5, block-weights b=32} vs. ISD baseline.
**Baseline & controls.** Baseline: L1 implementation and partial-exposure ISD. Positive control: ρ = 0.95 (trivial). Negative control: UNSAT instances (random `s` with no low-weight preimage at weight `w` below GV) — SAT must prove UNSAT or time out consistently; distinguishes genuine solving from luck.
**Support gate.** `H4b` crossover observed at ≥ 2 sizes with monotone trend.
**Kill criterion.** If no SAT/PB encoding beats ISD by ≥ 2^3 at any size/leakage model after 1,500 CPU-h, close with a negative report (still useful: it certifies that "sum-leakage + SAT" is not a cheap attack).
**Resource limit.** 4,000 CPU-h, 2 months.
**Certificate.** DIMACS/OPB files + solver version/seed + solution + verifier re-check of constraints; proofs of UNSAT (DRAT / VeriPB) retained.
**Proof obligations.** Correctness of encodings (CNF ↔ QCSD equivalence), VeriPB-checked UNSAT proofs for negative controls.

### L5 — Hybrid ISD + sieving / lattice embedding with an honest baseline (replaces folklore "lattice attacks apply")

**Mechanism.** (a) Implement the Ducas–Esser–Etinski–Kirshanova sieving-ISD variant in Rust for the small residual subproblem after ISD projection; (b) compute, in the same gate units as L1, the cost of the Construction-A route: lattice `L = {v ∈ Z^{2n}: v mod 2 ∈ C}` of dimension `2n` and determinant `2^n`, secret `(x,y)` of ℓ2-norm √(2w); Gaussian heuristic ≈ √(2n/(2πe))·√2 ≈ 64 at hqc-128 vs. ‖secret‖ ≈ 11.5 → uSVP gap ≈ 5.6 in dimension 35,338; solve the standard uSVP success condition for the required BKZ block size `β` and report gates via the Albrecht et al. / sieving cost models; (c) hybrid: ISD-shorten to dimension `d'` then sieve.
**Prior art boundary.** DDvW 2022 (LLL for codes), GJN 2023, DEEK 2024. New: explicit HQC-regime crossover map (relative weight × rate) and a public negative baseline in NIST units.
**Hypothesis.** `H5`: at w/n ≈ 0.004 and rate ½, every hybrid is ≥ 2^{10} worse than May–Ozerov/BJMM in gates, and the pure lattice route needs `β > 2n·0.9` `[EXTRAP]`.
**Cost model.** Estimator work 100 CPU-h; small-scale sieving tests at `d' ≤ 120`: 500 CPU-h.
**Smallest discriminating experiment.** Crossover scan on random codes n = 2000 for relative weights 0.004…0.1: measure ISD-only vs. hybrid.
**Baseline & controls.** Baseline: L1 ISD. Positive control: at relative weight ≈ 0.1 (GV-ish) hybrid should match DEEK's reported gains. Negative control: cost model must reproduce published Kyber-style uSVP estimates on a known lattice instance.
**Support gate.** Crossover exists and is > 10× HQC's weight.
**Kill criterion.** If hybrid shows gains within 2^3 of ISD at HQC's weight at n = 2000, escalate instead of killing.
**Resource limit.** 800 CPU-h, 1 month.
**Certificate.** Estimator inputs/outputs in JSON; sieving runs with seeds.
**Proof obligations.** Derivation of the uSVP condition for Construction-A lattices with the `2^n` determinant; statement of heuristics used.

### L6 — Side-channel and fault countermeasure evaluation for the current (2023+) implementation (replaces "constant-time by inspection")

**Mechanism.** Rust harness + FFI to reference/optimized C: (i) dudect-style timing on `decaps` with crafted ciphertexts (valid, invalid, failing-decode, tie-margin Hadamard inputs); (ii) taint-tracking (valgrind/ctgrind-style memcheck on secret-derived uninitialized memory) over the Sendrier sampler, sparse-dense `u·y` multiplication, Hadamard RM decoder, RS Chien search and Forney; (iii) simulated Hamming-weight leakage models reproducing Schamberger et al. (RM) and Goy et al. (RS) attacks, measuring traces-to-key `N_tr` before/after countermeasures: linear blinding of the RM decoder input by a random RM codeword `c_r` (decode(v+c_r) = decode(v) + c_r — cost ~1%), block shuffling, dense-dense multiplication, masked/shuffled Chien search; (iv) fault: instruction-skip emulation on the re-encryption comparison and on the `σ` selection, verifying that a double, constant-time comparison with fault detection holds; (v) micro-architectural: cache-line access patterns of the sparse operand (the #17 vector).
**Prior art boundary.** #14–#18 attacks; generic KEM fault protections. New: evaluation bound to the constant-time 2023+ code and the specific low-cost RM blinding countermeasure (I am not aware of it being evaluated for HQC `[VERIFY]`).
**Hypothesis.** `H6`: (a) the current reference implementation shows no timing dependence on `m'`/failure (t-test |t| < 4.5 at 10^6 traces); (b) RM blinding increases simulated `N_tr` by ≥ 2^8 at ≤ 1.5× decaps cycles; (c) a single instruction-skip still bypasses the check in the reference code (expected: yes → recommend hardened comparison).
**Cost model.** Timing/taint: 50 CPU-h; simulated SCA: 500 CPU-h; real traces (ChipWhisperer, Cortex-M4): 2 weeks lab time, 10^6 traces.
**Smallest discriminating experiment.** dudect on 2·10^5 decaps with {valid, failing} classes; taint run of one decaps.
**Baseline & controls.** Baseline: unprotected reference. Positive control: deliberately re-introduced rejection sampler must be detected by the timing test (reproduces #14). Negative control: constant-time toy function must pass.
**Support gate.** Countermeasure cost/benefit as in `H6b`; all leakage findings reproducible with certificates.
**Kill criterion.** If no leakage is found in simulation and real traces for RM/RS after 500 CPU-h + lab time, close the "evaluation" with a negative report; countermeasure recommendation stands only if `H6b` is met.
**Resource limit.** 1,000 CPU-h + lab time.
**Certificate.** Trace sets (hashes), t-test scripts, taint logs, countermeasure patch hashes.
**Proof obligations.** Correctness of RM blinding (linearity argument), constant-time proof sketch for the modified decoder (no secret-dependent branches/indices, checked by taint tool).

### L7 — CCA/oracle behavior, multi-ciphertext DOOM, and protocol-misuse surface (replaces "single-target, honest-salt" assumptions)

**Mechanism.** (i) Implement plaintext-checking-oracle (PCO) and failure-oracle key recovery for HQC in Rust as *baselines* (the generic step used by #14–#17): measure queries-to-key `Q` for hqc-128 under an ideal oracle (expected order 10^4–10^6 `[EXTRAP]`), so that any side-channel result can be expressed as "oracle fidelity × Q"; (ii) quantify multi-ciphertext DOOM: for `N` ciphertexts under one key, implement the one-out-of-many Stern search on `N·n` shifted syndromes at scaled size and measure the gain vs. √(N·n); (iii) protocol misuse: salt reuse / adversarial salt (sender-chosen; check whether any key-derivation collision or binding failure arises from salt control), pk-fragment binding (what fails if the fragment is omitted: multi-user ciphertext replay across keys), and KEM binding notions (CT/PK binding per Cremers–Dax–Medinger); (iv) implicit-rejection observability: timing/length uniformity of the two `K` paths in the reference code. [pcc:unverified]
**Prior art boundary.** DOOM 2011 (multi-ciphertext motivation), HHK/Bindel et al. (proofs), Cremers et al. (binding). New: measured DOOM multi-ciphertext gain on HQC-shaped instances; explicit oracle-query baselines for the current spec.
**Hypothesis.** `H7a`: measured multi-ciphertext DOOM gain ≈ √(N·n) up to memory limits; combined with L1 this yields a message-recovery cost for `N = 2^{40}` ciphertexts of ≥ 2^{143 − 27} = 2^{116} gates `[EXTRAP]` — which would be a reportable multi-target observation requiring a spec statement, not an attack within NIST's single-target categories. `H7b`: PCO key recovery needs `Q ≤ 2^{20}` queries at hqc-128 (expected).
**Cost model.** 300 CPU-h for (i)–(ii) at scaled size; analysis time for (iii).
**Smallest discriminating experiment.** n = 1021 with N ∈ {1, 16, 256} ciphertexts: measured speed-up ratios.
**Baseline & controls.** Baseline: single-target L1 cost. Positive control: N = 1 reproduces L1. Negative control: ciphertexts under *different* keys must give no DOOM gain (different parity-check matrices).
**Support gate.** `H7a` ratios within 30% of √N across N.
**Kill criterion.** If multi-target gain is < N^{0.3}, drop the multi-target item.
**Resource limit.** 500 CPU-h, 1 month.
**Certificate.** Oracle transcripts (seeds, queries, responses), recovered keys; DOOM runs with seeds.
**Proof obligations.** Statement of the DOOM success probability with `N·n` targets; written analysis of binding properties of the final-spec KEM.

*(A weak-key lead — structured-support ISD and key-dependent DFR tails — is folded into L1(iii)/L2(ii); it is not distinct enough to stand alone.)*

---

## 6. Prioritized next-action table

| Priority | Action | Lead | Cost | Deliverable | Gate |
|---|---|---|---|---|---|
| 1 | Pull final 2026 HQC draft standard + team changelog; freeze the exact spec version for all experiments | §9 | 1 day | version matrix (sizes, hashes, CCA details) | — |
| 2 | Rust port of HQC-PKE/KEM + decoder instrumentation + `CertFail v1` | L3 | 2 weeks | differential harness vs. C reference | zero divergences on 10^6 inputs |
| 3 | QC-aware ISD implementation + estimator; calibration at n ≤ 1511 | L1 | 2,000 CPU-h | calibrated model, DOOM measurement | ratio ∈ [0.25, 4] |
| 4 | Scaled DFR study: i.i.d. control, key/randomness tails, salt grinding | L2 | 5,000 CPU-h | model-vs-measured report | `H2a–c` |
| 5 | Timing/taint/fault pass on current reference; RM blinding prototype | L6 | 500 CPU-h | leakage report, patch | `H6` |
| 6 | SAT/PB benchmark family; sum-leakage crossover | L4 | 3,000 CPU-h | encodings, negative/positive report | `H4b` |
| 7 | Multi-ciphertext DOOM + oracle baselines | L7 | 300 CPU-h | multi-target statement | `H7a` |
| 8 | Hybrid sieving/lattice negative baseline | L5 | 800 CPU-h | crossover map in gates | `H5` |

---

## 7. Classical vs. quantum summary (explicit separation) `[EST + EXTRAP]`

- **Classical, full parameters:** best known = ISD (BJMM/MO family) with DOOM; estimates ≈ 2^{140±10} / 2^{205±10} / 2^{265±10} bit-ops `[EXTRAP]`, to be replaced by L1 gate counts. No reduced-round notion exists (HQC is not iterated); "reduced" means reduced `n`. [pcc:unverified]
- **Quantum, full parameters:** Grover-ISD (Bernstein 2010) ≈ √(iterations) × per-iteration circuit; quantum-walk ISD improves exponents marginally (Kachigar–Tillich; Kirshanova); concrete circuit studies show large overheads. Under NIST's MAXDEPTH ≤ 2^{96}, Grover parallelization pushes costs back toward classical. No quantum method exploits QC structure beyond DOOM's classical gain. Quantum side of CCA proofs (QROM implicit rejection) is established in principle (Bindel et al. 2019), HQC-specific instantiation `[VERIFY]`.
- **Implementation/side-channel/fault:** all practical attacks on HQC to date are of this type (table #13–#18); they require physical or micro-architectural access and an unprotected implementation; none is a mathematical weakness.

---

## 8. Classic McEliece and BIKE as baselines / transfer checks `[EST, parameters VERIFY]`

- **Classic McEliece** (mceliece348864: n = 3488, t = 64, k = 2720; 460896; 6688128; 6960119; 8192128): generic ISD with gate-exact accounting (Bernstein–Chou) is the cleanest reference for L1's gate-unit methodology; algebraic distinguishers (#21) only touch high-rate alternant codes; practical SCA/fault results (#19) transfer as attack *classes* to HQC's polynomial products. Not NIST-selected; ISO track `[VERIFY]`.
- **BIKE** (Level 1: r = 12,323, w = 142, t = 134; Level 3: r = 24,659, w = 206, t = 199; Level 5: r = 40,973, w = 274, t = 264): reaction attacks (#10), weak keys (#20) and empirical DFR extrapolation (BGF decoder) are the transfer checks for L2; the sampler timing attack (#14) hit both schemes. BIKE's DFR is empirical; HQC's is model-based — different evidence types.

---

## 9. Post-cutoff verification required (2025-H2 → 2026-12)

| # | Query (exact) | Primary source to check | Why |
|---|---|---|---|
| 1 | `site:csrc.nist.gov HQC draft FIPS` / `"HQC-KEM" FIPS 20x draft 2026` | NIST CSRC publications; Federal Register notice | Normative parameter names, sizes, hash/XOF, implicit rejection details, comment period, any parameter change |
| 2 | `pqc-hqc.org specification changelog 2025 2026` | HQC team site, spec PDF "modifications" section | Confirm 2025-02 CCA-proof fix, removal of `d`, ciphertext sizes 4,433/8,978/14,421 |
| 3 | `"HQC" IND-CCA proof flaw 2024 2025 pqc-forum` | groups.google.com/a/list.nist.gov/g/pqc-forum | Who found the proof issue, its exploitability, fix adequacy |
| 4 | `ePrint 2025 2026 "HQC"` (all), `"quasi-cyclic" "decryption failure" 2025`, `"HQC" "failure boosting"` | eprint.iacr.org search | New DFR analyses, reaction attacks, weak keys |
| 5 | `TCHES 2025 2026 HQC side-channel`, `"HQC" single-trace`, `"HQC" masked implementation` | tches.iacr.org | New SCA/fault results and countermeasures on the 2023+ code |
| 6 | `decodingchallenge.org records 2025 2026` (SD, QC, Goppa, low-weight) | decodingchallenge.org hall of fame | Update L1 calibration points |
| 7 | `CryptAttackTester 2025 update QCSD`, `CryptographicEstimators release notes 2025 2026` | GitHub repos | Whether QC/DOOM modules exist; updated HQC numbers |
| 8 | `"dual attack" codes 2025 ePrint`, `"RLPN" 2025`, `"sieving" "information set decoding" 2025` | ePrint / EUROCRYPT-CRYPTO-ASIACRYPT 2025–26 programs | New generic decoding exponents |
| 9 | `liboqs release notes HQC 2025 2026`, `PQClean hqc 2025`, `GitHub advisory liboqs HQC` | open-quantum-safe/liboqs releases | Status of implementations, advisories |
| 10 | `ISO/IEC 18033-2 amendment Classic McEliece status 2026` | ISO OBP | Baseline status |
| 11 | `NIST SP 800-227 final KEM recommendations` | NIST CSRC | Usage/binding guidance interacting with L7 |
| 12 | `"quantum" "information set decoding" circuit 2025 2026` | ePrint, Quantum journals | Updated quantum cost claims |
| 13 | `"Keeping up with the KEMs" HQC binding` | CCS 2024 paper + follow-ups | Whether HQC's binding properties were analyzed |
| 14 | `NIST IR 8545 text: rationale HQC vs BIKE DFR` | NIST IR 8545 PDF | Exact wording for §3 |

---

## 10. Sources checked (from memory; details flagged where uncertain)

Primary standards/reports: NIST IR 8545 (Alagic et al., 2025, doi:10.6028/NIST.IR.8545); NIST IR 8413 (2022); NIST FIPS 203 (ML-KEM, 2024); NIST PQC Call for Proposals (2016) security categories; HQC submission packages (round 2 2019/2020, round 3 2020-10, round 4 2022-10, updates 2023-04-30, 2024, 2025-02 `[VERIFY]`; https://pqc-hqc.org); Classic McEliece round-4 submission (https://classic.mceliece.org); BIKE round-4 submission (https://bikesuite.org); HHK, TCC 2017; Bindel–Hamburg–Hövelmanns–Hülsing–Persichetti, TCC 2019; Hövelmanns–Hülsing–Majenz, ASIACRYPT 2022.

Scheme/structure: Aguilar Melchor–Blazy–Deneuville–Gaborit–Zémor, IEEE TIT 2018 (ePrint 2016/1194); Sendrier, ePrint 2021/1631 (constant-weight sampling).

Generic decoding: Prange 1962; Lee–Brickell 1988; Stern 1989; Dumer 1991; Canteaut–Chabaud, IEEE TIT 1998; Bernstein–Lange–Peters, PQCrypto 2008 and CRYPTO 2011 (ball-collision); Finiasz–Sendrier, ASIACRYPT 2009; May–Meurer–Thomae, ASIACRYPT 2011; Becker–Joux–May–Meurer, EUROCRYPT 2012; May–Ozerov, EUROCRYPT 2015; Both–May, PQCrypto 2018; Esser–Kübler–Zweydinger, FSTTCS 2021; Esser–Bellini, PKC 2022; Esser–May–Zweydinger, EUROCRYPT 2022; Esser–Zweydinger, EUROCRYPT 2023; Esser–May–Verbel–Wen, CRYPTO 2022; Esser–Verbel–Zweydinger–Bellini, ePrint 2023/589; Bernstein–Chou, CRYPTO 2024 `[VERIFY ePrint id]`; Sendrier, PQCrypto 2011 (DOOM); Aragon–Lavauzelle–Lequesne, decodingchallenge.org (2019).

Statistical/dual/sieving/lattice: Al Jabri 2001; Overbeck 2006; Debris-Alazard–Tillich, ISIT 2017; Carrier–Debris-Alazard–Meyer-Hillairet–Tillich, ASIACRYPT 2022 and EUROCRYPT 2024; Guo–Johansson–Nguyen, ePrint 2023/247; Ducas–Esser–Etinski–Kirshanova, EUROCRYPT 2024; Debris-Alazard–Ducas–van Woerden, IEEE TIT 2022; Chailloux–Debris-Alazard–Etinski, PQCrypto 2021.

QC-structure and weak keys: Löndahl et al., DCC 2016; Guo–Johansson–Stankovski, ASIACRYPT 2016; Sendrier–Vasseur, ePrint 2020/1232; Vasseur, PhD thesis 2021; Drucker–Gueron–Kostic, "QC-MDPC decoders with several shades of gray", PQCrypto 2020; Apon–Perlner–Robinson–Santini, CRYPTO 2020; Nosouhi et al., IEEE TIFS 2023 `[VERIFY]`.

Reaction/DFR: Guo–Johansson, ASIACRYPT 2020; D'Anvers–Guo–Johansson–Nilsson–Vercauteren–Verbauwhede, PKC 2019; D'Anvers–Vercauteren–Verbauwhede, PQCrypto 2019; D'Anvers–Rossi–Virdia, EUROCRYPT 2020.

Side-channel/fault/implementation: Wafo-Tapa et al., ePrint 2019/909; Paiva–Terada, SAC 2019; D'Anvers–Tiepelt–Vercauteren–Verbauwhede, TIS@CCS 2019; Schamberger et al., CARDIS 2020 and PQCrypto 2022; Goy–Loiseau–Gaborit, PQCrypto 2022; Guo et al., TCHES 2022 ("Don't Reject This"); Huang et al., TCHES 2024 `[VERIFY]`; Xagawa et al., ASIACRYPT 2021; Cayrel et al., EUROCRYPT 2021; Colombier et al., IEEE TIFS 2022; Cremers–Dax–Medinger, CCS 2024 `[VERIFY]`.

Algebraic (transfer only): Faugère–Gauthier-Umaña–Otmani–Perret–Tillich 2011/IEEE TIT 2013; Bardet–Mora–Tillich 2023; Couvreur–Mora–Tillich, ASIACRYPT 2023.

Quantum: Bernstein, PQCrypto 2010; Kachigar–Tillich, PQCrypto 2017; Kirshanova, PQCrypto 2018; Esser–Ramos-Calderer–Bellini–Latorre–Manzano, ePrint 2021/1608; Perriello–Barenghi–Pelosi 2023 `[VERIFY]`.

**Bottom line [pcc:unverified].** As of my cutoff, full-parameter HQC (hqc-128/192/256, 2023+ KEM) has no known mathematical attack below its claimed categories; the known practical attacks are all on pre-selection variants or unprotected implementations. The highest-value work is not "find a new ISD trick" but (1) putting the generic baseline into NIST's gate units with QC/DOOM/multi-ciphertext effects made explicit (L1, L7), (2) stress-testing the DFR model's key- and randomness-conditioned tails with replayable certificates (L2, L3), and (3) binding leakage evaluation to the current code with quantified countermeasures (L4, L6). Any claim of a full-parameter break must come with L1-style gate accounting and a replay certificate; none is being made here.
