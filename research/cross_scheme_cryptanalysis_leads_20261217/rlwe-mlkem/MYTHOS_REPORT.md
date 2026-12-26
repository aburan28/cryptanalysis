# ML-KEM (FIPS 203) and LWE/RLWE/MLWE Foundations — Cryptanalysis Lane Research Note

**Assessment date:** 2026-12-17  
**Model knowledge cutoff:** my reliable knowledge ends approximately **early 2025**. Everything dated after ~January 2025 is outside my evidence boundary; I do not assert any 2025–2026 result. Items flagged **[verify]** have bibliographic or numeric details I recall imperfectly. New assessments, predictions, and lead-specific claims are labeled **[pcc:unverified]**.  
**Evidence policy:** primary sources (FIPS/SP/IR, IACR ePrint/venues, challenge sites, vendor/author advisories) cited from memory with stable identifiers where known. No tools or browsing were used; no experiments were run.

---

## 1. Construction, standardized parameter sets, assumptions, generic baseline

### 1.1 K-PKE and ML-KEM (FIPS 203, August 13, 2024)

Ring \(R_q=\mathbb{Z}_q[X]/(X^{256}+1)\), \(q=3329\) (\(q\equiv 1 \bmod 256\), \(q\not\equiv 1\bmod 512\)), so \(X^{256}+1\) splits into 128 irreducible quadratics mod \(q\); the NTT is the corresponding "incomplete" CRT map (bijective, hence sampling \(\hat{A}\) directly in NTT domain is sampling uniform \(A\)).

- **KeyGen** (deterministic from 64-byte seed \((d,z)\)): \((\rho,\sigma)=G(d\,\|\,k)\) (the appended byte \(k\) is FIPS-203-specific domain separation); \(\hat A\in R_q^{k\times k}\) from SHAKE-128(ρ) by rejection sampling in NTT domain; \(s,e\leftarrow \mathrm{CBD}_{\eta_1}\) via PRF=SHAKE-256(σ,·); \(\hat t=\hat A\circ\hat s+\hat e\); \(ek=\mathrm{ByteEncode}_{12}(\hat t)\|\rho\); \(dk=\mathrm{ByteEncode}_{12}(\hat s)\|ek\|H(ek)\|z\).
- **Encaps**: \(m\leftarrow\{0,1\}^{256}\) (FIPS 203 dropped Kyber-r3's pre-hash of \(m\)); \((K,r)=G(m\|H(ek))\); \(r\leftarrow\mathrm{CBD}_{\eta_1}\), \(e_1\leftarrow\mathrm{CBD}_{\eta_2}^k\), \(e_2\leftarrow\mathrm{CBD}_{\eta_2}\); \(u=\mathrm{NTT}^{-1}(\hat A^{T}\circ\hat r)+e_1\), \(v=\mathrm{NTT}^{-1}(\hat t^{T}\circ\hat r)+e_2+\mathrm{Decompress}_1(m)\); \(c=\mathrm{Compress}_{d_u}(u)\|\mathrm{Compress}_{d_v}(v)\).
- **Decaps**: \(m'=\mathrm{Compress}_1(v'-s^{T}u')\); \((K',r')=G(m'\|H(ek))\); \(\bar K=J(z\|c)\) with \(J=\)SHAKE-256 (32 B); re-encrypt \(c'=\mathrm{Enc}(ek,m';r')\); output \(K'\) if \(c=c'\) else \(\bar K\) (**implicit rejection**; comparison must be constant-time). FIPS 203 §7 mandates input checks: ciphertext/key length, **modulus check** on \(ek\) (all 12-bit coefficients \(<q\)), and the **hash check** \(H(ek)\) vs. the copy stored in \(dk\).
- Hashes: \(G=\)SHA3-512, \(H=\)SHA3-256, \(J=\)SHAKE-256, XOF=SHAKE-128, PRF=SHAKE-256.
- Differences from Kyber round 3 (relevant when reading attack papers): no \(H(c)\) in the final key (\(K\) is the first 32 bytes of \(G\)'s output), no pre-hash of \(m\), implicit-rejection key is \(J(z\|c)\) rather than KDF, \(G(d\|k)\) domain separation, mandatory input validation. Parameters are unchanged from Kyber v3.02 (ML-KEM-512 keeps \(\eta_1=3\)). Kyber v1 (2017; \(q=7681\), different \(\eta\), \(d_u,d_v\)) and round-2 Kyber-512 (\(\eta_1=2\), \(\delta=2^{-178}\)) are **different schemes** for attack-accounting purposes.

### 1.2 Parameter sets (FIPS 203 Table 2; Kyber v3.02 spec)

| Set | \(k\) | \(\eta_1\) | \(\eta_2\) | \(d_u\) | \(d_v\) | \(|ek|\) B | \(|dk|\) B | \(|c|\) B | \(\delta\) (fail prob) | NIST cat. |
|---|---|---|---|---|---|---|---|---|---|---|
| ML-KEM-512 | 2 | 3 | 2 | 10 | 4 | 800 | 1632 | 768 | \(2^{-139}\) | 1 |
| ML-KEM-768 | 3 | 2 | 2 | 10 | 4 | 1184 | 2400 | 1088 | \(2^{-164}\) | 3 |
| ML-KEM-1024 | 4 | 2 | 2 | 11 | 5 | 1568 | 3168 | 1568 | \(2^{-174}\) | 5 |

CBD\(_\eta\): variance \(\eta/2\) (std 1.22 for \(\eta=3\); 1.0 for \(\eta=2\)); CBD\(_2\) pmf \((1,4,6,4,1)/16\) on \(\{-2..2\}\), entropy ≈ 2.03 bits/coeff; CBD\(_3\) pmf \((1,6,15,20,15,6,1)/64\), entropy ≈ 2.33 bits/coeff. Key-side LWE instance: secret dim \(N=256k\), \(M=256k\) samples, secret/error CBD\(_{\eta_1}\). Ciphertext-side instance: secret \(r\) (CBD\(_{\eta_1}\)), \(256k\) samples with error \(e_1+\Delta u\) (CBD\(_2\) + rounding noise of std ≈0.94 for \(d_u=10\), total std ≈1.37) plus 256 samples with error \(e_2+\Delta v\) (std ≈60 for \(d_v=4\); nearly useless to the attacker).

### 1.3 Exact assumption and baselines

- **Assumption:** decisional MLWE over \(R_q\), rank \(k\), with CBD\(_{\eta_1}\) secret and error (key) and the rounding-augmented instance (ciphertext); K-PKE IND-CPA reduces to two MLWE instances (Kyber spec Thm 1: \(\mathrm{Adv}^{\mathrm{CPA}}\le 2\cdot\mathrm{Adv}^{\mathrm{MLWE}}_{k+1,k,\eta}\), essentially tight). Worst-case reductions (Regev 2005; Lyubashevsky–Peikert–Regev 2010; Langlois–Stehlé 2015; Brakerski et al. 2013) **do not apply** at these parameters: they need Gaussian error of width \(\ge \omega(\sqrt{\log n})\cdot\)poly and \(n\to\infty\); ML-KEM's CBD noise is far narrower. Security is therefore assessed by **concrete cryptanalysis**, not by reductions (the Kyber submission says this explicitly).
- **Generic baseline (NIST CFP 2016, IR 8413):** Category 1 = AES-128 key search ≈ \(2^{143}\) classical gates / \(2^{170}/\mathrm{MAXDEPTH}\) quantum gates; Category 3 = AES-192 (\(2^{207}\) / \(2^{233}/\mathrm{MAXDEPTH}\)); Category 5 = AES-256 (\(2^{272}\) / \(2^{298}/\mathrm{MAXDEPTH}\)); MAXDEPTH ∈ \(\{2^{40},2^{64},2^{96}\}\).
- **Lattice baseline (core-SVP, Kyber v3.02 Table 4):** primal BKZ block size \(\beta=406/626/878\) for ML-KEM-512/768/1024; classical core-SVP \(2^{0.292\beta}=2^{118}/2^{183}/2^{256}\); quantum core-SVP \(2^{0.265\beta}=2^{107}/2^{166}/2^{232}\); "paranoid" \(2^{0.2075\beta}=2^{84}/2^{130}/2^{182}\). Core-SVP counts only the number of SVP-oracle calls as 1 and ignores the ~\(8d\) BKZ tours, polynomial factors, and memory — it is a comparability convention, not a gate count.

---

## 2. Frontier table (strongest relevant results through cutoff)

Legend: **E** = established (peer-reviewed/standards + reproduced), **C** = claim needing verification, **X** = extrapolation. "Full" = standardized parameters. Costs are as stated by the source in its own model; do not cross-compare columns with different models.

### 2.1 Mathematical cryptanalysis (classical unless stated)

| # | Target | Method | Result / cost (model) | Source | Status |
|---|---|---|---|---|---|
| 1 | Full ML-KEM-512/768/1024 (key or ct instance) | Primal uSVP: Kannan/Bai–Galbraith embedding + BKZ-β (progressive, sieve SVP oracle) | β=406/626/878, \(d\le 1025/1537/2049\); success condition \(\sqrt{\beta/d}\,\sigma\le\delta_\beta^{2\beta-d-1}q^{m/d}\); core-SVP \(2^{118}/2^{183}/2^{256}\) cl., \(2^{107}/2^{166}/2^{232}\) qu. | Alkim–Ducas–Pöppelmann–Schwabe, USENIX Sec 2016 (ePrint 2015/1092); Albrecht–Göpfert–Virdia–Wunderer, ASIACRYPT 2017 (ePrint 2017/815); Kyber spec v3.02 §5 (pq-crystals.org/kyber) | E (estimate; never executed at scale) |
| 2 | Same | Refined uSVP success probability per β; "last-jump" effect | BKZ-β succeeds with prob. well below 1 at the ADPS β; needs ~+5–15 β for high prob.; validated experimentally on small LWE | Postlethwaite–Virdia, PKC 2021 (ePrint 2020/1308); Dachman-Soled–Ducas–Gong–Rossi, CRYPTO 2020 (ePrint 2020/292, leaky-LWE-Estimator) | E (small-dim validation only) |
| 3 | Full | Sieve cost refinements: dimensions-for-free; BDGL hidden overheads | Effective sieve dim ≈ \(\beta-\beta\ln(4/3)/\ln(\beta/2\pi e)\) (≈ β−37 at β=406) [X for exact value]; BDGL bucketing overhead adds a non-negligible polynomial factor to gate counts | Ducas, EUROCRYPT 2018 (ePrint 2017/999); Ducas, PQCrypto 2022 (ePrint 2021/1484 [verify]) | E |
| 4 | Full ML-KEM-512 | Dual attack w/ FFT + modulus switching + sieve-output exploitation | ≈\(2^{137}\)–\(2^{138}\) gates ML-KEM-512 in a RAM-cost-free gate model [verify digits]; below NIST's \(2^{143}\) AES-128 line | MATZOV, "Report on the Security of LWE: Improved Dual Lattice Attack", Apr 2022 (Zenodo, doi 10.5281/zenodo.6412487 [verify]); Guo–Johansson, ASIACRYPT 2021 (ePrint 2021/1218 [verify]) | C (contested; see #5) |
| 5 | Dual-attack analysis | Independence heuristic of #4 shown contradicted by experiment; corrected score model | Predicted false-positive behaviour of candidate scores is wrong; corrected prediction model given; quantitative impact on #4 at ML-KEM params not settled at my cutoff | Ducas–Pulles, "Does the dual-sieve attack on LWE even work?", CRYPTO 2023 (ePrint 2023/302); Ducas–Pulles, "Accurate score prediction for dual-sieve attacks", ePrint 2023/1850 [venue verify] | E (negative result on heuristic); impact: open |
| 6 | Dual attacks, rigorous | Provable dual attack (no independence heuristic) | Rigorous analysis; conclusion: provable dual does not beat primal asymptotically in the analysed regime [verify precise statement] | Pouly–Shen, EUROCRYPT 2024 (ePrint 2023/1508); cf. Meyer-Hilfiger–Tillich TCC 2023; Carrier et al. ASIACRYPT 2022 (coding analogue) | E (rigorous), C (regime) |
| 7 | Full | Memory/RAM accounting dispute on ML-KEM-512 | NIST IR 8413 judged Kyber-512 ≥ Cat-1 once memory-access costs are charged; Bernstein disputed the arithmetic (adding vs multiplying cost factors) | NIST IR 8413 (2022); Bernstein blog "The inability to count correctly…" (2023-10-03, blog.cr.yp.to) [verify URL]; Kyber team pqc-forum response Dec 2022 | Unresolved (model dispute, not an attack) |
| 8 | Full | Quantum sieving | 0.265β is a heuristic asymptotic; with Grover-NNS overheads and MAXDEPTH limits, concrete quantum speedup is small (often < \(2^{10}\) at β≈400) [X]; best asymptotics \(2^{0.2570\beta}\) (quantum walks), \(2^{0.2563\beta}\) [verify] | Albrecht–Gheorghiu–Postlethwaite–Schanck, ASIACRYPT 2020 (ePrint 2019/1161); Chailloux–Loyer, ASIACRYPT 2021 (ePrint 2021/570); Bonnetain–Chailloux–Schrottenloher–Shen, EUROCRYPT 2023 | E |
| 9 | Full | Quantum polynomial-time LWE claim | Claimed poly-time quantum algorithm for LWE with certain modulus/noise; bug (step 9) acknowledged within days; claim withdrawn | Y. Chen, ePrint 2024/555 (April 2024, with author's retraction note) | E (no attack) |
| 10 | Full | BKW family | Needs \(2^{\Theta(N/\log N)}\) samples; ML-KEM exposes \(256k\) (pk) + \(256(k+1)\) (ct, different secret). Not applicable without sample amplification (which blows noise) | Blum–Kalai–Wasserman JACM 2003; Albrecht et al. DCC 2015 (ePrint 2012/636); Kirchner–Fouque CRYPTO 2015; Guo–Johansson–Stankovski CRYPTO 2015; Budroni et al. INDOCRYPT 2020 | E (negative) |
| 11 | Full | Arora–Ge / Gröbner (bounded error support \(2\eta+1\)) | Needs ≈\(\binom{N+2\eta+1}{2\eta+1}\) samples (≈\(2^{51}\) for \(N=512,\eta=3\)) vs 512 available; Gröbner with few samples has regularity degree making cost far above \(2^{200}\) [X] | Arora–Ge ICALP 2011; Albrecht–Cid–Faugère–Fitzpatrick–Perret, ACM CCA 2015 (ePrint 2014/1018); Sun–Tibouchi–Abe ACISP 2020 | E (negative) |
| 12 | RLWE/MLWE structure | "Weak RLWE instances" | Weak instances arise only in non-cyclotomic/badly-instantiated rings with error not spread over the canonical embedding; power-of-two cyclotomic with CBD error is unaffected | Elias–Lauter–Ozman–Stange CRYPTO 2015 (ePrint 2015/106); Castryck–Iliashenko–Vercauteren EUROCRYPT 2016 (2016/239); Peikert SCN 2016 (2016/351) | E (non-applicability) |
| 13 | Ideal lattices | Quantum Ideal-SVP (approx \(2^{\tilde O(\sqrt n)}\)) and pre-processing trade-offs | Applies to ideal lattices (rank-1 modules) only; no known transfer to RLWE (rank 2 after embedding) or MLWE \(k\ge2\) | Cramer–Ducas–Peikert–Regev EC 2016 (2015/313); Cramer–Ducas–Wesolowski EC 2017 (2016/885); Pellet-Mary–Hanrot–Stehlé EC 2019 (2019/215) | E |
| 14 | Module lattices | Structured reduction (module-LLL, ModuleSVP self-reduction, fast cyclotomic reduction) | Polynomial-factor speedups in reduction time; no improvement in achievable Hermite factor; no attack on MLWE at ML-KEM scale | Lee–Pellet-Mary–Stehlé–Wallet AC 2019 (2019/1035); Mukherjee–Stephens-Davidowitz CRYPTO 2020 (2019/1142); Kirchner–Espitau–Fouque CRYPTO 2020 [ePrint id verify] | E |
| 15 | Full | Hybrid guess+lattice / key enumeration for CBD keys | Representation-based enumeration of Kyber-512 keys ≈ \(2^{216}\) [verify]; hybrids give no gain for non-sparse CBD secrets per lattice-estimator (dual_hybrid ≈ primal within model noise) | Glaser–May, CANS 2023 (ePrint 2022/1337); May CRYPTO 2021 (2021/216); Espitau–Joux–Kharchenko INDOCRYPT 2020 (2020/515); Bi et al. (2021/152); Bernstein "Asymptotics of hybrid primal lattice attacks" ePrint 2023/1892 [verify] | E/C |
| 16 | Full | Decryption-failure (failure boosting, multi-target) | With \(\delta=2^{-139}/2^{-164}/2^{-174}\) and implicit rejection, finding even one failure costs beyond the claimed security in all published models [digits verify]; attacks shown practical only for Saber/Kyber variants with artificially raised δ or with oracles | D'Anvers et al. PKC 2019 (2018/1089); D'Anvers–Rossi–Virdia EC 2020 (2019/1399); Bindel–Schanck PQCrypto 2020 (2019/1392); D'Anvers–Batsleer PKC 2022 (2021/193); error dependencies: D'Anvers–Vercauteren–Verbauwhede PQCrypto 2019 (2018/1172) | E (negative for full) |
| 17 | Full (with PC oracle) | Key-mismatch / plaintext-checking oracle attacks | ≈1.3k / 1.8k / 2.2k oracle queries for Kyber-512/768/1024 [verify]; information-theoretic lower bounds given; oracle does not exist at ML-KEM's CCA interface | Qin–Cheng–Zhang–Pan–Hu–Ding, ASIACRYPT 2021 (ePrint 2021/123) | E (oracle-conditional) |
| 18 | Toy LWE | ML/transformer "attacks" (SALSA, PICANTE, VERDE) | Sparse binary secrets, large \(q\), heavy BKZ preprocessing; not applicable to CBD secrets at \(q=3329\) | Wenger et al. NeurIPS 2022; Li et al. CCS 2023; NeurIPS 2023 | E (non-applicability) |

### 2.2 Security reductions and binding/misuse properties

| # | Statement | Tightness at ML-KEM params | Source | Status |
|---|---|---|---|---|
| R1 | K-PKE IND-CPA ≤ 2·MLWE (two instances) | Tight (factor 2) | Kyber spec Thm 1; Bos et al. EuroS&P 2018 (2017/634) | E |
| R2 | FO\(^{\not\perp}\) (implicit rejection) ROM: IND-CCA ≤ ~IND-CPA + \(q_{RO}\delta\) + negligible | Essentially tight; \(q_{RO}\delta\le 2^{64-139}\) | Hofheinz–Hövelmanns–Kiltz TCC 2017 (2017/604) | E |
| R3 | QROM bounds: \(\mathrm{Adv}^{CCA}\le 2q\sqrt{\mathrm{Adv}^{CPA}}+\ldots\) (O2H) or \(O(q^2)\cdot\mathrm{Adv}^{CPA}\) (MRM) [exact forms verify] | **Vacuous** for ML-KEM-512 at \(q\approx2^{64}\): \(2^{65}\cdot2^{-59}\) or \(2^{128}\cdot2^{-118}>1\) (using core-SVP as the CPA bound). Claimed security rests on "no QROM-specific attack known" | Saito–Xagawa–Yamakawa EC 2018 (2017/1005); Jiang et al. CRYPTO 2018 (2017/1096); Bindel et al. TCC 2019 (2019/590); Kuchta et al. EC 2020; Don–Fehr–Majenz–Schaffner EC 2022 (2021/280) | E (arithmetic is mine but mechanical) |
| R4 | Decryption failures in QROM handled with correct worst/average-case definitions | δ terms harmless at \(2^{-139}\) | Hövelmanns–Hülsing–Majenz ASIACRYPT 2022 (2022/365) | E |
| R5 | Machine-checked IND-CCA + correctness of ML-KEM (EasyCrypt), verified Jasmin implementation | Covers FIPS 203 specifics (no \(H(c)\), \(J(z\|c)\)) [verify scope] | Almeida et al., "Formally verifying Kyber Episode V", CRYPTO 2024 (ePrint 2024/843 [verify]); Episode IV TCHES 2023 | E/C |
| R6 | Binding: ML-KEM is LEAK-BIND-K-PK/CT but **not** MAL-BIND-K-CT/PK (malformed keys/dk) | Protocol-relevant, not confidentiality | Cremers–Dax–Medinger CCS 2024 (2023/1933); Schmieg, ePrint 2024/523; X-Wing (Barbosa et al., 2024/039) | E |
| R7 | Anonymity/robustness of implicit-rejection FO KEMs | Kyber analysed anonymous; FIPS 203's key derivation change analysed in R5/R6 contexts | Grubbs–Maram–Paterson EC 2022; Xagawa EC 2022 | E |
| R8 | Worst-case ideal/module reductions; RLWE ≥ MLWE large-modulus reduction | Not applicable at \(n=256\), CBD noise; modulus-inflating | Langlois–Stehlé DCC 2015 (2012/090); Albrecht–Deo AC 2017 (2017/612); Boudgoust et al. JoC 2023 (2022/472) | E |

### 2.3 Implementation / side-channel / fault (never a mathematical break)

| # | Vector | Result | Source | Status |
|---|---|---|---|---|
| I1 | Power/EM PC-oracle (message decoding, re-encryption) | Full key recovery with hundreds–thousands of traces on unprotected implementations; "curse of re-encryption" exploits FO re-encryption generically | Ravi–Roy–Chattopadhyay–Bhasin TCHES 2020 (2019/948); Ueno et al. TCHES 2022 (2021/849) | E |
| I2 | Masked implementations | k-trace chosen-ciphertext attacks on masked Kyber; deep-learning attacks on 5th-order masked and shuffled implementations | Hamburg et al. TCHES 2021 (2021/956); Dubrova–Ngo–Gärtner 2023 (2022/1713); Backlund et al. 2023 [id verify] | E |
| I3 | Single-trace NTT attacks | Key/message recovery from one trace (belief propagation) | Primas–Pessl–Mangard CHES 2017 (2017/594); Pessl–Primas LATINCRYPT 2019 (2019/795) | E |
| I4 | Timing (software) | **KyberSlash** (secret-dependent division in compress/tomsg; demonstrated key recovery on Cortex-M4 [verify]); **clangover** (Clang-introduced branch in `poly_frommsg`, key recovery on reference code) | Bernstein et al., kyberslash.cr.yp.to (2023-12/2024-01), paper ePrint 2024/1049 [verify]; Purnal, github.com/antoonpurnal/clangover (2024-06) | E (fixed in maintained libs) |
| I5 | Faults | Skip re-encryption check → PC oracle; Roulette family on masked Kyber; fault-enabled CCA | Pessl–Prokop TCHES 2021 (2021/064); Xagawa et al. AC 2021 (2021/840); Hermelink–Pessl–Pöppelmann INDOCRYPT 2021 (2021/1222); Delvaux TCHES 2022 (2021/1622) | E |
| I6 | Rowhammer on FO decapsulation | Demonstrated on FrodoKEM; mechanism (corrupting re-encryption inputs) transfers in principle | Fahr et al. CCS 2022 | E (not on ML-KEM) |
| I7 | Masking countermeasures | First/higher-order masked Kyber; Cortex-M4 first-order | Bos et al. TCHES 2021 (2021/483); Heinz et al. (2022/058) | E |

---

## 3. Consensus, disagreements, misleading comparisons

**What is actually broken:** nothing at standardized parameters, by any mathematical method, classically or quantumly. Every published key-recovery on "Kyber/ML-KEM" at full parameters is (a) an implementation attack (I1–I6) with an explicit leakage/fault model, or (b) an oracle-conditional attack (PC oracle, #17), or (c) on a non-standard variant (raised δ, pre-round-3 Kyber-512, Kyber v1). [pcc:unverified]

**What is reduced-scale / toy-only:** all executed lattice attacks: the largest exact SVP record is Darmstadt SVP-challenge dimension ≥180 (GPU sieving, Ducas–Stevens–van Woerden 2021; later records up to ~190 claimed [verify]); ML-KEM-512 needs a BKZ-406 tour sequence on a ~1000-dim lattice. Darmstadt LWE-challenge records are far below ML-KEM scale [verify current table]. No public end-to-end attack artifact exists for a Kyber-structured instance with \(q=3329\), CBD\(_{2/3}\), and \(nk\ge 256\).

**Genuine disagreements (unresolved at my cutoff):** [pcc:unverified]
1. **ML-KEM-512 vs Category 1.** In a RAM-cost-free gate model, MATZOV's dual attack (if its heuristics held) lands ≈\(2^{137}\)–\(2^{138}\) < \(2^{143}\). NIST argues memory access costs restore the margin; Bernstein argues NIST's accounting is wrong; Ducas–Pulles show the dual heuristic itself is broken, which moves the dual estimate *up* by an amount not yet pinned down at ML-KEM scale. The honest state: ML-KEM-512's Cat-1 claim holds under primal-attack gate counts (≈\(2^{143}\)–\(2^{151}\) depending on sieve overhead model [verify]) and under corrected dual analyses as far as known, with a margin of at most a few bits in the most adversarial model. ML-KEM-768/1024 have margins of tens of bits in every model.
2. **Memory accounting.** Sieving needs \(2^{0.2075\beta}\) vectors (≈\(2^{84}\) at β=406, i.e., ≳\(2^{94}\) bits [X]); whether this is charged as \(\ge 2^{40}\)× overhead (3D/2D RAM energy models) or free changes ML-KEM-512's margin by ~30–40 bits. There is no standards-body-endorsed cost model beyond the gate count.
3. **Quantum.** The 0.265β figure is an asymptotic heuristic; AGPS 2020 shows real quantum NNS sieving gains are marginal under MAXDEPTH. Nobody disputes this qualitatively; the exponent used in headline comparisons is nevertheless 0.265.
4. **Decryption-failure dependence.** Failures across the 256 coefficients are correlated via shared norms; D'Anvers et al. 2019 showed this raises δ above the independence estimate. Whether the FIPS 203 δ values include a dependency correction should be checked against the Kyber security-estimate scripts **[verify]**.

**Commonly repeated misleading comparisons:** [pcc:unverified]
- "\(2^{118}\) vs AES-128's \(2^{143}\)": core-SVP exponents vs gate counts — unlike metrics.
- "\(2^{107}\) quantum": ignores MAXDEPTH and the near-absence of practical quantum sieving speedups.
- "ML-KEM broken with N traces / one fault": implementation leakage on a specific build; not a break of the standard.
- "Key-mismatch attack needs only ~1.3k queries": requires a plaintext-checking oracle that an IND-CCA KEM does not expose.
- "Dual attacks are faster than primal": true only under the now-contradicted independence heuristic.
- Attacks on Kyber v1 / round-2 Kyber-512 / Saber / raised-δ variants cited as ML-KEM results.
- "Quantum poly-time LWE" (Chen 2024): withdrawn.
- "Transformers solve LWE n=1024": sparse binary secrets, huge \(q\); irrelevant to CBD at \(q=3329\).
- "Provable security" claims for ML-KEM at 128-bit QROM security: the QROM bounds are numerically vacuous at ML-KEM-512 (R3).

**What remains open:** (i) exact concrete cost of corrected dual-sieve attacks at β≈400–900; (ii) whether module structure gives any super-polynomial advantage (no evidence either way; known speedups are polynomial); (iii) a validated success-probability model for BKZ on structured lattices at \(d\approx1000\); (iv) memory-aware cost models with consensus; (v) quantum sieving under realistic QRAM/depth; (vi) error-dependency-corrected δ for FIPS 203. [pcc:unverified]

---

## 4. Tooling and reproducible artifacts; reference-vs-attack gaps

| Artifact | What it does | Language | Gap for real attack evaluation |
|---|---|---|---|
| lattice-estimator (Albrecht et al.; github.com/malb/lattice-estimator; APS15 ePrint 2015/046) | Cost estimates (primal usvp/bdd/hybrid, dual/dual_hybrid, BKW, Arora–Ge) under pluggable cost models (`RC.ADPS16`, `RC.MATZOV`, `RC.ChaLoy21`, …) | Sage/Python | Treats MLWE as unstructured LWE; MATZOV model still default-available despite Ducas–Pulles; no memory-cost switch beyond model choice; never validated at \(d>\sim 200\) |
| leaky-LWE-Estimator (DDGR20; github.com/lducas/leaky-LWE-Estimator) | DBDD framework: integrates hints (perfect/modular/approximate/short-vector), predicts β | Sage | Gaussian/ellipsoid modelling of CBD; hint integration validated on small instances only |
| G6K (github.com/fplll/g6k), G6K-GPU-Tensor (DSvW21) | Sieving BKZ, SVP records; the only engine that can execute attacks at dims 100–180 | C++/Python (CUDA) | No Rust; large memory; no module-aware sieving |
| fplll/fpylll, flatter (Ryan–Heninger 2023) | LLL/BKZ (enumeration), simulators (CN11, BSW18) | C++/Python | Enumeration-based; simulators not validated on structured lattices |
| pq-crystals/security-estimates (Kyber scripts) | core-SVP β search; δ via pmf convolution | Python | Independence assumption across coefficients [verify]; not Rust; no certificate |
| MATZOV report code | Dual attack scripts/small experiments [existence/scope verify] | ? | Heuristics contradicted |
| Reference/verified implementations: pq-crystals/kyber (`standard` branch), PQClean, liboqs, libcrux (Rust, hax/F*-verified), RustCrypto `ml-kem`, aws-lc-rs, BoringSSL | FIPS 203 functionality | C/Rust | KATs prove functionality, not constant-time, fault, or binding behaviour; compiler can reintroduce leaks (clangover) |
| Test vectors: NIST ACVP (github.com/usnistgov/ACVP-Server), pq-crystals KATs, C2SP CCTV (github.com/C2SP/CCTV; modulus-overflow, "strcmp", "unlucky" vectors), Wycheproof ML-KEM [verify] | Conformance incl. negative tests | JSON | No vectors exercising failure-probability tails at scale; no side-channel or fault vectors |
| CT tooling: dudect, ctgrind/valgrind taint, TIMECOP (SUPERCOP), Jasmin CT checker, hax/F* for libcrux | Leakage-freedom checks | mixed | Not integrated with cryptanalytic cost estimation; source-level only |
| Challenges: Darmstadt SVP/LWE challenges; Crockett–Peikert RLWE challenges (ePrint 2016/782) | Calibration anchors | — | No MLWE challenge at ML-KEM's exact \((q,\eta,n)\) ladder |

**Key gap:** the entire ML-KEM security claim rests on *estimators* whose last empirical anchor is ~β≈100–130 / d≈180; there is no Kyber-structured instance ladder with executed primal **and** corrected dual attacks sharing one cost accounting. Rust tooling for lattice reduction is essentially absent; a Rust-first suite must either FFI to G6K/fplll or implement a sieve (feasible for dims ≤ 100 with AVX2/NEON).

---

## 5. Research leads

All hypotheses, cost predictions, and gates below are **[pcc:unverified]**. Rust-first: data generation, scoring, exact arithmetic, harnesses in Rust; BKZ/sieving via FFI (fplll/G6K) until a native sieve exists.

### L1 — MOD-NULL: module-structure null test on BKZ profiles and uSVP success

- **Mechanism / stage replaced:** replaces the unstructured-LWE assumption inside estimators (stage: "BKZ output profile → success condition"). Generate Kyber-structured instances (rings \(\mathbb{Z}_q[X]/(X^n+1)\), \(n\in\{32,64,128\}\), \(k\in\{1,2,3\}\), \(q=3329\), CBD\(_{2}\)/CBD\(_3\)) and matched unstructured instances with identical \((N=nk, M, q, \sigma)\). Run progressive BKZ (G6K via FFI) with identical seeds/tours; record Gram–Schmidt log-profiles per tour and the first β at which the embedded \((s,e,1)\) (or any of its \(n\) rotations \(X^i\cdot(s,e)\), all present in the module lattice) is found. [pcc:unverified]
- **Novelty boundary:** Postlethwaite–Virdia and DDGR validated on unstructured LWE; Kyber spec conservatively ignores the \(n\) rotations; module-LLL literature is asymptotic. No published head-to-head profile comparison at \(d=200\)–400 with Kyber's exact distributions is known to me.
- **Hypothesis:** H0: structured and unstructured profiles agree in slope within 1% and in \(\beta_{\text{succ}}\) within 2 (median) — the only structured effect is the ≤\(\log_2 n\)-bit success-probability gain from \(n\) rotations. H1: a systematic deviation exists (head concavity differs, or rotations give more than the union bound).
- **Cost model:** Setup: instance generation (Rust, \(O(N M)\) ops; negligible). Online per instance: BKZ with sieving to β≈60–95 on \(d\approx 2N+1\) (N≤384): 0.1–10 CPU-hours each (G6K, 32 threads), memory ≤16 GB. 3 sizes × 2 η × 2 structures × 100 instances ≈ 1200 runs ≈ 1500–4000 CPU-hours. Analysis: negligible.
- **Smallest discriminating experiment:** \(n=64,k=2\) (N=128, d=257), CBD\(_3\), 100 structured + 100 unstructured instances; compare \(\beta_{\text{succ}}\) distributions (Mann–Whitney) and per-tour profiles.
- **Baseline & controls:** baseline = CN11/BSW18 simulator prediction and PV21 success model. Positive control: planted instances with known rotation count (k=1 ideal lattice) where the rotation effect must appear. Negative control: unstructured LWE with Gaussian noise of same σ (must match simulator).
- **Support gate:** |Δmedian \(\beta_{\text{succ}}\)| ≤ 2 and slope deviation ≤1% with p>0.05 → accept H0; rotation gain measured as \(\log_2\) of success-probability ratio ≤ \(\log_2 n\).
- **Kill criterion:** if 200 instances show no deviation beyond gate at both \(n=64\) and \(n=128\), close the lead and record a calibrated "structure correction = 0 ± 2 β" entry for the estimator.
- **Resource limit:** 4000 CPU-hours, 64 GB RAM, 2 engineer-months.
- **Replay certificate:** per-instance seed (SHAKE-256 of master seed ‖ index), instance bytes, tour-by-tour GS profile, found vector, verification that \(As+e=b \bmod q\); SHA-256 manifest of all logs.
- **Formalization obligations:** prove that the primal lattice is an \(R\)-module containing exactly the \(n\) rotations as short vectors (Rust/Lean lemma on the rotation action and norm invariance); derive the union-bound success probability correction.

### L2 — LADDER: toy-to-full extrapolation calibration at fixed \((q,\eta)\), both instance types

- **Mechanism / stage replaced:** replaces the "β from the success condition" stage with an empirically fitted curve \(\beta_{\text{succ}}(N)\) for key-side (CBD\(_{\eta_1}\)/CBD\(_{\eta_1}\)) and ciphertext-side (CBD\(_{\eta_1}\) secret, CBD\(_2\)+rounding error with exact \(d_u\)) instances, at exactly \(q=3329\), varying \(N=nk\in\{64,96,128,160,192,256\}\) via \(n\) and \(k\). Compare to lattice-estimator (ADPS16 condition), PV21 probability model, and DDGR DBDD with exact per-coordinate variances (rounding noise is non-identical across \(u\) vs \(v\) blocks). [pcc:unverified]
- **Novelty boundary:** Darmstadt LWE challenges use Gaussian noise and different \(q\); Crockett–Peikert challenges are RLWE with different rings/noise. No published ladder at ML-KEM's exact distributions including ciphertext rounding noise is known to me.
- **Hypothesis:** the estimator's predicted β at 50% success is within +3/−1 of observed across the ladder; extrapolated slope \(d\beta/dN\) matches the estimator's within 3%. Alternative: a systematic offset \(\ge 5\) (would shift ML-KEM-512's core-SVP by ≥1.5 bits).
- **Cost model:** instances up to \(N=256\) (\(d\approx513\)) need β≈110–130: GPU sieving (G6K-GPU) ~10–100 GPU-hours each; ≥30 instances at the top rung → ~2000 GPU-hours; lower rungs ~1000 CPU-hours. Memory at β=130: ≈\(2^{27}\) vectors ≈ 30 GB.
- **Smallest discriminating experiment:** key-side and ct-side instances at \(N=128\), 50 each; measure β at 50% success vs estimator.
- **Baseline & controls:** baseline = lattice-estimator `primal_usvp` and PV21; positive control = Darmstadt LWE challenge instance of comparable size with known solution; negative control = instance with error std doubled (must need larger β per prediction).
- **Support gate:** fitted intercept/slope within gate at ≥4 rungs; residuals uncorrelated with N.
- **Kill criterion:** budget exhausted before 4 rungs with ≥30 instances each, or variance across instances too large to resolve 3 β.
- **Resource limit:** 2000 GPU-hours (A100-class), 1500 CPU-hours, 3 engineer-months.
- **Replay certificate:** as L1 plus GPU sieve logs; the solution vector verified in Rust against the instance (and for ct-side, against the actual ML-KEM encapsulation that produced it).
- **Formalization:** state the ct-side instance exactly as an LWE instance with heteroscedastic error (prove the decomposition \(u = A^T r + e_1 + \Delta u\) with \(\Delta u\) distribution derived from Compress\(_{d_u}\)); publish the ladder as a public challenge set with Rust generator.

### L3 — PMF-HYBRID: distribution-aware final stage and representation-based hybrid for CBD secrets

- **Mechanism / stage replaced:** replaces (a) the Gaussian-model final CVP/Babai step after BKZ by pmf-weighted (discrete-pruning-style) enumeration using exact CBD\(_\eta\) probabilities, and (b) the "guess \(g\) coordinates uniformly" hybrid by Glaser–May representation enumeration over CBD keys combined with Howgrave-Graham-style lattice on the remaining \(N-g\) coordinates (MITM via collisions on the lattice-reduced projection). [pcc:unverified]
- **Novelty boundary:** Glaser–May enumerate full keys (no lattice); Howgrave-Graham/hybrid-dual analyses assume sparse/ternary secrets; Aono–Nguyen discrete pruning is distribution-agnostic. The combination at CBD distributions is unexplored to my knowledge; the expected outcome is a null (no gain), which is itself the deliverable.
- **Hypothesis:** for CBD\(_2\)/CBD\(_3\) at \(q=3329\), (a) gives ≤ 3 bits improvement and (b) crosses over the pure primal attack for no \(g\in[1,N]\) (total cost ≥ primal cost − 2 bits in the same gate model).
- **Cost model (attack, in the chosen gate model):** stage 1 BKZ-β' on \(d-g\) dims: \(2^{0.292\beta'}\cdot\)poly; stage 2 enumeration of guesses: \(2^{H_{\text{rep}}(g)}\) where \(H_{\text{rep}}\) is the representation-technique exponent for CBD (≈0.42·g bits for CBD\(_2\) [X]); stage 3 per guess a Babai/pruned enumeration of cost \(C_{\text{enum}}(\beta')\). Memory: sieve \(2^{0.2075\beta'}\) + MITM lists. Experiment cost: toy \(N=128\), sweeps over \(g\in\{0,8,16,32\}\): ≈500 CPU-hours.
- **Smallest discriminating experiment:** \(n=64,k=2\), fix total success at 50%, measure wall-clock and modelled gates for \(g=0\) vs \(g=16\) with representation enumeration implemented in Rust.
- **Baseline & controls:** baseline = L2's calibrated primal cost at the same instance; positive control = ternary sparse secret (weight 32/128) where hybrids are known to win; negative control = uniform-\(\{-\eta..\eta\}\) secret (representation gain should vanish).
- **Support gate:** any configuration with measured cost ≤ primal − 4 bits at \(N=128\) that also extrapolates (via L2 slope) to ≤ primal − 4 bits at \(N=512\).
- **Kill criterion:** no configuration beats primal − 2 bits at both \(N=96\) and \(N=128\) → publish negative result and remove hybrid from ML-KEM threat model with evidence.
- **Resource limit:** 800 CPU-hours, 2 engineer-months.
- **Replay certificate:** guesses tried (count), lattice logs, recovered key verified against instance; gate-count script with fixed constants from AGPS20/MATZOV models (both reported).
- **Formalization:** derive the representation count for CBD\(_\eta\) sums (prove the exponent formula); prove correctness of the heteroscedastic Babai bound used in stage 3.

### L4 — DUAL-SCORE: empirical verification of corrected dual-sieve score distributions at scale (Rust)

- **Mechanism / stage replaced:** replaces the dual attack's "score distribution of wrong candidates" stage (MATZOV independence heuristic) with the Ducas–Pulles corrected model, empirically validated on Kyber-structured toys, then propagated into a cost model for β∈[380,900]. Implementation: Rust FFT over \(\mathbb{Z}_p^{k_{\text{fft}}}\) after modulus switching, scoring \(S(\tilde s)=\sum_j \cos(2\pi\langle w_j,b-\tilde A\tilde s\rangle/q)\) for all \(2^{\cdot}\) candidates; dual short vectors from G6K sieve output (FFI). [pcc:unverified]
- **Novelty boundary:** Ducas–Pulles ran experiments on small unstructured instances; MATZOV's numbers for ML-KEM remain the cited "lowest" estimates. A reproducible, larger-scale structured validation with explicit false-positive counts is missing.
- **Hypothesis:** the Ducas–Pulles model predicts the empirical quantiles of wrong-candidate scores within 5% at \(N=128\), \(2^{16}\)–\(2^{20}\) dual vectors, \(k_{\text{fft}}\in\{8,12\}\); the MATZOV model mispredicts the 99.9% quantile by >20%; propagating the corrected model raises the ML-KEM-512 dual estimate above the primal estimate in the same gate model.
- **Cost model:** sieve stage (toy): β=60–90, 1–10 CPU-hours per instance; scoring: \(N_{\text{dual}}\cdot p^{k_{\text{fft}}}\) multiply-adds via FFT: \(2^{20}\cdot 2^{12}\cdot\log\) ≈ \(2^{36}\) flops ≈ minutes in Rust; 200 instances ≈ 1500 CPU-hours. Memory: \(2^{20}\) vectors × 128 dims × 2 B ≈ 256 MB.
- **Smallest discriminating experiment:** 20 instances at \(N=96\), \(2^{16}\) dual vectors, \(k_{\text{fft}}=8\): empirical score histograms vs both predictions (KS test).
- **Baseline & controls:** baseline = MATZOV prediction; positive control = synthetic independent Gaussian scores (both models must agree); negative control = correct candidate score (must separate as predicted by both).
- **Support gate:** KS p>0.05 for DP model and p<0.001 for MATZOV in ≥80% of instances; corrected ML-KEM-512 dual cost ≥ primal cost in the matched model.
- **Kill criterion:** both models fail KS at p<0.001 in >50% of instances → neither model is usable; escalate to a new model (do not report a number).
- **Resource limit:** 2000 CPU-hours, 3 engineer-months.
- **Replay certificate:** dual vectors (hashes), instance seeds, score arrays, histograms; a deterministic Rust re-scorer that recomputes scores from stored dual vectors.
- **Formalization:** prove the FFT scoring identity and the modulus-switching noise bound; formally state the correlation structure of scores (shared dual vectors) that the DP model captures.

### L5 — CP-LEAK: CP-SAT / cutting-planes PB / MaxSAT for leakage-constrained residual LWE vs DBDD (the SAT/CP lead)

- **Mechanism / stage replaced:** replaces the "integrate side information then run lattice" stage (DBDD + BKZ) with exact combinatorial solving when leakage shrinks per-coefficient entropy. Model: unknown \(s\in\{-\eta..\eta\}^N\), \(e\in\{-\eta..\eta\}^M\), equations \(\langle a_i,s\rangle+e_i-q t_i=b_i\) with integer slack \(t_i\in[-\lceil N\eta/2\rceil,\lceil N\eta/2\rceil]\); leakage as (i) hard domain restrictions (e.g., Hamming weight of the 2's-complement or CBD-bit representation known → ≤2 candidates/coeff), (ii) soft weighted constraints from leakage likelihoods (MaxSAT: unit soft clauses weighted by \(-\log P\)). [pcc:unverified]
- **Encoding sizes (explicit):**
  - *CP-SAT / MIP (OR-Tools CP-SAT via FFI; HiGHS via `highs` crate):* \(N+M\) bounded integer vars + \(M\) slack ints; \(M\) linear equalities with \(N+2\) nonzeros each → ≈\(M(N+2)\) coefficients (ML-KEM-512 key instance: 512·514 ≈ 2.6×10⁵ nonzeros; trivial to state). CP-SAT's lazy-clause-generation with LP relaxation and large-coefficient linear propagation is the solver-specific advantage: no bit-blasting of 12-bit multiplications.
  - *Pseudo-Boolean cutting planes (RoundingSat):* one-hot \(s_j=\sum_v v\cdot x_{j,v}\) (\(2\eta+1\) Booleans/coeff) → PB equalities with coefficients up to \(q\cdot N\eta\); size ≈ \(M\cdot(2\eta+1)(N+1)\) literals ≈ 2×10⁶ for N=M=512. Advantage: cutting-planes proof system reasons about linear modular constraints where resolution (CDCL) is exponentially weak.
  - *Pure CNF (CaDiCaL/Kissat via RustSAT):* constant-multiplier mux (\((2\eta+1)\)·12 bits) + adder tree of \(N\) 21-bit values ≈ 7 clauses/full-adder → ≈\(N\cdot 21\cdot 7\approx 3.8\times10^4\) clauses/equation, ≈\(2\times10^7\) clauses for N=M=512 (plus mod-\(q\) comparator). Feasible to generate; expected hopeless without leakage — this is the negative control.
  - *SMT (bitwuzla/z3 QF_BV):* bit-blasts to the CNF size above; word-level rewriting offers little for dense random linear systems; included only as a baseline.
  - *MaxSAT (RC2 core-guided or stratified; via RustSAT bindings):* hard part as PB/CNF above; soft part \(N(2\eta+1)\) weighted units.
- **Novelty boundary:** SAT on plain LWE is known to be uncompetitive; DBDD is the standard leakage tool (DDGR20); belief propagation is standard for NTT leakage (Primas et al.). An explicit crossover map "fraction/quality of leakage vs solver" for ML-KEM's exact \((q,\eta)\) is, to my knowledge, unpublished.
- **Hypothesis:** there exists a leakage regime (≥65% of coefficients exactly known, or all coefficients reduced to ≤2 candidates) where CP-SAT or RoundingSat solves \(N=256\) key-side instances in <1 hour while DBDD+BKZ needs >10 hours; below ~40% exact knowledge, lattice wins by >10× at \(N\ge128\).
- **Cost model:** encoding generation \(O(NM)\) (ms); CP-SAT solve: unknown, measure (expected exponential in residual entropy: ≈\(2^{0.6\cdot H_{\text{res}}}\) node expansions [X]); DBDD baseline: hint integration \(O(N^3)\) + BKZ-β(\(H_{\text{res}}\)) via FFI. Experiment grid: \(N\in\{64,128,256\}\) × leakage fraction \(\{0.3,0.4,…,0.9\}\) × 20 instances × 4 solvers ≈ 3000 CPU-hours with 1-hour timeouts.
- **Smallest discriminating experiment:** \(N=128\), 70% coefficients known, 20 instances: CP-SAT vs RoundingSat vs DBDD+BKZ wall-clock.
- **Baseline & controls:** baseline = leaky-LWE-Estimator DBDD prediction + actual BKZ run. Positive control: 100% leakage of \(s\) (all solvers must finish instantly; verifies encoding). Negative control: 0% leakage at \(N=64\) (lattice solves in seconds; SAT/PB should time out → confirms expected weakness).
- **Support gate:** crossover point exists at \(N=256\) with CP/PB faster by ≥10× in the high-leakage regime, and the regime overlaps a documented real leakage model (e.g., HW-of-coefficient single-trace classification rates from I3 papers).
- **Kill criterion:** no solver beats DBDD+BKZ by ≥2× at any leakage ≤90% for \(N=128\) → conclude combinatorial solvers only matter for near-complete leakage; close.
- **Resource limit:** 3000 CPU-hours, 2 engineer-months.
- **Replay certificate:** instance seeds, leakage masks, solver logs, DRAT/VeriPB proofs where supported (Kissat DRAT; RoundingSat VeriPB) for UNSAT sub-calls, and Rust verification of recovered \(s\).
- **Formalization:** prove encoding soundness/completeness (bijection between model solutions and \((s,e)\) with \(|e_i|\le\eta\)); for MaxSAT, prove the optimum equals the MAP estimate under the leakage likelihood model.

### L6 — DELTA-CERT: exact, certified decryption-failure probability with error-dependency correction; multi-target failure-boosting bound

- **Mechanism / stage replaced:** replaces the Python independence-assumption script by a Rust exact-dyadic-rational computation: per-coefficient failure term \(w=\langle e,r\rangle+e_2+\Delta v-\langle s,e_1+\Delta u\rangle\) (inner products over \(256k\) ring coefficients, with the ring multiplication's sign pattern handled by symmetry), pmf via exact big-integer convolution (CBD products have dyadic probabilities; rounding noise distributions enumerated exactly from Compress\(_{d}\) over uniform inputs), \(\delta_{\text{coeff}}=\Pr[|w|>\lceil q/4\rceil]\) (exact threshold incl. Compress\(_1\) rounding), then (i) \(\delta_{\text{indep}}=1-(1-\delta_{\text{coeff}})^{256}\), and (ii) a dependency-corrected \(\delta\) by conditioning on \((\|s\|^2,\|e\|^2)\) (the shared quantities that correlate coefficients), i.e., \(\delta=\mathbb{E}_{\|s\|,\|e\|}[1-(1-\delta_{\text{coeff}}(\|s\|,\|e\|))^{256}]\) with exact outer pmf over norms. Then compute the D'Anvers–Batsleer multi-target failure-boosting work for \(2^{64}\) targets using these pmfs. [pcc:unverified]
- **Novelty boundary:** Kyber scripts (independence) and DVV19 (dependency, Monte-Carlo/approximate) exist; an exact-rational, certified computation for the FIPS 203 parameters with both numbers side by side is not published to my knowledge.
- **Hypothesis:** \(\delta_{\text{indep}}\) reproduces \(2^{-139}/2^{-164}/2^{-174}\) to within 0.3 bits; the dependency correction increases δ by <3 bits; single-failure search cost under multi-target boosting remains >\(2^{140}\) operations for ML-KEM-512 [X].
- **Cost model:** pmf support ≈ ±\(\eta_1\eta_2\cdot 256k\cdot 2\) ≈ ±1.5×10⁴ (plus rounding tails) → arrays of ~\(2^{16}\) big rationals with denominators up to \(2^{\approx 4\cdot 2\eta\cdot 512}\) ≈ \(2^{12000}\) bits; convolution via Karatsuba/NTT over big ints: \(\le 2^{16}\cdot\) 1.5 kB × log → minutes; norm-conditioned version: ~\(10^3\) norm classes × same → hours. Memory <8 GB.
- **Smallest discriminating experiment:** ML-KEM-512 only; compare to the Kyber script's output; report both δ values and the norm-conditioned curve.
- **Baseline & controls:** baseline = pq-crystals/security-estimates output. Positive control: a toy (\(n=4\)) where δ can be computed by exhaustive enumeration in Rust and must match. Negative control: deliberately mis-set threshold (\(q/8\)) must produce a drastically different number (catches threshold bugs).
- **Support gate:** agreement with baseline within 0.3 bits under independence; corrected value documented with exact rational certificate.
- **Kill criterion:** if correction exceeds 8 bits (δ > \(2^{-131}\) for ML-KEM-512), escalate as a finding requiring FIPS 203 security-estimate review; otherwise archive.
- **Resource limit:** 50 CPU-hours, 3 engineer-weeks.
- **Replay certificate:** exact rational δ (numerator/denominator hashes), pmf arrays, independent re-computation using `num-bigint` vs `rug` backends.
- **Formalization:** prove the failure condition equivalence (ML-KEM decaps returns \(m'\ne m\) iff some coefficient of \(w\) exceeds the exact threshold set, including Compress/Decompress rounding); verify the symmetry argument for ring-product coefficient distribution (sign pattern of negacyclic convolution).

### L7 — KAT-DIFF: Rust conformance, negative-vector, constant-time, and simulated-oracle harness (implementation lane, explicitly non-mathematical)

- **Mechanism / stage replaced:** replaces ad-hoc KAT checks by a single Rust driver exercising RustCrypto `ml-kem`, libcrux-ml-kem, PQClean/pq-crystals/liboqs via FFI: (1) ACVP + pq-crystals KATs; (2) CCTV negative vectors (modulus-overflow ek must be rejected; wrong-length ct; corrupted \(H(ek)\) in dk; implicit rejection output must equal \(J(z\|c)\) computed independently; "unlucky" rejection-sampling vectors; short-circuit-compare vectors); (3) differential timing (dudect-style t-tests on decaps with valid vs. invalid ciphertexts, and on `poly_compress`/`poly_tomsg` inputs) across compilers/flags (gcc/clang, −O0…−O3, LTO) with the KyberSlash-era and clangover builds as **positive controls**; (4) a simulated PC-oracle attack (Qin et al.) run only against a deliberately leaky build, reporting query counts — labelled as implementation attack. [pcc:unverified]
- **Novelty boundary:** each piece exists (ACVP, CCTV, dudect, clangover PoC); the integrated, versioned, cross-implementation Rust harness with positive-control known-bad builds does not, to my knowledge.
- **Hypothesis:** all maintained implementations pass (1)–(2); at least one compiler/flag combination of a C reference produces a detectable timing dependency (positive control reproduces); the simulated oracle attack needs ≈1.3k–2.2k queries, matching Qin et al. within 10%.
- **Cost model:** engineering 6 weeks; CPU: KATs seconds; timing tests \(10^6\) decapsulations × configs ≈ 10 CPU-hours; oracle sim: minutes.
- **Smallest discriminating experiment:** run CCTV modulus-overflow and strcmp vectors + clangover build against all implementations.
- **Baseline & controls:** as above (known-bad builds positive; libcrux verified build negative).
- **Support gate:** harness flags both known-bad builds and passes all maintained builds; discrepancy list published.
- **Kill criterion:** n/a (infrastructure); de-prioritize if no implementation under evaluation is in scope.
- **Resource limit:** 1.5 engineer-months, 50 CPU-hours.
- **Replay certificate:** pinned commit hashes, compiler versions, vector hashes, timing raw samples, t-statistics.
- **Formalization:** none beyond vector-generation correctness (independent ML-KEM implementation used as oracle for expected outputs, cross-checked against ACVP).

### L8 — QDEPTH: quantum sieving cost re-derivation under MAXDEPTH with explicit QRAM assumptions (analysis lead)

- **Mechanism / stage replaced:** replaces the headline \(2^{0.265\beta}\) with a parameterized gate/depth model (AGPS20 framework: Grover-based NNS inside BDGL filtering; quantum-walk variants) evaluated at β∈{369,406,590,626,840,878} (with/without dimensions-for-free), MAXDEPTH∈{\(2^{40},2^{64},2^{96}\)}, and three QRAM cost assumptions (free, \(\log\), linear). [pcc:unverified]
- **Novelty boundary:** AGPS20 gives the framework and numbers for several β; subsequent quantum-walk sieves have asymptotics but fewer concrete tables [verify]; no table aligned to FIPS 203's three sets with explicit QRAM assumptions is known to me.
- **Hypothesis:** at MAXDEPTH ≤ \(2^{64}\), the quantum gate count for β=406 exceeds classical/\(2^{8}\) under any QRAM assumption except free QRAM; under linear-cost QRAM, quantum offers no advantage at any ML-KEM level.
- **Cost model:** analytic; implementation in Rust of the AGPS cost formulas (circuit sizes for popcount-based filtering, Grover iterations, depth) ≈ 2 engineer-weeks; compute ≈ seconds.
- **Smallest discriminating experiment:** reproduce AGPS20's published table entries (positive control); then extend.
- **Baseline & controls:** baseline = AGPS20 numbers; negative control = setting Grover overhead to zero must recover 0.265β asymptotics.
- **Support gate:** reproduction within 1 bit of AGPS20; extended table published with assumptions.
- **Kill criterion:** failure to reproduce AGPS20 within 2 bits after audit → model implementation untrustworthy; stop.
- **Resource limit:** 3 engineer-weeks.
- **Replay certificate:** formulas as code with unit tests against AGPS20 table values.
- **Formalization:** prove the depth lower bound of sequential Grover iterations within a sieve iteration under the chosen circuit model (Lean/Coq statement of the counting argument).

---

## 6. Prioritized next-action table

| Priority | Action | Lead | Why first | Cost | Gate |
|---|---|---|---|---|---|
| 1 | Exact certified δ for FIPS 203 (indep. + dependency-corrected) | L6 | Cheap, certifiable, directly audits a standard's number | 3 wk, 50 CPU-h | within 0.3 bits of spec; correction <3 bits |
| 2 | Rust KAT/negative-vector/CT harness with known-bad positive controls | L7 | Ensures every later experiment targets a faithful implementation | 6 wk | flags clangover/KyberSlash builds |
| 3 | Structured vs unstructured BKZ null test at N=128 | L1 | Anchors all estimator use on module lattices | 1.5k CPU-h | |Δβ|≤2 |
| 4 | Dual-score model validation at N=96/128 | L4 | Resolves the only live "below Cat-1" claim's mechanism | 2k CPU-h | DP model passes KS; MATZOV fails |
| 5 | Ladder calibration incl. ct-side rounding noise | L2 | Produces public challenge set + slope for extrapolation | 2k GPU-h | β within +3/−1 |
| 6 | CP-SAT/RoundingSat vs DBDD leakage crossover map | L5 | Feeds side-channel evaluation with exact combinatorial tools | 3k CPU-h | ≥10× speedup regime exists |
| 7 | PMF-hybrid null result | L3 | Closes a recurring "hybrid attack" question with evidence | 800 CPU-h | no config beats primal −2 bits |
| 8 | Quantum depth-aware table | L8 | Analysis-only; improves public comparisons | 3 wk | reproduces AGPS20 |

---

## 7. Post-cutoff verification required (remainder of 2026)

Exact queries to run against primary sources (none performed here):
1. `site:csrc.nist.gov "FIPS 203" errata OR update 2025 OR 2026` — any change notices to ML-KEM; `"SP 800-227" final` (KEM recommendations; was draft Jan 2025); `"NIST IR 8547" final` (transition timelines).
2. `site:eprint.iacr.org (ML-KEM OR Kyber) (dual attack OR "dual-sieve") 2025` and `Ducas Pulles "score prediction"` follow-ups; `Pouly Shen dual attack 2025`; `MATZOV LWE report 2025` — settle item #5/#7 quantitatively.
3. `site:groups.google.com/a/list.nist.gov/g/pqc-forum "Kyber-512" 2025` and `blog.cr.yp.to 2025 Kyber` — status of the memory-accounting dispute.
4. `github.com/malb/lattice-estimator releases 2025 2026` — default cost model changes, structured-LWE support, any ML-KEM figure changes.
5. `latticechallenge.org svp-challenge` hall of fame and `lwe_challenge` table — new sieving records (dimension >190?) and any G6K-GPU releases.
6. `site:eprint.iacr.org "module lattice" (sieving OR BKZ) 2025` and `"Module-LWE" cryptanalysis 2025` — any structural advantage beyond polynomial.
7. `site:eprint.iacr.org quantum algorithm LWE 2025` and follow-ups to ePrint 2024/555; `quantum sieving MAXDEPTH 2025`.
8. `kyberslash.cr.yp.to` updates; `CVE ML-KEM 2025`, `CVE Kyber 2025`; `github.com/antoonpurnal/clangover` follow-ups; `TCHES 2025 KyberSlash` final citation.
9. `site:eprint.iacr.org (ML-KEM OR Kyber) side-channel 2025` and `fault attack ML-KEM 2025` — new implementation attacks and their leakage models.
10. `"decryption failure" (ML-KEM OR Kyber) 2025` — any multi-target or dependency-corrected δ results.
11. `rfc-editor.org "ML-KEM"`: TLS hybrid (`draft-ietf-tls-ecdhe-mlkem` → RFC?), pure ML-KEM in TLS (`draft-ietf-tls-mlkem`), HPKE/IKEv2/CMS/LAMPS ML-KEM documents (`draft-ietf-lamps-kyber-certificates`, `draft-ietf-lamps-cms-kyber`) — misuse-relevant combiner and encoding decisions.
12. `github.com/C2SP/CCTV ML-KEM` and `github.com/usnistgov/ACVP-Server ML-KEM` changelogs; `Wycheproof ML-KEM` — new negative vectors.
13. `EasyCrypt ML-KEM 2025`, `libcrux verification 2025`, `Jasmin ML-KEM` — scope of machine-checked proofs vs FIPS 203 final text.
14. `Cremers KEM binding 2025`, `X-Wing RFC`, `ML-KEM MAL-BIND` — binding-property developments affecting protocol misuse.
15. `Glaser May LWE key enumeration 2025`, `hybrid lattice attack CBD secret 2025` — hybrid cost updates.
16. `CMVP ML-KEM validated modules 2025`, `FIPS 140-3 IG ML-KEM` — implementation-requirement changes (side-channel expectations).

---

## 8. Sources checked (from training knowledge; bibliographic details to be confirmed where marked)

Standards: FIPS 203 (NIST, 2024-08-13, doi:10.6028/NIST.FIPS.203); NIST IR 8413 (2022); NIST IR 8547 ipd (2024); SP 800-227 ipd (2025-01) [status verify]; NIST PQC Call for Proposals (2016) security categories.  
Scheme: Kyber v3.02 spec (Avanzi et al., 2021, pq-crystals.org/kyber); Bos et al. EuroS&P 2018 / ePrint 2017/634.  
Foundations/reductions: Regev STOC 2005; LPR EUROCRYPT 2010; Langlois–Stehlé DCC 2015 (2012/090); BLPRS STOC 2013; Peikert STOC 2009; Albrecht–Deo AC 2017 (2017/612); Boudgoust et al. JoC 2023 (2022/472); HHK TCC 2017 (2017/604); SXY EC 2018 (2017/1005); JZCWM CRYPTO 2018 (2017/1096); BHHHP TCC 2019 (2019/590); KSSSS EC 2020; DFMS EC 2022 (2021/280); HHM AC 2022 (2022/365); Almeida et al. CRYPTO 2024 [verify]; Cremers–Dax–Medinger CCS 2024 (2023/1933); Schmieg 2024/523; X-Wing 2024/039; Grubbs–Maram–Paterson EC 2022; Xagawa EC 2022.  
Lattice attacks/cost models: ADPS16 (2015/1092); AGVW17 (2017/815); APS15 (2015/046) + lattice-estimator; DDGR20 (2020/292); PV21 (2020/1308); BDGL SODA 2016 (2015/1128); Laarhoven PhD 2015; Ducas EC 2018 (2017/999); Ducas PQCrypto 2022 [id verify]; AGPS20 (2019/1161); Chailloux–Loyer AC 2021 (2021/570); BCSS EC 2023 [verify]; G6K EC 2019 (2019/089); DSvW EC 2021 (2021/141); Chen–Nguyen AC 2011; Bai–Stehlé–Wen AC 2018; ABFKSW CRYPTO 2020 (2020/707); Aono–Nguyen–Seito–Shikata CRYPTO 2018; MATZOV 2022 [DOI verify]; Guo–Johansson AC 2021 [id verify]; Ducas–Pulles CRYPTO 2023 (2023/302) and 2023/1850; Pouly–Shen EC 2024 (2023/1508); Meyer-Hilfiger–Tillich TCC 2023; Carrier et al. AC 2022; Espitau–Joux–Kharchenko (2020/515); Albrecht–Shen (2022/656); Bi et al. (2021/152); Glaser–May CANS 2023 (2022/1337); May CRYPTO 2021 (2021/216); Howgrave-Graham CRYPTO 2007; Bernstein 2023/1892 [verify]; Bernstein blog 2023-10-03 [URL verify]; Albrecht–Ducas survey (2021/799).  
BKW/algebraic: BKW JACM 2003; ACFFP DCC 2015 (2012/636); Kirchner–Fouque CRYPTO 2015; GJS CRYPTO 2015; Budroni et al. INDOCRYPT 2020 (2020/1467); Arora–Ge ICALP 2011; ACFFP ACM CCA 2015 (2014/1018); Sun–Tibouchi–Abe ACISP 2020.  
Structure: ELOS CRYPTO 2015 (2015/106); CIV EC 2016 (2016/239); Peikert SCN 2016 (2016/351); CDPR EC 2016 (2015/313); CDW EC 2017 (2016/885); PHS EC 2019 (2019/215); LPSW AC 2019 (2019/1035); MSD CRYPTO 2020 (2019/1142); KEF CRYPTO 2020 [id verify]; Crockett–Peikert (2016/782).  
Failures/oracles: D'Anvers et al. PKC 2019 (2018/1089); DRV EC 2020 (2019/1399); Bindel–Schanck PQCrypto 2020 (2019/1392); D'Anvers–Batsleer PKC 2022 (2021/193); DVV PQCrypto 2019 (2018/1172); Guo–Johansson–Nilsson CRYPTO 2020 (2020/743); Qin et al. AC 2021 (2021/123).  
Implementation: Ravi et al. TCHES 2020 (2019/948); Ueno et al. TCHES 2022 (2021/849); Hamburg et al. TCHES 2021 (2021/956); Primas–Pessl–Mangard CHES 2017 (2017/594); Pessl–Primas LATINCRYPT 2019 (2019/795); Bos et al. TCHES 2021 (2021/483); Heinz et al. (2022/058); Dubrova–Ngo–Gärtner (2022/1713); Backlund et al. [id verify]; Pessl–Prokop TCHES 2021 (2021/064); Xagawa et al. AC 2021 (2021/840); Hermelink et al. INDOCRYPT 2021 (2021/1222); Delvaux TCHES 2022 (2021/1622); Fahr et al. CCS 2022; KyberSlash (kyberslash.cr.yp.to; ePrint 2024/1049 [verify]); clangover (github.com/antoonpurnal/clangover); Chen ePrint 2024/555; SALSA/PICANTE/VERDE (NeurIPS 2022, CCS 2023, NeurIPS 2023).  
Tooling: github.com/malb/lattice-estimator; github.com/lducas/leaky-LWE-Estimator; github.com/fplll/{fplll,fpylll,g6k}; github.com/pq-crystals/{kyber,security-estimates}; github.com/PQClean/PQClean; github.com/open-quantum-safe/liboqs; github.com/cryspen/libcrux; github.com/RustCrypto/KEMs; github.com/usnistgov/ACVP-Server; github.com/C2SP/CCTV; latticechallenge.org.

**Closing caveat.** No statement in this note converts the absence of a known attack into a proof of security. The standardized sets are unbroken by all evidence available to me through early 2025; the live scientific questions are about *cost-model fidelity* (dual-attack heuristics, memory, quantum depth, structured-lattice calibration), not about any demonstrated weakness. All lead-level claims are [pcc:unverified].
