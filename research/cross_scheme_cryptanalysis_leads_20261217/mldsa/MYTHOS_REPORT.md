# ML-DSA (FIPS 204) / Dilithium Lineage — Cryptanalysis Frontier Research Note

**Lane:** module-lattice signatures (ML-DSA-44/65/87; Round-3 Dilithium; FN-DSA only as comparator)
**Assessment date:** 2026-12-17
**Model knowledge cutoff:** approximately early 2025. Nothing after that date is asserted as fact. All bibliographic details are from memory (no browsing, no tools); items I could not pin down precisely are tagged **[verify]**. New assessments and unexecuted predictions are tagged **[pcc:unverified]**.

Labeling convention used throughout:
- **[EST]** established result (peer-reviewed / standard text, widely replicated)
- **[CLAIM]** published claim whose exact numbers or generality need re-checking
- **[EXTRAP]** my extrapolation from established results
- **[NEW]** my proposal
- Absence of a found attack is never treated as a proof of security.

---

## 0. Evidence boundary and what this note does not do

- I separate: classical vs quantum; key recovery vs forgery (EUF/sEUF) vs distinguishing; mathematical vs implementation (power/EM/timing/fault); simulated-leakage vs measured-trace results; Round-3 Dilithium vs the final FIPS 204 ML-DSA.
- "Reduced-round" has no meaning for a lattice signature; the analogous axes are (i) scaled-down ring degree / module rank toys, (ii) attacks assuming extra leakage, (iii) attacks on pre-standard variants.
- Cost accounting: I report signature-oracle queries, trace counts (profiling vs attack device), offline compute, memory, and verification queries separately whenever the source permits; when a source lumps them, I say so.

---

## 1. Construction, parameters, assumptions, generic baselines

### 1.1 Algebraic setting (FIPS 204, all three parameter sets) [EST]

- Ring $R_q = \mathbb{Z}_q[X]/(X^{256}+1)$, $q = 8380417 = 2^{23}-2^{13}+1$, $n=256$, NTT-friendly ($q \equiv 1 \bmod 512$, $\zeta = 1753$), so $R_q \cong \mathbb{F}_q^{256}$ via a full NTT. $d = 13$ (dropped bits of $\mathbf t$).
- Key generation: $\xi \leftarrow \{0,1\}^{256}$; $(\rho,\rho',K) = \mathrm{H}(\xi \,\|\, k \,\|\, \ell)$ (parameter-domain-separated in FIPS 204); $\mathbf A = \mathrm{ExpandA}(\rho) \in R_q^{k\times\ell}$ (uniform, generated directly in NTT domain); $(\mathbf s_1,\mathbf s_2) = \mathrm{ExpandS}(\rho')$ with $\mathbf s_1 \in S_\eta^{\ell}$, $\mathbf s_2 \in S_\eta^{k}$; $\mathbf t = \mathbf A\mathbf s_1 + \mathbf s_2$; $(\mathbf t_1,\mathbf t_0) = \mathrm{Power2Round}(\mathbf t, d)$. $pk = (\rho,\mathbf t_1)$; $sk = (\rho, K, tr, \mathbf s_1, \mathbf s_2, \mathbf t_0)$, $tr = \mathrm{H}(pk, 64)$.
- Signing (Fiat–Shamir with aborts): $\mu = \mathrm{H}(tr \,\|\, M', 64)$; $\rho'' = \mathrm{H}(K \,\|\, rnd \,\|\, \mu, 64)$ with $rnd$ 32 random bytes (hedged, default) or $0^{32}$ (deterministic). Loop over $\kappa$: $\mathbf y = \mathrm{ExpandMask}(\rho'',\kappa)$, coefficients uniform in $[-\gamma_1+1,\gamma_1]$; $\mathbf w = \mathbf A\mathbf y$; $\mathbf w_1 = \mathrm{HighBits}(\mathbf w)$; $\tilde c = \mathrm{H}(\mu \,\|\, \mathrm{w1Encode}(\mathbf w_1), 2\lambda/8)$; $c = \mathrm{SampleInBall}(\tilde c)$ ($\tau$ coefficients in $\{\pm1\}$, rest 0); $\mathbf z = \mathbf y + c\mathbf s_1$; $\mathbf r_0 = \mathrm{LowBits}(\mathbf w - c\mathbf s_2)$. Restart if $\|\mathbf z\|_\infty \ge \gamma_1-\beta$ or $\|\mathbf r_0\|_\infty \ge \gamma_2-\beta$; else compute $c\mathbf t_0$, restart if $\|c\mathbf t_0\|_\infty \ge \gamma_2$; $\mathbf h = \mathrm{MakeHint}(-c\mathbf t_0, \mathbf w - c\mathbf s_2 + c\mathbf t_0)$; restart if popcount$(\mathbf h) > \omega$. Output $\sigma = (\tilde c, \mathbf z, \mathbf h)$.
- Verification: $\mathbf w'_1 = \mathrm{UseHint}(\mathbf h, \mathbf A\mathbf z - c\mathbf t_1 2^d)$; accept iff $\tilde c = \mathrm{H}(\mu \,\|\, \mathrm{w1Encode}(\mathbf w'_1))$, $\|\mathbf z\|_\infty < \gamma_1-\beta$, popcount$(\mathbf h) \le \omega$, and all encodings are canonical (HintBitUnpack returns $\bot$ on unsorted/duplicate/out-of-range indices or non-zero padding).
- Message formatting (FIPS 204): pure ML-DSA uses $M' = 0x00 \,\|\, |ctx| \,\|\, ctx \,\|\, M$ with $|ctx| \le 255$; HashML-DSA uses $M' = 0x01 \,\|\, |ctx| \,\|\, ctx \,\|\, \mathrm{OID}_{PH} \,\|\, PH(M)$, with the requirement that $PH$'s strength be at least that of the parameter set (so SHA-256 is inappropriate for -65/-87 under a collision-resistance reading) [verify exact normative wording].

### 1.2 Standardized parameter sets (FIPS 204 Table 1) [EST; verify exact repetitions]

| | ML-DSA-44 | ML-DSA-65 | ML-DSA-87 |
|---|---|---|---|
| NIST category | 2 | 3 | 5 |
| $(k,\ell)$ | (4,4) | (6,5) | (8,7) |
| $\eta$ | 2 | 4 | 2 |
| $\tau$ (challenge weight) | 39 | 49 | 60 |
| $\lambda$ ($\tilde c$ is $2\lambda$ bits) | 128 (256-bit $\tilde c$) | 192 (384) | 256 (512) |
| $\gamma_1$ | $2^{17}$ | $2^{19}$ | $2^{19}$ |
| $\gamma_2$ | $(q-1)/88 = 95232$ | $(q-1)/32 = 261888$ | $261888$ |
| $\beta = \tau\eta$ | 78 | 196 | 120 |
| $\omega$ (max hints) | 80 | 55 | 75 |
| challenge entropy (bits) | ≈192 | ≈225 | ≈257 |
| expected signing repetitions | ≈4.25 | ≈5.1 | ≈3.85 |
| pk / sk / sig bytes | 1312 / 2560 / 2420 | 1952 / 4032 / 3309 | 2592 / 4896 / 4627 |

Size formulas check: $|pk| = 32 + 320k$; $|\sigma| = \lambda/4 + 32\ell(1+\mathrm{bitlen}(\gamma_1-1)) + \omega + k$; $|sk| = 128 + 32\big((k+\ell)\,\mathrm{bitlen}(2\eta) + 13k\big)$.

### 1.3 Security assumptions and reductions

- **Key indistinguishability / key recovery:** MLWE$_{k,\ell,\eta}$ over $R_q$. Note the public key exposes only $\mathbf t_1$; the pk-only MLWE instance has effective error $\mathbf s_2 - \mathbf t_0$ (magnitude $\le 2^{12}+\eta$), i.e., a rounded ("MLWR-like") instance that is at least as hard as the full-$\mathbf t$ instance. The Dilithium specification deliberately analyzes the full-$\mathbf t$ case because the hint vector $\mathbf h$ leaks information about $\mathbf t_0$ over many signatures; $\mathbf t_0$ is in $sk$ for signing convenience but is **not** credited with security value [EST, Dilithium R3 spec §6; verify wording]. [pcc:unverified]
- **Unforgeability:** EUF-CMA/sEUF-CMA from MLWE + (Self-Target)MSIS in the ROM with the forking lemma (Kiltz–Lyubashevsky–Schaffner, EUROCRYPT 2018, ePrint 2017/916) [EST]; QROM arguments via Don–Fehr–Majenz–Schaffner (CRYPTO 2019, ePrint 2019/190) and Liu–Zhandry (CRYPTO 2019, ePrint 2019/262) for Fiat–Shamir in the QROM; the SelfTargetMSIS assumption is non-standard but has no known attack better than MSIS [EST/CLAIM].
- **Fiat–Shamir-with-aborts proof repair:** Devevey–Fallahpour–Passelègue–Stehlé, "A Detailed Analysis of Fiat–Shamir with Aborts" (CRYPTO 2023, ePrint 2023/245) and Barbosa et al., "Fixing and Mechanizing the Security Proof of Fiat–Shamir with Aborts and Dilithium" (CRYPTO 2023, ePrint 2023/246, EasyCrypt-mechanized) identified gaps in earlier FSwA proofs (simulation of aborted transcripts / runtime distribution) and gave corrected proofs. No parameter change for Dilithium was required [EST].
- **Beyond-unforgeability (BUFF):** Cremers–Düzlü–Fischlin–Janson–Struck (IEEE S&P 2021, ePrint 2020/1525): Dilithium's inclusion of $tr = \mathrm{H}(pk)$ in $\mu$ gives exclusive ownership / message-bound signatures / non-resignability [EST; verify exact set of notions claimed].
- **Generic baselines (what "breaking" must beat):**
  - Category targets: cat 2 ≈ SHA-256 collision ($2^{146}$ classical gates per NIST), cat 3 ≈ AES-192 key search ($2^{207}$), cat 5 ≈ AES-256 ($2^{272}$).
  - Core-SVP from Dilithium R3 spec Table 1 (BKZ block size $b$; classical $2^{0.292b}$, quantum $2^{0.265b}$) [EST; verify digits]: Dilithium2/ML-DSA-44: MLWE $b=423$ → 123 / 112; MSIS $b=423$ → 123 / 112. Dilithium3/-65: MLWE $b=624$ → 182 / 165; MSIS $b=638$ → 186 / 169. Dilithium5/-87: MLWE $b=863$ → 252 / 229; MSIS $b=909$ → 265 / 241. Core-SVP ignores memory ($2^{0.2075b}$ for sieving), polynomial factors, and the ℓ∞ gap; realistic gate-count models give higher numbers.
  - Forgery MSIS bound (sEUF): $\zeta' = \max(2(\gamma_1-\beta), 4\gamma_2+2)$; EUF: $\zeta = \max(\gamma_1-\beta, 2\gamma_2+1+2^{d-1}\tau)$ — for Dilithium2, $\zeta = 350209$ [verify].
  - Hash components: SHAKE256/SHAKE128 (Keccak-f[1600], 24 rounds). Best public Keccak cryptanalysis is far from full rounds (practical collisions up to 5–6 rounds for some SHA-3 variants; preimages ≈4 rounds) [EST; see §2.1].

### 1.4 Round-3 Dilithium → FIPS 204 ML-DSA differences that matter for cryptanalysis [EST unless marked]

| Item | Round-3 Dilithium (2021) | FIPS 204 ML-DSA (Aug 2024) | Cryptanalytic relevance |
|---|---|---|---|
| $\tilde c$ length | 256 bits, all levels | $2\lambda$ = 256/384/512 bits | Removes $2^{128}$-quantum (Grover-type on $\tilde c$) shortfall at cat 3/5 |
| SampleInBall input | 256-bit seed | full $\tilde c$ absorbed by SHAKE256 | Cross-version signatures incompatible |
| Keygen seed expansion | $\mathrm{H}(\xi)$ | $\mathrm{H}(\xi \,\|\, k \,\|\, \ell)$ | Prevents cross-parameter key reuse artifacts |
| Default signing | deterministic ($\rho' = \mathrm{H}(K\|\mu)$); randomized optional | hedged ($\rho'' = \mathrm{H}(K\|rnd\|\mu)$); deterministic optional | Fault/DFA and trace-averaging exposure (see §2.2) |
| Message input | $\mu = \mathrm{H}(tr\|M)$ | $M' = 0x00\|\,|ctx|\,\|ctx\|M$ or HashML-DSA $0x01\|\ldots\|OID\|PH(M)$ | Domain separation; pre-hash strength requirement |
| $tr$ length | 32 bytes [verify] | 64 bytes | Collision margin for key binding |
| Hint canonicality | enforced in reference code [verify] | normative ($\bot$ on malformed) | sEUF / malleability |
| External-μ signing | — | discussed post-standard (IETF LAMPS "ExternalMu-ML-DSA"); NIST position [verify] | Context-boundary risk |

---

## 2. Frontier tables

### 2.1 Mathematical cryptanalysis (pk-only / signature-only, no leakage)

| # | Target & goal | Method | Best known cost / result | C/Q | Source | Status |
|---|---|---|---|---|---|---|
| M1 | ML-DSA-44/65/87 key recovery (MLWE) | Primal uSVP (Bai–Galbraith small-secret embedding) + BKZ with sieving | Core-SVP $b \approx 423/624/863$ → $2^{123}/2^{182}/2^{252}$ classical; $2^{112}/2^{165}/2^{229}$ quantum (0.265 model) | C/Q | Dilithium R3 spec (Ducas, Kiltz, Lepoint, Lyubashevsky, Schwabe, Seiler, Stehlé; TCHES 2018(1), ePrint 2017/633; R3 update 2021, pq-crystals.org) | [EST; verify digits] |
| M2 | Forgery (MSIS / SelfTargetMSIS, ℓ∞ bound $\zeta$) | BKZ, ℓ∞-aware estimate (sublattice projection trick) | $b \approx 423/638/909$ → $2^{123}/2^{186}/2^{265}$ classical | C | same | [EST; verify] |
| M3 | MLWE/MSIS generic estimate refresh | Lattice Estimator (primal/dual/hybrid/BDD/coded-BKZ) | Within a few bits of M1 under same cost model; larger under gate-count models | C/Q | Albrecht–Player–Scott, J. Math. Crypt. 2015, ePrint 2015/046; github.com/malb/lattice-estimator | [EST] |
| M4 | MLWE (Kyber/Dilithium-type) dual attack | FFT-distinguisher dual | Claimed ≈1–4 bit reductions vs primal | C | Guo–Johansson, ASIACRYPT 2021, ePrint 2021/1140 | [CLAIM] |
| M5 | LWE dual attack | Improved dual-sieve (contested) | Claimed ≈5–10 bit reductions for Kyber-class instances | C | MATZOV, "Report on the Security of LWE: Improved Dual Lattice Attack", Zenodo 2022 (doi:10.5281/zenodo.6412487) | [CLAIM, contested] |
| M6 | Dual-attack heuristics | Negative result: independence heuristic fails → claimed costs unreliable | Predictions of M4/M5 regime not trustworthy as stated | C | Ducas–Pulles, CRYPTO 2023, ePrint 2023/302; follow-up ePrint 2023/1850 (score prediction) | [EST] |
| M7 | Dual attacks with proofs | Provable (slower) dual attacks | Rigorous but does not beat primal for ML-DSA | C | Pouly–Shen, EUROCRYPT 2024, ePrint 2023/1508 | [EST] |
| M8 | SVP oracle cost (classical) | BDGL sieving $2^{0.292b}$; G6K; GPU G6K | Records: SVP challenge ~dim 180 (2021) [verify later records] | C | Becker–Ducas–Gama–Laarhoven SODA 2016 (ePrint 2015/1128); Albrecht et al. EUROCRYPT 2019 (ePrint 2019/089); Ducas–Stevens–van Woerden EUROCRYPT 2021 (ePrint 2021/141) | [EST] |
| M9 | SVP oracle cost (quantum) | Quantum random walks $2^{0.257b}$ (asymptotic); depth/qRAM-realistic analyses show much smaller gains | Quantum core-SVP exponent 0.265→0.2570 (CL21) → 0.2563 (BCSS23) asymptotically | Q | Chailloux–Loyer ASIACRYPT 2021 (ePrint 2021/1037); Bonnetain–Chailloux–Schrottenloher–Shen EUROCRYPT 2023; Albrecht–Gheorghiu–Postlethwaite–Schanck ASIACRYPT 2020 (ePrint 2019/1161) | [EST] |
| M10 | Polynomial-time quantum LWE claim | Withdrawn (bug in a step acknowledged by author) | **No effect** on ML-DSA | Q | Y. Chen, ePrint 2024/555 (withdrawn) | [EST: non-result] |
| M11 | Small-secret hybrid (η=2/4) | Dual/hybrid with MITM on small secret | Claimed modest gains for small-secret LWE | C | Espitau–Joux–Kharchenko, INDOCRYPT 2020, ePrint 2020/515 [verify applicability to Dilithium parameters] | [CLAIM] |
| M12 | Module/ring structure | Module-LLL / module reduction reductions; no concrete speedup for rank ≥ 2 | Structure gives at most polynomial factors; no known exploitation | C/Q | Lee–Pellet-Mary–Stehlé–Wallet ASIACRYPT 2019 (ePrint 2019/1035); Mukherjee–Stephens-Davidowitz CRYPTO 2020 (ePrint 2019/1142); Albrecht–Deo ASIACRYPT 2017 (ePrint 2017/612) | [EST] |
| M13 | Fiat–Shamir with aborts security | Proof gaps found and fixed; EasyCrypt mechanization | No attack; bounds loosened slightly; parameters unaffected | C/Q | ePrint 2023/245; ePrint 2023/246 | [EST] |
| M14 | Signature malleability / sEUF | Non-canonical hint or $\mathbf z$ encodings | Prevented by normative decoding checks; pre-standard third-party code may differ | C | FIPS 204 Alg. HintBitUnpack / sigDecode [verify algorithm numbers] | [EST] |
| M15 | Challenge space | SampleInBall is unbiased (byte rejection); $c$ entropy ≥ 192/225/257 bits | Generic $\tilde c$ collision/preimage cost $2^{\lambda}$ (Q) / $2^{2\lambda}$ preimage (C) | C/Q | FIPS 204 §7 | [EST] |
| M16 | Hash core (SHAKE) | Differential/linear/algebraic/cube on Keccak | Practical collisions ≤5–6 rounds (SHA3-224/256, SHAKE128 variants); preimages ≤4 rounds; full 24 rounds untouched | C | Qiao–Song–Liu–Guo EUROCRYPT 2017; Guo et al. J. Cryptology 2020 ("Practical Collision Attacks against Round-Reduced SHA-3"); Huang et al. 2022 (6-round) [verify] | [EST] |
| M17 | $\mathbf t_0$ recovery from hints | Inequality system from hint bits across many signatures | $\mathbf t_0$ practically learnable; no security impact by design | C | Dilithium R3 spec remark [verify specific paper quantifying it] | [EST/CLAIM] |

**Reading M1–M9 together:** every parameter set's best mathematical attack is a *generic* lattice attack. Nothing exploits the $X^{256}+1$ / NTT structure, the challenge distribution, or the hint mechanism beyond what the proofs anticipate. Differential/linear/integral/cube techniques apply only to the SHAKE component and are irrelevant at 24 rounds.

### 2.2 Implementation attacks (side-channel, fault, timing)

Columns: *Sim/Meas* = simulated-leakage vs measured traces; *Det/Hedged* = whether the attack needs deterministic signing.

| # | Target intermediate | Technique | Reported cost (signatures / traces / offline) | Sim/Meas; platform | Det/Hedged | Source | Status |
|---|---|---|---|---|---|---|---|
| S1 | $\mathbf y$ reuse via fault (DFA) | Fault any intermediate between $\mathbf y$ derivation and $c$ (deterministic mode) → two signatures, same $\mathbf y$, different $c$; $\mathbf s_1 = (c-c')^{-1}(\mathbf z - \mathbf z')$ (NTT-slot linear algebra, small-norm fallback) | 1 correct + 1 faulty signature; offline negligible | Simulated fault campaigns; x86/ARM [verify] | Det required (or RNG failure) | Bruinderink–Pessl, TCHES 2018(3), ePrint 2018/355 | [EST] |
| S2 | same as S1 on pqm4 | Skip-addition / instruction-skip fault on Cortex-M4 | 2 signatures | Measured (EM/clock glitch on STM32F4) [verify] | Det required | Ravi–Jhanwar–Howe–Chattopadhyay–Bhasin, AsiaCCS 2019, ePrint 2019/769 | [EST] |
| S3 | $\mathbf y$ sampling loop | Loop-abort fault → $\mathbf y$ with few nonzero coeffs → $\mathbf z \approx c\mathbf s_1$ → linear algebra / lattice | few–tens of faulted signatures | Model-level; applies to Dilithium-class FS schemes | Either | Espitau–Fouque–Gérard–Tibouchi, SAC 2016, ePrint 2016/449 | [EST] |
| S4 | $\mathbf y$ partially zeroed, countermeasures present | ILP over small-coefficient unknowns defeats "check some coefficients" countermeasures | tens–hundreds of faulted signatures; ILP minutes–hours [verify] | Simulated + measured [verify] | Either | Ulitzsch–Marzougui–Bagia–Tibouchi–Seifert, "Loop Aborts Strike Back", TCHES 2023(4) [ePrint ID verify] | [CLAIM] |
| S5 | stored $\mathbf s_1$ bits (DRAM) | Rowhammer bit-flips → faulty signatures (fail verification) → "signature correction" by guessing flip → $\mathbf s_1$ coefficient info → remainder by lattice | $O(10^3)$ faulty signatures [verify]; hours Rowhammer; verification queries $\approx$ #guesses×#faulty | Measured (x86 DRAM) | Either (needs faulty outputs) | Islam–Mus–Singh–Gokhale?–Sunar, "Signature Correction Attack on Dilithium Signature Scheme", EuroS&P 2022 [authors/ePrint verify] | [EST] |
| S6 | intermediates in randomized signing | Correction faults generalized to hedged/randomized Dilithium | $O(10^3$–$10^4)$ faulted signatures [verify]; practical EM/glitch demo [verify] | Measured [verify] | Hedged OK | Krahmer–Pessl–Land–Güneysu, "Correction Fault Attacks on Randomized CRYSTALS-Dilithium", TCHES 2024(3), ePrint 2024/138 [verify] | [CLAIM] |
| S7 | NTT twiddle constants | Fault twiddles → structured wrong outputs → key info | tens of faults | Measured on Cortex-M4 [verify] | Either | Ravi–Yang–Bhasin–Zhang–Chattopadhyay, "Fiddling the Twiddle Constants", TCHES 2023 [verify] | [CLAIM] |
| P1 | $\mathbf y$ bit-fiddling (mask unpack / $\mathbf z$ pipeline) | Profiled single-bit leak on $\mathbf y$ coefficients (e.g., zero-coefficient / sign detection) → filtered exact equations $(c\mathbf s_1)_i = z_i$ → least squares/ILP | $O(10^5$–$10^6)$ signatures with one trace each [verify exact]; profiling traces on clone | Measured on Cortex-M4 (ChipWhisperer) + simulation [verify] | Hedged OK | Marzougui–Ulitzsch–Tibouchi–Seifert, SAC 2022, ePrint 2022/106 | [EST; numbers verify] |
| P2 | intermediate in $\mathbf w$ / decomposition pipeline | Template attack → partial secret info → linear algebra | $O(10^5)$ traces [verify] | Measured, Cortex-M4 [verify] | Hedged OK | Berzati–Viera–Chartouny–Madec–Vergnaud–Vigilant, TCHES 2023(4), ePrint 2023/050 | [CLAIM; target intermediate verify] |
| P3 | $\hat c \cdot \hat{\mathbf s}_1$ pointwise multiplication | Non-profiled CPA on NTT-domain multiplication | $O(10^3$–$10^4)$ traces [verify] | Measured [verify] | Hedged OK | Chen–Karabulut–Aysu–Ma–Jing, ICCD 2021 | [CLAIM] |
| P4 | $c\mathbf s_2$ multiplication → $\mathbf s_2$ → $\mathbf s_1$ via $\mathbf A\mathbf s_1 = \mathbf t - \mathbf s_2$ | CPA; shows $\mathbf s_2$ (with $\mathbf t_0$) suffices for forgery | simulated [verify] | Sim | Hedged OK | Ravi et al., ePrint 2018/821 | [CLAIM] |
| P5 | small-norm polynomial multiplication (schoolbook/NTT) | SASCA / belief propagation on $c\mathbf s_1$, incl. masked settings | single-trace to few-trace regimes claimed [verify] | Measured [verify] | Hedged OK | Bronchain–Azouaoui–ElGhamrawy?–Renes–Schneider, TCHES 2024 [verify authors/ID] | [CLAIM] |
| P6 | $\mathbf s_1,\mathbf s_2$ sampling (ExpandS) at keygen | Single-trace on ω-small polynomial sampling | 1 keygen trace | Measured, Cortex-M4 | n/a | Karabulut–Alkim–Aysu, HOST 2021 | [EST] |
| P7 | FPGA signing datapath | Correlation/template on hardware Dilithium; protection evaluation | thousands of traces [verify] | Measured FPGA | Hedged OK | Steffen–Land–Kogelheide–Güneysu, PQCrypto 2023, ePrint 2022/1410 | [CLAIM] |
| P8 | partial NTT coefficients of $\mathbf s_1$ | SCA on NTT + lattice completion ("hints") | fraction of slots + BKZ | Measured/sim [verify] | Hedged OK | Qiao et al., "When NTT meets SIS", ePrint 2023/1866 [verify] | [CLAIM] |
| P9 | masked implementations | Sensitivity analysis: which intermediates need which masking order; cost of masking | n/a | n/a | n/a | Azouaoui et al., TCHES 2023(4), ePrint 2022/1406; Coron–Gérard–Trannoy–Zeitoun TCHES 2023(4), ePrint 2023/896; Migliore–Gérard–Tibouchi–Fouque ACNS 2019, ePrint 2019/394 | [EST] |
| T1 | rejection loop timing | Number of iterations is public; **acceptance of the $\mathbf z$-check is independent of $\mathbf s_1$** (see §3.3); $\mathbf r_0$-check independent of $\mathbf s_2$ under uniform-$\mathbf w$ heuristic; only $\mathbf t_0$-dependent checks leak, and $\mathbf t_0$ is not credited | no key leakage known | n/a | Either | Dilithium design rationale (R3 spec §3–4) | [EST] |
| T2 | compiler-introduced variable time | Generic risk (division/compare lowering) in decompose/norm checks | none reported for ML-DSA reference [verify] | n/a | Either | — | [EXTRAP] |
| L1 | Leakage-to-lattice integration | DDGR "LWE with side information" (perfect/modular/approximate hints) | framework + estimator; code public | n/a | n/a | Dachman-Soled–Ducas–Gong–Rossi, CRYPTO 2020, ePrint 2020/292; github.com/lducas/leaky-LWE-Estimator | [EST] |
| L2 | Many hints | "Too Many Hints — When LLL Breaks LWE": with enough perfect hints, LLL (not BKZ) suffices; Kyber/Dilithium-type dims | thresholds reported per scheme [verify numbers] | n/a | n/a | May–Nowakowski, ASIACRYPT 2023, ePrint 2023/777 | [EST; numbers verify] |
| L3 | BDD with predicate | Sieve + predicate for HNP-like problems beyond the "lattice barrier" | applicable to inequality-type hints | n/a | n/a | Albrecht–Heninger, EUROCRYPT 2021, ePrint 2020/1540 | [EST] |

**Comparator (FN-DSA/Falcon), only where it clarifies the frontier:** Falcon's dominant implementation risks are Gaussian sampling and floating-point FFT leakage (Guerreau–Martinelli–Ricosset–Rossi, "The Hidden Parallelepiped Is Back Again", TCHES 2022; Zhang–Lin–Yu–Wang, "Improved Power Analysis Attacks on Falcon", EUROCRYPT 2023, ePrint 2023/224; Karabulut–Aysu "FALCON Down", DAC 2021). ML-DSA has neither Gaussians nor floats; its leakage surface is integer arithmetic on small-norm secrets and uniform-box masks. Consequently, "lattice signature SCA" results on Falcon/BLISS (e.g., Bruinderink–Hülsing–Lange–Yarom CHES 2016; Espitau et al. CCS 2017) do **not** transfer to ML-DSA; the transferable lesson is "partial nonce knowledge + lattice/ILP" (§5, L3/L4/L7). [pcc:unverified]

### 2.3 Protocol / misuse / validation

| # | Issue | Consequence | Source / status |
|---|---|---|---|
| V1 | Same $\mathbf y$ (row-wise or full) with different $c$ across two signatures (RNG/hedging bug, counter $\kappa$ misuse, fault) | Row $j$ recovery: $(c-c')\mathbf s_{1,j} = \mathbf z_j - \mathbf z'_j$; full $\mathbf s_1$ with all rows; 2 signatures | Folklore from S1 [EST] |
| V2 | Deterministic mode + repeated same-message signing | Identical computation → trace averaging defeats noise; DFA S1/S2 | FIPS 204 cautionary text [EST] |
| V3 | HashML-DSA with weak $PH$ or missing OID/ctx separation | Collision on $PH$ → forgery across messages; cross-mode confusion if 0x00/0x01 prefix mishandled | FIPS 204 §5.4 [EST] |
| V4 | External-μ signing | Signer trusts caller-computed $\mu$; loses $tr$-binding guarantees if caller is malicious | IETF LAMPS discussion [verify] |
| V5 | Expanded-sk tampering ($\mathbf t_0$ or $\mathbf s_2$ inconsistent with $\mathbf s_1$, $\mathbf t_1$) | Fault-like behavior without physical faults; signer outputs failing signatures | [EXTRAP; new, see L1] |
| V6 | Non-canonical signature acceptance in third-party verifiers | sEUF violation; consensus/transaction-ID malleability in ledgers | FIPS 204 normative checks [EST]; third-party status [verify] |

---

## 3. Consensus, disagreements, and misleading comparisons

### 3.1 What is actually broken (through cutoff)

- **Mathematically:** nothing. No parameter set of ML-DSA (or Round-3 Dilithium) has a known classical or quantum attack below its generic lattice baseline; no structural (NTT/ring/module) shortcut; no challenge-sampling weakness; FSwA proofs were repaired, not refuted. [EST] [pcc:unverified]
- **With physical access / leakage:** the unprotected reference implementation (and pqm4-class ports) is broken under: (a) deterministic-mode faults (2 signatures); (b) loop-abort/zeroing faults; (c) profiled or non-profiled power/EM on $\mathbf y$ unpacking, $c\mathbf s_1$ / $c\mathbf s_2$ multiplication, NTT; (d) Rowhammer/correction faults even in hedged mode. These are implementation results on *specific unprotected targets*, several with simulated leakage components. [EST/CLAIM as tabled]
- **Masked/hardened implementations:** partial results (P5, P7, P9); no consensus on a safe masking order; first-order masked targets have been attacked with deep-learning/SASCA in related schemes (Kyber) and claims for Dilithium exist [verify].

### 3.2 Disagreements

1. **Dual vs primal and the MATZOV regime (M4–M7).** Core disagreement: whether dual-sieve attacks reduce Kyber/Dilithium security by 5–10 bits. Ducas–Pulles showed the independence heuristic fails; subsequent provable dual attacks are slower. Current practice: treat primal core-SVP as the baseline and refined dual claims as unverified. [pcc:unverified]
2. **Cost metric.** Core-SVP ($2^{0.292b}$) vs gate-count vs RAM-aware vs depth-limited quantum. ML-DSA-44's 123-bit core-SVP vs category 2 (≈$2^{146}$ gates) is only consistent under gate-count/memory-inclusive models. Comparing $2^{123}$ "core-SVP" to AES-128's $2^{143}$ gates is a category error.
3. **Quantum speedup realism.** Asymptotic sieve exponents (0.257) vs AGPS-style realistic depth accounting (minimal gains). Both are "established" in their models; they are not comparable.
4. **Does hedging fix faults?** It removes DFA S1/S2 (needs identical $\mathbf y$) and trace averaging, but correction-type faults (S5/S6) and loop aborts (S3/S4) survive. "Hedged ⇒ fault-resistant" is false.
5. **Trace counts.** Papers report "signatures", "attack traces", "profiling traces", and "faulted signatures" inconsistently; a 1-trace attack with $10^5$ profiling traces on an identical clone is not comparable to a non-profiled $10^4$-trace attack.

### 3.3 Commonly repeated but misleading comparisons

- **"Rejection sampling leaks like BLISS."** False for the $\mathbf z$-check. For coefficient $i$ with $v_i = (c\mathbf s_1)_i$, $|v_i| \le \beta$, acceptance requires $y_i \in [-(\gamma_1-\beta)+1-v_i,\ \gamma_1-\beta-1-v_i]$, an interval of length $2(\gamma_1-\beta)-1$ entirely inside $[-\gamma_1+1,\gamma_1]$ for every admissible $v_i$. Hence the per-iteration rejection event (and the index of a failing coefficient) has a distribution independent of $\mathbf s_1$. The $\mathbf r_0$-check is independent of $\mathbf s_2$ under the (heuristic) uniformity of $\mathbf A\mathbf y \bmod q$. Only the $\|c\mathbf t_0\|_\infty$ and hint-count checks depend on $\mathbf t_0$. Timing of the loop count is therefore not a key-leak channel by itself; it **becomes** one only when combined with leakage on $\mathbf y$ from rejected iterations (an attacker who learns rejected $\mathbf z$'s gains extra equations).
- **"Recovering $\mathbf s_1$ is only partial key recovery."** False: $\mathbf s_1$ plus $pk$ suffices to forge (hints are computable from the attacker's own $\mathbf y$ and public $\mathbf A\mathbf z - c\mathbf t_1 2^d$, retrying when hint count exceeds $\omega$). Likewise $\mathbf u := \mathbf s_2 - \mathbf t_0$ suffices, since $\mathbf A\mathbf s_1 = \mathbf t_1 2^d - \mathbf u \pmod q$ is solvable slot-wise in the NTT domain (see L7). [EST for $\mathbf s_1$; EXTRAP for $\mathbf u$]
- **"Round-3 Dilithium attack ⇒ ML-DSA attack."** Mostly true for arithmetic-level SCA/fault (same arithmetic), **not** for anything involving $\tilde c$ length, deterministic default, message formatting, or canonical decoding.
- **"Nonce bias is exploitable like ECDSA HNP."** Not in the same way. In ECDSA the unknown nonce is as large as the modulus and the secret contribution is full-size; in ML-DSA the mask $\mathbf y$ (up to $2^{17}$–$2^{19}$) dwarfs the secret contribution ($\|c\mathbf s_1\|_\infty \le \beta \le 196$) over the integers (no wrap). Statistical averaging of a 1-bit $\mathbf y$ bias needs $\sim 10^8$–$10^9$ signatures by a Fisher-information estimate, but *hard box constraints* (coefficients where $|z_i| > B - \beta$) give ILP/CP-exploitable inequalities at $\sim 10^3$–$10^4$ signatures [pcc:unverified; see L4].
- **"Quantum attacks are closing in."** M10 was withdrawn; the quantum frontier is sieving exponents and Grover on hashes.
- **"Falcon's SCA fragility implies ML-DSA fragility."** Different leakage surfaces (§2.2 comparator).

### 3.4 Open questions (not failures ⇒ not proofs)

- Tight QROM security of ML-DSA at *actual* parameters (SelfTargetMSIS; non-tightness of forking).
- Concrete, memory-aware cost of the best attack on ML-DSA-44 under NIST's gate model after the dual-attack corrections.
- A quantitative, certified leakage threshold (bits/coefficient or MI) below which key recovery is infeasible for a given signature budget (L3).
- Exhaustive single-fault classification of hedged ML-DSA with verify-after-sign (L5).
- Whether module structure gives any measurable (even $2^2$) gain in practical BKZ/sieving on $R_q^{k\times\ell}$ instances (L2).
- Formal verification status of production Rust ML-DSA implementations (functional correctness + constant-time) [verify post-cutoff].

---

## 4. Tooling and reproducible artifacts; gaps

**Implementations / KATs**
- Reference C: github.com/pq-crystals/dilithium (branch `standard` = FIPS 204; `master` historically Round 3) with NIST-DRBG KATs [verify branch names]. pqm4 (Cortex-M4). PQClean. liboqs.
- NIST ACVP: github.com/usnistgov/ACVP-Server gen-val JSON for ML-DSA keyGen / sigGen / sigVer (deterministic and non-deterministic; "externalMu" and "rnd" fields [verify]). CAVP-validated module list.
- Rust: `ml-dsa` (RustCrypto/signatures), `libcrux-ml-dsa` (Cryspen; hax-extracted verification artifacts for panic-freedom and partial functional properties [verify scope]), `fips204` (integritychain, no_std), `pqcrypto-mldsa` (PQClean FFI), `aws-lc-rs` (AWS-LC). Production libraries with ML-DSA: OpenSSL 3.5 (2025) [verify], BoringSSL, Go stdlib/`crypto/mldsa`? [verify], Bouncy Castle, wolfSSL.
- Formal: EasyCrypt proof of Dilithium's FSwA (ePrint 2023/246); Jasmin/EasyCrypt high-assurance ML-DSA efforts [verify 2024–2026 status]; `mldsa-native` (pq-code-package) [verify existence/status].

**Lattice**
- fpylll / G6K (CPU), G6K-GPU; lattice-estimator (SageMath); leaky-LWE-Estimator (DDGR); May–Nowakowski hint-LLL code [verify repo].

**Leakage / fault**
- Measurement: ChipWhisperer-Lite/Husky (Cortex-M4 STM32F3/F4 targets), Riscure; EM probes.
- Simulation: ELMO (Cortex-M0 power model), Rainbow/MAPS-class emulators, Unicorn-based instruction tracing (Rust bindings `unicorn-engine`); PROLEAD (probing-security verification); SCALib (SASCA, MI/TVLA statistics).
- Fault: ChipWhisperer glitching, FiSim-class simulators, QEMU/Unicorn instruction-skip injection.

**Solvers (Rust-first)**
- SAT/MaxSAT: `rustsat` ecosystem (CaDiCaL/Kissat/Minisat bindings, PB/cardinality encodings), `scuttle` (MaxSAT); CP: OR-Tools CP-SAT via FFI (`cp_sat` crate [verify]); MIP: `highs` / `good_lp`; SMT: `z3` crate (bitvector + LIA), cvc5/Bitwuzla via FFI.

**Gaps between reference implementations and real attack evaluations**
1. KATs exercise deterministic signing only; hedged paths, ctx boundaries, HashML-DSA OIDs, malformed-signature rejection, and expanded-sk consistency are weakly covered by public KATs. [EST/EXTRAP]
2. Published SCA results target reference/pqm4 code compiled with specific flags; register allocation and SHAKE bit-unpacking differ across Rust crates (bitsliced vs byte-wise), so leakage-point findings do not transfer without re-profiling. [EXTRAP]
3. No public harness charges trace acquisition, profiling-device access, signature-oracle queries, verification queries, and offline compute separately; costs in the literature are not comparable (§3.2.5).
4. No module-aware calibration dataset: estimator predictions for $R_q^{k\times\ell}$ instances with Dilithium's exact $q$, $\eta$, $\tau$ have not been validated against measured BKZ/G6K runs on scaled rings in a public artifact [verify post-cutoff].
5. Fault literature reports individual fault locations; there is no exhaustive single-fault map of FIPS 204 signing with countermeasure toggles.

---

## 5. Research leads

All hypotheses, cost figures, and gates below are **[pcc:unverified]** unless they restate an established result. Rust-first; crates named are the intended backbone (`mldsa-lab/*` is the working name for the suite).

### L1 — Exact KAT/ACVP replay and adversarial conformance differential harness

- **Mechanism / stage replaced:** replaces ad-hoc "we pass the KATs" with a bit-exact, multi-implementation replay (reference C via FFI, `ml-dsa`, `libcrux-ml-dsa`, `fips204`, `aws-lc-rs`) over (i) ACVP keyGen/sigGen/sigVer vectors (deterministic and fixed-`rnd` hedged), (ii) a generated adversarial corpus: non-canonical hints (unsorted, duplicate, index ≥256, non-zero padding), $\mathbf z$ coefficients at $\pm(\gamma_1-\beta)$ boundaries, popcount$(\mathbf h) = \omega, \omega+1$, ctx lengths 0/255/256, HashML-DSA OID/PH mismatches, 0x00/0x01 prefix confusion, cross-parameter keys ($k,\ell$ domain separation), expanded-sk tampering ($\mathbf t_0$, $\mathbf s_2$ inconsistent).
- **Novelty boundary:** ACVP covers well-formed cases; Wycheproof-style adversarial vectors for ML-DSA exist partially [verify post-cutoff]; the expanded-sk consistency check and cross-mode confusion corpus are new.
- **Hypothesis:** at least one divergence exists among ≥4 implementations on the adversarial corpus (most likely in hint canonicality or ctx/pre-hash handling); zero divergences on ACVP.
- **Cost model:** setup: corpus generator 2 person-days; FFI glue 1 day. Online: ~$10^5$ vectors × ≤5 implementations × ≈0.3 ms (sign/verify on x86) ≈ 2 CPU-minutes. Memory negligible. Verification queries counted explicitly (≈$5\times10^5$).
- **Smallest discriminating experiment:** 1,000 malformed-hint signatures per parameter set against all implementations; record accept/reject matrix.
- **Baseline & controls:** baseline = reference C `standard` branch. Positive control: valid ACVP vectors (all must accept). Negative control: single flipped bit in $\tilde c$ (all must reject).
- **Support gate:** 100% ACVP agreement; divergence matrix reproduced on two OS/CPU targets; each divergence mapped to a FIPS 204 algorithm line.
- **Kill criterion:** none (certification artifact); de-prioritize if no divergence after corpus ≥$10^5$ and three library versions.
- **Resource limit:** 1 engineer-week; no hardware.
- **Certificate:** JSON ledger (input hash, implementation commit, output, decision) signed; deterministic regeneration from seed.
- **Proof obligations:** (a) sigDecode is injective on canonical encodings and rejects all non-canonical ones (bounded exhaustive over hint encodings of length $\omega+k$ via SMT bitvector model, or Lean); (b) Decompose/MakeHint/UseHint corner lemma $\mathrm{UseHint}(\mathrm{MakeHint}(z,r), r) = \mathrm{HighBits}(r+z)$ for $\|z\|_\infty \le \gamma_2$, checked exhaustively over $2^{23}$ residues (brute force, seconds) and stated as a Lean lemma.

### L2 — Module-aware lattice baseline calibration on scaled ML-DSA rings

- **Mechanism / stage replaced:** replaces "estimator says $2^{123}$" with a measured calibration curve: instances with Dilithium's exact $q$, $\eta$, $(k,\ell)$, and $d$-rounding, but ring degree $n' \in \{16, 32, 64\}$ ($X^{n'}+1$, $q \equiv 1 \bmod 2n'$ holds), giving lattice dimensions $n'(k+\ell)+1$ from 129 to 769. Run primal uSVP via BKZ-β in fpylll/G6K; measure success rate vs β; compare with lattice-estimator predictions (GSA/ZGSA and the "2016 estimate"); additionally run the same instances with ring-automorphism-augmented bases (rotations of found short vectors) to test whether module structure accelerates reduction.
- **Novelty boundary:** estimator calibration exists for generic LWE (e.g., Albrecht et al. 2017 "Revisiting the Expected Cost of Solving uSVP"); scaled-Dilithium calibration with $\mathbf t_1$-only (rounded) vs full-$\mathbf t$ instances and automorphism augmentation is not public as a reproducible artifact [verify post-cutoff].
- **Hypothesis:** (H2a) measured BKZ-β success for full-$\mathbf t$ instances matches the "2016 estimate" within ±3 in β across $n'$; (H2b) rounded ($\mathbf t_1$-only) instances need ≥ +15 in β at $n'=64$ [pcc:unverified]; (H2c) automorphism augmentation changes required β by ≤2 (i.e., no exploitable module structure at this scale).
- **Cost model:** setup: instance generator (Rust, `mldsa-lab/lattice-gen`) 2 days; fpylll/G6K driver (Python, unavoidable) 2 days. Online: ~200 instances × $n'\in\{16,32,64\}$ × β-sweep; dim ≤ 769 with β ≤ 90: ≈ $10^2$–$10^3$ core-hours total; RAM ≤ 64 GB (sieving at β=90).
- **Smallest discriminating experiment:** $n'=32$, $(k,\ell)=(4,4)$, 50 instances, β ∈ {40..70}: success curve vs estimator.
- **Baseline & controls:** baseline = lattice-estimator primal prediction. Positive control: unstructured LWE of same dimension/error (must match prior calibrations). Negative control: random lattice with no planted short vector (BKZ must not "succeed").
- **Support gate:** fitted β offset reported with 95% CI; if |offset| ≤ 3, estimator is certified for module instances at this scale.
- **Kill criterion:** if H2c fails (automorphism augmentation lowers β by ≥5 consistently), escalate to a structural-attack lane rather than kill; if compute exceeds $2\times10^3$ core-hours before completing $n'=64$, stop at $n'=32$.
- **Resource limit:** $2\times10^3$ core-hours; 1 month.
- **Certificate:** per-instance seed, basis hash, β, reduction log, recovered vector; replay script.
- **Proof obligations:** statement that the scaled instance family preserves the MLWE error/secret distributions and rounding exactly (trivial lemma); explicit note that extrapolation in $n'$ is heuristic.

### L3 — Leakage-threshold certification curves (per-intermediate information → signatures-to-break)

- **Mechanism / stage replaced:** replaces binary TVLA pass/fail with a quantitative certificate: for each sensitive intermediate $I \in \{\mathbf y\text{ unpack}, c\mathbf s_1, c\mathbf s_2, \mathrm{NTT}(\mathbf y), \mathbf w\ \text{(pre-}\mathbf w_1), \mathbf r_0, c\mathbf t_0, \rho''\}$ and a leakage model (exact value with prob $p$; sign bit; zero-detection; Hamming weight + Gaussian noise σ), compute $N_{\text{sig}}(\text{model})$ = signatures needed for key recovery using the strongest solver chain: exact equations → linear algebra; many perfect hints → May–Nowakowski LLL; modular/approximate hints → DDGR; inequality hints → L4 solvers. Produce curves per parameter set, then measure actual MI per coefficient on a target (Cortex-M4, reference and a Rust port) with SCALib-style estimators, and read off $N_{\text{sig}}$.
- **Novelty boundary:** Azouaoui et al. 2023 give qualitative sensitivity; DDGR and May–Nowakowski give solver thresholds; no published end-to-end "MI → $N_{\text{sig}}$" certificate for ML-DSA [verify post-cutoff].
- **Hypothesis:** (H3a) for ML-DSA-44, exact knowledge of ≈$1024+\delta$ ($\delta \approx 40$) $\mathbf y$ coefficients from zero-detection suffices via integer linear solve; with $P(y_i=0) = 2^{-18}$ and 1024 coefficients/signature, $N_{\text{sig}} \approx 2^{18}$–$2^{19}$ at perfect detection [pcc:unverified, consistent in order with P1]; (H3b) with detection false-positive rate $f$, the solver must switch to L4 at $f \gtrsim 10^{-3}$; (H3c) for HW+Gaussian leakage on $\mathbf y$ unpack with SNR ≤ 0.01 per coefficient, $N_{\text{sig}} > 2^{40}$ for all sets [pcc:unverified].
- **Cost model:** setup: simulator (Rust, `mldsa-lab/leaksim`) 1 week; solver chain (Rust + fpylll bridge) 1 week; measurement rig 1 week + hardware (~$1k). Online per curve point: $N_{\text{sig}}$ simulated signings (ML-DSA-44 ≈ 1 ms each in Rust: $2^{19}$ ≈ 9 min) + solver (LLL dim ≈1024: minutes–hours). Measured phase: traces charged separately: $T_{\text{acq}} \approx 5$–$20$ ms/trace on ChipWhisperer → $2^{19}$ traces ≈ 1–3 days; profiling traces on clone charged as a separate line (≈$10^5$).
- **Smallest discriminating experiment:** simulated zero-detection with $f \in \{0, 10^{-4}, 10^{-3}, 10^{-2}\}$ on ML-DSA-44; report success vs $N_{\text{sig}}$.
- **Baseline & controls:** baseline = P1's reported counts [verify] reproduced in simulation. Positive control: perfect leakage of all $\mathbf y$ (1 signature ⇒ $\mathbf s_1$). Negative control: leakage of public values only ($c$, $\mathbf z$) ⇒ no recovery at any $N_{\text{sig}}$.
- **Support gate:** curves for 3 parameter sets × 4 models with CIs; measured MI on one target placed on the curve; certificate statement "≥ $N^*$ signatures required at measured SNR".
- **Kill criterion:** if solver chain cannot reach ≥90% success at $N_{\text{sig}} = 2\times$ information-theoretic bound in the perfect-detection case, the chain is inadequate — fix before producing certificates.
- **Resource limit:** 2 engineer-months; $10^3$ core-hours; ~$2k hardware.
- **Certificate:** seeds, leakage model parameters, solver logs, recovered key hash matching $pk$ (verification query count recorded).
- **Proof obligations:** Fano-type lower bound $N_{\text{sig}} \ge H(\mathbf s_1)/(256\ell \cdot I_{\text{coef}})$ with $H(\mathbf s_1) = 256\ell\log_2(2\eta+1)$, stated and proved for the memoryless per-coefficient model; explicit caveat that it is a lower bound, not an attack cost.

### L4 — CP-SAT / MaxSAT / ILP hybrid for inequality- and noise-type hints (the solver lead)

- **Mechanism / stage replaced:** replaces least-squares and DDGR (which handle equalities/Gaussian hints well but inequalities and inconsistent hints poorly) with constraint solving over the exact integer structure $\mathbf z = \mathbf y + c\mathbf s_1$ (no modular wrap).
  - Variables: $\mathbf s_1 \in [-\eta,\eta]^{256\ell}$ (1024 vars for -44, 1280 for -65, 1792 for -87).
  - Per leaked coefficient $i$ of signature $m$: $y^{(m)}_i = z^{(m)}_i - \sum_j \epsilon_{ij} s_{1,j}$ where the row of the negacyclic matrix of $c^{(m)}$ has exactly $\tau$ nonzero entries $\epsilon_{ij} \in \{\pm1\}$. Hint types: equality ($y_i = 0$), sign ($y_i \ge 0$), range ($|y_i| \le B$, e.g., biased ExpandMask, skipped $\mathbf z$-check giving $|z_i| \ge \gamma_1-\beta$ ⇒ bound on $(c\mathbf s_1)_i$), noisy ($y_i \in S$ with confidence $p$).
  - **Encodings and sizes:** CP-SAT: native linear constraints; per hint one linear row with $\tau$ ±1 terms over integer vars of domain size 5 (η=2) or 9 (η=4): $N_{\text{hints}}$ rows × $\tau$ nonzeros (e.g., 3,000 rows × 39 ≈ $1.2\times10^5$ nonzeros). Pure CNF: order-encoding of each $s_{1,j}$ (4 bits for η=2) + totalizer/adder for a $\tau$-term sum in $[-\beta,\beta]$: ≈ $O(\tau\log\beta)$ ≈ 300–500 clauses/hint and ~100 aux vars/hint → $10^6$ clauses at 3,000 hints: feasible but propagation-weak. PB: native pseudo-Boolean rows (RoundingSat-style cutting planes). MaxSAT: hard = structural, soft = noisy hints weighted $\lceil\log(p/(1-p))\rceil$; RC2/OLL core-guided (via `rustsat` + `scuttle`). MIP: HiGHS/SCIP LP relaxation is weak for ±1 rows with small domains; branch-and-bound benefits when hints are many.
  - **Solver-specific advantages:** CP-SAT combines CDCL with LP relaxation and linear propagators — best fit for mixed equality/inequality with small domains; MaxSAT core-guided solvers are the only principled tool when a known fraction of hints is wrong (P1/P2 misclassification); SMT (LIA, cvc5/Z3) is dominated except for proof-producing UNSAT certificates (useful for L5 impossibility claims).
- **Novelty boundary:** ILP on loop-abort residuals (S4, Ulitzsch et al. 2023) and least-squares on zero-hints (P1) exist; MaxSAT with likelihood-weighted noisy hints and inequality hints from biased masks / skipped checks for ML-DSA is new [verify post-cutoff].
- **Hypothesis:** (H4a) for 1-bit-biased ExpandMask ($|y_i| \le 2^{16}$ instead of $2^{17}$), CP-SAT recovers ML-DSA-44 $\mathbf s_1$ from $\le 2\times10^4$ signatures in ≤ 10 core-hours, where lattice/least-squares needs $>10^7$ [pcc:unverified]; (H4b) with 20% misclassified zero-hints and $2\times$ the clean hint count, MaxSAT recovers the key while plain LLL-with-hints fails; (H4c) CP-SAT beats CNF-only CDCL by ≥10× wall-clock.
- **Cost model:** setup: encoders (Rust, `mldsa-lab/solve`) 1 week; solver FFI 3 days. Online: instance generation $2\times10^4$ signatures ≈ 20 s; solving: CP-SAT 8 threads, budget 10 core-hours per instance; MaxSAT 24 core-hours; memory ≤ 16 GB. Verification: one key check per candidate (≤ 10 per run).
- **Smallest discriminating experiment:** toy $n'=64$, $(k,\ell)=(4,4)$ with 1-bit bias: compare CP-SAT vs HiGHS vs CNF-CDCL (CaDiCaL) vs LLL-with-hints on 20 instances; then one full ML-DSA-44 instance.
- **Baseline & controls:** baseline = ILP as in S4 (HiGHS). Positive control: exact zero-hints ≥1100 (linear solve succeeds; all solvers must also). Negative control: unbiased mask with no hints (all solvers must time out / return multiple solutions).
- **Support gate:** full ML-DSA-44 recovery under H4a within budget on ≥8/10 instances; H4c ratio measured.
- **Kill criterion:** if HiGHS matches CP-SAT within 2× and MaxSAT fails at 10% noise on toys, abandon the SAT/MaxSAT branch and keep ILP only.
- **Resource limit:** 300 core-hours; 3 weeks.
- **Certificate:** instance seeds, solver versions, encodings' hash, UNSAT cores/solution checked by independent Rust verifier (recomputes $\mathbf z - c\mathbf s_1$ and $pk$ consistency).
- **Proof obligations:** encoding soundness/completeness (bijection between model solutions and secrets consistent with hints); correctness of the "informative coefficient" criterion $|z_i| > B-\beta$ ⇒ $(c\mathbf s_1)_i \in [z_i - B, z_i + B] \cap [-\beta,\beta]$.

### L5 — Exhaustive single-fault propagation map of FIPS 204 signing with countermeasure toggles

- **Mechanism / stage replaced:** replaces per-paper fault findings with an automated classifier: instrument a pure-Rust signer (`fips204`-derived) with a fault trait at every intermediate (byte/word granularity: bit-flip, zero, random, stuck, skip of a loop iteration/check), run $N$ signings per (location, model), route outputs through a decision pipeline: (i) verifies? (ii) if invalid, is it correctable (S5/S6 style: search over fault hypotheses with verification oracle)? (iii) does the output family reveal $\mathbf y$ reuse (S1), truncated $\mathbf y$ (S3/S4), out-of-box $\mathbf z$ (skipped checks → L4 inequalities), or $\mathbf t_0$-only info? Toggle countermeasures: hedged vs deterministic, verify-after-sign, duplicated computation, $\mathbf y$ sanity checks, canonical re-encoding.
- **Novelty boundary:** individual classes S1–S7 are known; the exhaustive map with countermeasure matrix and a formal "leaky class" definition is new [verify post-cutoff].
- **Hypothesis:** (H5a) verify-after-sign + hedging leaves ≥3 exploitable single-fault classes (skipped $\mathbf z$-check and $\mathbf r_0$-check outputs are rejected by verify-after-sign only if the signer re-checks norms — some implementations re-verify hash only; stuck-$\kappa$ or $\rho''$ faults; faults in $\mathbf s_1$ load before NTT) [pcc:unverified]; (H5b) a "skipped norm check" fault yields key recovery from ≈$10^4$ faulty signatures via L4 (each extreme coefficient gives an inequality on $(c\mathbf s_1)_i$ with probability ≈$\beta/\gamma_1$ per coefficient) [pcc:unverified].
- **Cost model:** setup: instrumentation 1 week; classifier 1 week. Online: ≈$2\times10^3$ fault sites × 5 models × $10^2$ signings ≈ $10^6$ faulted signings ≈ 1 CPU-hour; correction search: ≤ $10^4$ verification queries per faulty signature (charged separately; ≈ 0.1 ms each on x86 ⇒ ≤1 s/signature).
- **Smallest discriminating experiment:** deterministic mode, fault in $\mu$ after $\rho''$ derivation ⇒ must reproduce S1 (2-signature recovery); then toggle hedging ⇒ must vanish; then fault "skip $\|\mathbf z\|$ check" ⇒ L4 pipeline.
- **Baseline & controls:** baseline = S1, S3, S5 reproductions. Positive control: known-leaky site. Negative control: fault in public $\rho$ expansion (expected: invalid signature, no leakage class).
- **Support gate:** full matrix published; every "leaky" cell accompanied by a working recovery script and key hash; every "safe" cell accompanied by the classifier's reason code (not a proof).
- **Kill criterion:** if the classifier cannot reproduce S1/S3/S5 in simulation, the fault model is wrong — stop and fix.
- **Resource limit:** 6 engineer-weeks; 100 core-hours; optional ChipWhisperer confirmation of 3 cells.
- **Certificate:** fault-site IDs mapped to source lines and spec steps; seeds; outputs; verification-query counts.
- **Proof obligations:** bisimulation lemma that the instrumented signer with no injected faults is observationally equal to the reference (KAT replay from L1); explicit non-claim: "safe" cells are not proofs of fault resistance.

### L6 — Cost-separated attack accounting benchmark (trace acquisition vs oracle vs verification vs offline)

- **Mechanism / stage replaced:** replaces incomparable headline "trace counts" with a fixed cost vector $\mathbf C = (Q_{\text{sig}}, N_{\text{prof}}, N_{\text{att}}, t_{\text{acq}}, Q_{\text{ver}}, T_{\text{off}}, M_{\text{off}}, p_{\text{succ}})$ — signature-oracle queries, profiling traces (clone device), attack traces, per-trace acquisition time, verification queries (key/signature checks used adaptively), offline core-hours, peak memory, success probability — and re-implements three attack archetypes in the suite (P1-style zero-hint, P2-style template, S5-style correction) on one Rust target and one reference-C target.
- **Novelty boundary:** cost separation is standard in asymmetric-crypto evaluations but absent from the ML-DSA SCA/fault literature as a shared artifact.
- **Hypothesis:** ranking by $N_{\text{att}}$ disagrees with ranking by total wall-clock (acquisition-dominated) for ≥2 of 3 archetypes by ≥10× [pcc:unverified]; verification-query cost is non-negligible (≥10% of wall-clock) for correction-type attacks.
- **Cost model:** setup 3 weeks (re-implementations); hardware as in L3. Online: P1-style $N_{\text{att}} \approx 2^{18}$ traces × 10 ms ≈ 45 min acquisition + minutes offline; S5-style $10^3$ faulty signatures × $10^4$ verifications ≈ $10^7$ verifications ≈ 20 min; P2-style $10^5$ profiling + $10^5$ attack traces.
- **Smallest discriminating experiment:** run P1-style and S5-style on the same board; publish $\mathbf C$ for both.
- **Baseline & controls:** baseline = literature-reported counts [verify]. Positive control: oracle-level leakage (simulator with σ=0). Negative control: shuffled traces (must not succeed).
- **Support gate:** reproducible $\mathbf C$ vectors with CIs for 3 archetypes × 2 targets.
- **Kill criterion:** if re-implementations fail to reproduce literature success within 3× of reported counts, report as "irreproducible as described" and stop ranking.
- **Resource limit:** 2 engineer-months; ~$3k hardware.
- **Certificate:** raw trace hashes, acquisition timestamps, oracle/verification logs, key hash.
- **Proof obligations:** none mathematical; a documented cost-model axiom set (what counts as a verification query, how profiling is amortized).

### L7 — HNP-style formulation of $\mathbf w$-leakage: recover $\mathbf u = \mathbf s_2 - \mathbf t_0$, then $\mathbf s_1$ by slot-wise linear algebra

- **Mechanism / stage replaced:** gives a principled solver target for leakage on the (secret) full $\mathbf w = \mathbf A\mathbf y$ or its decomposition (Decompose, LowBits, NTT$^{-1}$ output) — the intermediates templated in P2-class attacks — instead of ad-hoc per-paper recovery. Identity: $\mathbf w \equiv \mathbf r + c\,\mathbf u \pmod q$ with public $\mathbf r = \mathbf A\mathbf z - c\mathbf t_1 2^d$ and $\|c\mathbf u\|_\infty < \gamma_2 + \beta$ for accepted signatures. Low $b$ bits of $w_j$'s canonical representative give a modular hint on $(c\mathbf u)_j$ up to a wrap term $q\kappa$, $\kappa \in \{-1,0,1\}$; with $b \ge \lceil\log_2(2(\gamma_2+\beta))\rceil + 1$ (≈19 for -44) the value $(c\mathbf u)_j$ is exact, yielding integer linear equations in $\mathbf u \in [-(2^{12}+\eta), 2^{12}+\eta]^{256k}$ with $\tau$ terms each. Two fully leaked $\mathbf w$'s (2048 equations, 1024 unknowns for -44) ⇒ $\mathbf u$ by exact linear algebra; partial bits ⇒ DDGR modular hints or L4 CP with wrap variables; then $\mathbf A\mathbf s_1 = \mathbf t_1 2^d - \mathbf u \pmod q$ solved per NTT slot ($k\times\ell$ systems over $\mathbb{F}_q$, $\ell \le k$, full column rank w.h.p.), giving $\mathbf s_1$ and thus forgery.
- **Novelty boundary:** $\mathbf s_2$-sufficiency (with $\mathbf t_0$) is in P4 (ePrint 2018/821); hint-based $\mathbf t_0$ leakage is folklore (M17); the clean HNP/modular-hint formulation on the combined unknown $\mathbf u$ and the exact bit threshold are, to my knowledge, not written down [verify post-cutoff].
- **Hypothesis:** (H7a) leakage of ≥19 LSBs on all coefficients of $\mathbf w$ in 2 signatures suffices for ML-DSA-44 full key recovery in < 1 minute offline [pcc:unverified, near-certain by linear algebra]; (H7b) with 8 LSBs per coefficient, DDGR modular hints + BKZ-≤60 recover $\mathbf u$ from ≈ 20 signatures [pcc:unverified]; (H7c) with noisy HW leakage on Decompose outputs at SNR 0.1, L4 MaxSAT outperforms DDGR approximate hints by ≥5× in signatures needed [pcc:unverified].
- **Cost model:** setup: derivation + Rust solver 1 week; DDGR bridge 2 days. Online: $\le 10^2$ signatures; solver seconds (H7a) to hours (H7b, dim ≤ 1024+hints); memory ≤ 8 GB; verification queries ≤ 10.
- **Smallest discriminating experiment:** simulated exact LSB leakage with $b \in \{8,12,16,19,23\}$ on ML-DSA-44; signatures-to-recover curve.
- **Baseline & controls:** baseline = DDGR with modular hints. Positive control: full $\mathbf w$ known. Negative control: leakage of $\mathbf w_1$ only (public via verification) ⇒ no recovery.
- **Support gate:** H7a confirmed; H7b curve produced; exact $b^*$ threshold formula validated against simulation.
- **Kill criterion:** if DDGR already matches L4 at all noise levels (H7c false), fold into L3 as a model only.
- **Resource limit:** 2 engineer-weeks; 50 core-hours.
- **Certificate:** seeds, leaked-bit masks, solver logs, recovered $\mathbf s_1$ hash vs $pk$.
- **Proof obligations:** (i) the identity $\mathbf w - \mathbf r \equiv c(\mathbf s_2 - \mathbf t_0)$; (ii) bound $\|c\mathbf u\|_\infty < \gamma_2+\beta$ for accepted signatures (from the $\|c\mathbf t_0\|_\infty < \gamma_2$ and $\|c\mathbf s_2\|_\infty \le \beta$ checks); (iii) wrap-term bound $|\kappa| \le 1$; (iv) full-column-rank probability of NTT slot matrices $\ge 1 - \ell \cdot 256/q$-type bound (heuristic made explicit).

---

## 6. Prioritized next actions

| Priority | Action | Lead | Cost | Blocking dependency |
|---|---|---|---|---|
| 1 | Build L1 replay harness; ingest ACVP vectors; generate adversarial corpus; publish divergence matrix | L1 | 1 engineer-week | none |
| 2 | Implement L7 identity + exact-LSB experiment; confirm H7a (cheap, high-information) | L7 | 1 week | L1 signer for KAT-consistent instances |
| 3 | L4 encoders + toy benchmark (CP-SAT vs HiGHS vs CDCL vs LLL-hints) | L4 | 3 weeks, 300 core-h | none |
| 4 | L5 fault map in simulation; reproduce S1/S3/S5; evaluate verify-after-sign | L5 | 6 weeks | L1 (bisimulation), L4 (inequality solver) |
| 5 | L3 simulated threshold curves; then one measured target | L3 | 2 months | L4, L7 solvers; hardware |
| 6 | L2 scaled-ring BKZ calibration | L2 | 1 month, 2k core-h | none (Python/G6K) |
| 7 | L6 cost-separated re-implementations | L6 | 2 months | L3 rig |

---

## 7. Post-cutoff verification required (exact queries; primary sources)

1. **FIPS 204 status:** "FIPS 204 change notice", "FIPS 204 errata", "ML-DSA external mu NIST" — csrc.nist.gov/pubs/fips/204/final; NIST PQC forum (groups.google.com/a/list.nist.gov/g/pqc-forum). Confirm whether ExternalMu-ML-DSA was adopted or only referenced by IETF.
2. **FIPS 206 (FN-DSA) status** — csrc.nist.gov; only for comparator statements.
3. **IETF:** "RFC ML-DSA X.509 draft-ietf-lamps-dilithium-certificates", "ML-DSA CMS RFC", "composite ML-DSA RFC", "ML-DSA TLS 1.3 signature scheme codepoints" — rfc-editor.org, datatracker.ietf.org/wg/lamps, tls.
4. **ACVP:** "ACVP ML-DSA sigGen rnd externalMu field" — github.com/usnistgov/ACVP (spec) and ACVP-Server gen-val.
5. **Lattice:** "lattice-estimator ML-DSA 2025 2026 commits"; "SVP challenge record 2025 2026" (latticechallenge.org); "dual attack LWE CRYPTO 2025 EUROCRYPT 2025 ASIACRYPT 2025 EUROCRYPT 2026"; "quantum lattice algorithm 2025 ePrint" (ensure no new Chen-style claims survive scrutiny).
6. **Side-channel/fault, TCHES 2025–2026 and CHES 2025/2026 program:** "ML-DSA side-channel TCHES 2025", "masked Dilithium attack deep learning 2025", "ML-DSA fault attack 2025", "ML-DSA single trace ExpandMask", "Dilithium rejection sampling timing"; IACR ePrint search "ML-DSA".
7. **Exact bibliographic checks:** ePrint IDs/author lists flagged [verify] above (Ulitzsch 2023; Islam 2022; Krahmer 2024/138; Bronchain 2024; Qiao 2023/1866; Ravi twiddle 2023; Berzati 2023/050 target intermediate; Marzougui 2022/106 signature counts; May–Nowakowski thresholds; Round-3 tr length; FIPS 204 algorithm numbers).
8. **Implementations:** "libcrux ML-DSA verification paper 2025", "mldsa-native pq-code-package", "RustCrypto ml-dsa audit", "OpenSSL 3.5 ML-DSA", "Go crypto/mldsa"; constant-time issue trackers for each.
9. **Wycheproof/adversarial ML-DSA test vectors 2025–2026** — github.com/C2SP/wycheproof.
10. **Formal methods:** "EasyCrypt ML-DSA 2025", "Jasmin ML-DSA", "Lean FIPS 204".

---

## 8. Sources checked (from memory; no browsing performed)

Confidence: **H** = title/venue/ID recalled with high confidence; **M** = title recalled, identifier approximate; **L** = existence recalled, details uncertain.

- FIPS 204, "Module-Lattice-Based Digital Signature Standard", NIST, Aug 2024 — H. csrc.nist.gov/pubs/fips/204/final
- Ducas, Kiltz, Lepoint, Lyubashevsky, Schwabe, Seiler, Stehlé, "CRYSTALS-Dilithium: A Lattice-Based Digital Signature Scheme", TCHES 2018(1); ePrint 2017/633; Round-3 spec (2021) at pq-crystals.org — H (table digits M).
- Kiltz, Lyubashevsky, Schaffner, EUROCRYPT 2018, ePrint 2017/916 — H.
- Don, Fehr, Majenz, Schaffner, CRYPTO 2019, ePrint 2019/190; Liu, Zhandry, CRYPTO 2019, ePrint 2019/262 — H.
- Devevey, Fallahpour, Passelègue, Stehlé, CRYPTO 2023, ePrint 2023/245 — H. Barbosa et al., CRYPTO 2023, ePrint 2023/246 — H.
- Cremers, Düzlü, Fischlin, Janson, Struck, IEEE S&P 2021, ePrint 2020/1525 — H (exact BUFF notions for Dilithium: M).
- Albrecht, Player, Scott, ePrint 2015/046; lattice-estimator — H.
- Guo, Johansson, ASIACRYPT 2021, ePrint 2021/1140 — H. MATZOV Zenodo 2022 — H. Ducas, Pulles, CRYPTO 2023, ePrint 2023/302 — H; ePrint 2023/1850 — M. Pouly, Shen, EUROCRYPT 2024, ePrint 2023/1508 — M.
- Becker, Ducas, Gama, Laarhoven, SODA 2016, ePrint 2015/1128 — H. G6K, EUROCRYPT 2019, ePrint 2019/089 — H. Ducas, Stevens, van Woerden, EUROCRYPT 2021, ePrint 2021/141 — H.
- Chailloux, Loyer, ASIACRYPT 2021, ePrint 2021/1037 — H. Bonnetain, Chailloux, Schrottenloher, Shen, EUROCRYPT 2023 — M. Albrecht, Gheorghiu, Postlethwaite, Schanck, ASIACRYPT 2020, ePrint 2019/1161 — H.
- Y. Chen, ePrint 2024/555 (withdrawn) — H.
- Espitau, Joux, Kharchenko, INDOCRYPT 2020, ePrint 2020/515 — M.
- Lee, Pellet-Mary, Stehlé, Wallet, ASIACRYPT 2019, ePrint 2019/1035 — H. Mukherjee, Stephens-Davidowitz, CRYPTO 2020, ePrint 2019/1142 — H. Albrecht, Deo, ASIACRYPT 2017, ePrint 2017/612 — H.
- Qiao, Song, Liu, Guo, EUROCRYPT 2017; Guo et al., J. Cryptology 2020 — M; 6-round SHA-3 collision work (2022) — L.
- Bruinderink, Pessl, TCHES 2018(3), ePrint 2018/355 — H.
- Ravi, Jhanwar, Howe, Chattopadhyay, Bhasin, AsiaCCS 2019, ePrint 2019/769 — M; ePrint 2018/821 — M.
- Espitau, Fouque, Gérard, Tibouchi, SAC 2016, ePrint 2016/449 — H.
- Ulitzsch, Marzougui, Bagia, Tibouchi, Seifert, TCHES 2023(4) — M (ePrint ID: L).
- Islam, Mus, Singh, Sunar et al., EuroS&P 2022 — M (author list: L).
- Krahmer, Pessl, Land, Güneysu, TCHES 2024(3), ePrint 2024/138 — M.
- Ravi, Yang, Bhasin, Zhang, Chattopadhyay, TCHES 2023 — M.
- Marzougui, Ulitzsch, Tibouchi, Seifert, SAC 2022, ePrint 2022/106 — H (counts: L).
- Berzati, Viera, Chartouny, Madec, Vergnaud, Vigilant, TCHES 2023(4), ePrint 2023/050 — M.
- Chen, Karabulut, Aysu, Ma, Jing, ICCD 2021 — M.
- Bronchain et al., TCHES 2024 — L. Qiao et al., ePrint 2023/1866 — L.
- Karabulut, Alkim, Aysu, HOST 2021 — H.
- Steffen, Land, Kogelheide, Güneysu, PQCrypto 2023, ePrint 2022/1410 — M.
- Azouaoui et al., TCHES 2023(4), ePrint 2022/1406 — M. Coron, Gérard, Trannoy, Zeitoun, TCHES 2023(4), ePrint 2023/896 — M. Migliore, Gérard, Tibouchi, Fouque, ACNS 2019, ePrint 2019/394 — H.
- Dachman-Soled, Ducas, Gong, Rossi, CRYPTO 2020, ePrint 2020/292 — H. May, Nowakowski, ASIACRYPT 2023, ePrint 2023/777 — H (thresholds: L). Albrecht, Heninger, EUROCRYPT 2021, ePrint 2020/1540 — H.
- Falcon comparators: Guerreau et al. TCHES 2022 — M; Zhang, Lin, Yu, Wang EUROCRYPT 2023, ePrint 2023/224 — M; Karabulut, Aysu DAC 2021 — M; Bruinderink, Hülsing, Lange, Yarom CHES 2016; Espitau et al. CCS 2017 — H.
- Tooling: pq-crystals/dilithium, pqm4, PQClean, liboqs, ACVP-Server, RustCrypto `ml-dsa`, libcrux, `fips204`, aws-lc-rs, fpylll, G6K, leaky-LWE-Estimator, SCALib, PROLEAD, ELMO, ChipWhisperer, `rustsat`, `scuttle`, OR-Tools CP-SAT, HiGHS, Z3 — H for existence; version/verification scope — L.

**Bottom line [pcc:unverified as an overall assessment]:** ML-DSA at all three parameter sets is mathematically unbroken with best attacks being generic lattice reduction at or above design margins; the realistic frontier is implementation leakage and faults on unprotected or lightly protected signers, where $\mathbf s_1$ alone, or $\mathbf s_2 - \mathbf t_0$ alone, is sufficient for forgery. The highest-leverage near-term work is quantitative (threshold curves, cost-separated accounting, exhaustive fault maps) and solver-driven (CP/MaxSAT for inequality and noisy hints), not new asymptotic lattice algorithms.
