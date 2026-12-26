# Cross-Scheme SAT/SMT/CP/MaxSAT Cryptanalysis: State of the Art and Research Leads

**Lane:** Solver techniques as first-class cryptanalysis machinery across MD5/SHA-1, SHA-2, Keccak/SHA-3, ML-KEM, ML-DSA, HQC/code-based, XMSS/WOTS+/SLH-DSA.
**Assessment date:** 2026-12-17.
**Model knowledge cutoff:** my training data is reliable through roughly early 2025 (first quarter); I have fragmentary awareness of some items into mid-2025 and none after. Everything dated after ~2025-03 is unknown to me and is listed in §8 for verification. I have not browsed or run tools; all bibliographic data is from memory and marked `[verify]` where I am not certain of a detail.

**Labeling conventions.** `[established]` = well-known primary result I am confident about; `[verify]` = claim/bibliographic detail needing a primary-source check; `[extrapolation]` = my inference from established results; `[pcc:unverified]` = new research assessment or unexecuted prediction made in this note. "Toy" = parameter sizes with no implication for standardized parameters.

---

## 0. Scope, evidence boundary, and the one comparison rule

Solver-based cryptanalysis sits between two exhaustively characterized baselines: (a) generic/exhaustive search (brute force, birthday, Grover/BHT) and (b) the best dedicated algebraic/combinatorial algorithm (guess-and-determine, linearization, lattice reduction, ISD). A solver result is only meaningful relative to one of these in a shared cost unit. Throughout, the cost unit is **CE (crypto-equivalents): the number of evaluations of the target primitive that the same hardware could perform in the solver's wall time**, with the conversion factor measured on the same machine and reported. This avoids the most common error in this literature: quoting solver seconds against brute-force exponents measured on GPUs/ASICs.

Separations maintained throughout: classical vs quantum; full-round vs reduced-round; collision / preimage / second-preimage / forgery / key recovery / distinguishing / implementation; theoretical vs practical (practical = demonstrated with concrete artifact); side-channel/fault vs mathematical.

---

## 1. Constructions, standardized parameters, assumptions, generic baselines

| Family | Spec | Standardized parameters | Security assumption / target | Generic baseline (classical / quantum) |
|---|---|---|---|---|
| MD5 | RFC 1321 (1992) `[established]` | 128-bit digest, 64 steps, Merkle–Damgård (MD) | Collision/preimage resistance of a dedicated ARX-like compression function | Collision 2^64 / BHT 2^43 (qRAM) or CNS17 2^51; preimage 2^128 / 2^64 |
| SHA-1 | FIPS 180-4 `[established]`; NIST deprecation path via SP 800-131A `[verify rev.]` | 160-bit, 80 steps, MD | Same | Collision 2^80 / ~2^53–2^64; preimage 2^160 / 2^80 |
| SHA-2 | FIPS 180-4 `[established]` | SHA-224/256 (64 steps, 32-bit words), SHA-384/512/512-224/512-256 (80 steps, 64-bit words), MD with Davies–Meyer | Same | Collision 2^{n/2}; preimage 2^n (2^{n/2} quantum) |
| SHA-3 / SHAKE | FIPS 202 `[established]` | Keccak-f[1600], 24 rounds; SHA3-224/256/384/512 with capacity c=448/512/768/1024; SHAKE128/256 (c=256/512) | Sponge indifferentiability given random permutation; concrete: Keccak-f resists differential/algebraic/linear attacks | Collision min(2^{c/2}, 2^{d/2}); preimage min(2^c, 2^d); quantum roughly square-root/cube-root as above |
| ML-KEM | FIPS 203 (Aug 2024) `[established]` | n=256, q=3329; ML-KEM-512 (k=2, η1=3, η2=2, du=10, dv=4), -768 (k=3, η1=η2=2, du=10, dv=4), -1024 (k=4, η1=η2=2, du=11, dv=5) `[verify du/dv]` | MLWE (decision) in R_q^k, IND-CCA via FO (implicit rejection) | Core-SVP (BKZ-β, 2^{0.292β} sieve) roughly 2^118 / 2^183 / 2^256 classical `[verify exact]`; quantum sieve ~2^{0.257–0.265β} |
| ML-DSA | FIPS 204 (Aug 2024) `[established]` | n=256, q=8380417; ML-DSA-44 (k,ℓ)=(4,4), η=2, τ=39, β=78, γ1=2^17, γ2=(q−1)/88; -65 (6,5), η=4, τ=49, β=196, γ1=2^19, γ2=(q−1)/32; -87 (8,7), η=2, τ=60, β=120 `[verify]` | MLWE (key recovery), MSIS/SelfTargetMSIS (forgery), Fiat–Shamir with aborts | Core-SVP on MLWE/MSIS, NIST categories 2/3/5 |
| SLH-DSA | FIPS 205 (Aug 2024) `[established]` | 12 sets: SHA2/SHAKE × n∈{16,24,32} × {s,f}; e.g., SLH-DSA-SHA2-128s: n=16, h=63, d=7, h′=9, a=12, k=14, lg_w=4 `[verify]` | Standard-model properties of tweakable hash (PRF, undetectability, multi-target SM-TCR / second-preimage) | 2^n (preimage/second-preimage) classical, 2^{n/2} Grover; FORS/WOTS+ forgery bounded by these |
| XMSS / XMSS^MT | RFC 8391; NIST SP 800-208 `[established]` | n=32 (SHA-256 / SHAKE-256 variants), w=16, len=67, h∈{10,16,20} (MT: up to 60) | Same hash properties + **state management** (OTS index never reused) | 2^256 classical / 2^128 quantum; catastrophic on index reuse |
| HQC | NIST round-4 spec (2023); selected March 2025 (NIST IR 8545) `[verify date/ID]`; 2025 spec revision `[verify]` | hqc-128: n=17,669, w=66, w_r=w_e=75, RS[n1=46] ⊗ dup-RM(1,7) (n2=384); hqc-192: n=35,851, w=100, w_r=w_e=114; hqc-256: n=57,637, w=131, w_r=w_e=149 `[verify]` | Quasi-cyclic syndrome decoding (2-QCSD / 3-QCSD with parity), IND-CCA via FO | ISD (Prange→Stern/Dumer→MMT/BJMM→May–Ozerov/Both–May) ≈ 2^128+ / quantum ISD gains ≈ square root of Prange exponent only (Bernstein 2010; Kachigar–Tillich 2017) |

Per-bit solver-relevant structure: MD5/SHA-1/SHA-2 are dominated by **modular addition carry chains** plus 3-input XORs (Σ/σ) and 3-input Boolean functions; Keccak-f is **dense GF(2)-linear (θ)** plus degree-2 χ; ML-KEM/ML-DSA equations are **linear over Z_q with small-norm unknowns** (bit-blasting is ~10^8 clauses, see §5.L7); HQC is **dense GF(2)-linear with weight constraints**; SLH-DSA/XMSS reduce entirely to hash properties.

---

## 2. Frontier tables

### 2a. Solver technology frontier (what each technique provably/empirically offers)

| Technique | Primary source | Status | Relevance to cryptanalysis |
|---|---|---|---|
| CDCL with inprocessing (BVE, probing, vivification, local search) | CaDiCaL 2.0: Biere, Faller, Fazekas, Fleury, Froleyks, Pollitt, CAV 2024 `[established]`; Kissat (SAT Competition 2020+ winner, 2024 main-track winner `[verify]`) | established | Baseline engines for one-shot preimage/collision instances |
| Native XOR + Gauss–Jordan | Soos, Nohl, Castelluccia, SAT 2009 (CryptoMiniSat) `[established]`; Han–Jiang CAV 2012; Laitinen–Junttila–Niemelä SAT 2012 `[established]` | established | Keccak θ, SHA Σ/σ, ApproxMC hashing; essential for linear-dominated instances |
| ANF↔CNF bridging | Bosphorus: Choo, Soos, Chai, Yap, Meel, DATE 2019 `[established]` | established | Mixed algebraic/CNF preprocessing (XL-like linearization steps feeding CDCL) |
| CDCL(T), bit-vector SMT | Nieuwenhuis–Oliveras–Tinelli JACM 2006; Z3 (de Moura–Bjørner TACAS 2008); cvc5 (Barbosa et al., TACAS 2022); Bitwuzla (Niemetz–Preiner CAV 2023) `[established]` | established | Prototyping arithmetic constraints; BV bit-blasts to CNF, so no asymptotic gain over hand encodings |
| Satisfiability modulo finite fields (prime fields) | Ozdemir, Kremer, Tinelli, Barrett, CAV 2023; split Gröbner follow-up CAV 2024 `[verify authors]` | established (niche) | Z_q arithmetic (q prime) for ML-KEM/ML-DSA equations; range constraints are the bottleneck |
| Programmatic SAT / external propagators | Ganesh et al. SAT 2012 (Lynx); IPASIR-UP: Fazekas, Niemetz, Preiner, Kirchweger, Szeider, Biere, SAT 2023 `[established]` | established | Inject crypto-specific propagation (carry/condition consistency), early abort |
| Incremental solving with assumptions | IPASIR (Balyo, Biere, Iser, Sinz 2016) `[established]` | established | Multi-target trail/near-collision search sharing learned clauses |
| Cube-and-conquer | Heule, Kullmann, Wieringa, Biere, HVC 2011; Heule–Kullmann–Marek SAT 2016 (Pythagorean triples, 200 TB DRAT) `[established]` | established | Massive-parallel hard instances; proof-producing |
| Local search hybridization | Cai–Zhang SAT 2021 (CDCL+LS "deep cooperation"); walker in Kissat/CaDiCaL `[established]` | established | Satisfiable crypto instances with many near-solutions |
| Proof logging & checking | DRAT (Wetzler, Heule, Hunt, SAT 2014); LRAT (Cruz-Filipe, Heule, Hunt, Kaufmann, Schneider-Kamp, CADE 2017); FRAT (Baek, Carneiro, Heule, TACAS 2021); cake_lpr verified checker (Tan, Heule, Myreen, TACAS 2021); CaDiCaL native LRAT (Pollitt, Fleury, Biere, SAT 2023) `[established]` | established | Makes UNSAT bound claims checkable; XOR reasoning needs Philipp–Rebola-Pardo (JELIA 2016) BDD translation or PB proofs |
| Pseudo-Boolean / cutting-planes proofs | VeriPB (Gocht, Nordström et al., e.g., "Certifying parity reasoning efficiently using pseudo-Boolean proofs", AAAI 2021; "Certified CNF translations for PB solving", SAT 2022) `[established]`; CakePB verified checker `[verify]` | established | Certifies XOR/Gauss reasoning, cardinality encodings, MaxSAT optimality, CP (Pumpkin `[verify]`) |
| Model counting | ApproxMC (Chakraborty, Meel, Vardi; CAV 2016 improvements), GANAK (IJCAI 2019), sharpSAT-TD (SAT 2021), D4 `[established]` | established | Exact/approximate differential probabilities over small windows; projected counting |
| MaxSAT / ILP / CP-SAT | RC2 (Ignatiev, Morgado, Marques-Silva; PySAT SAT 2018); MaxHS (Davies–Bacchus); OR-Tools CP-SAT (LCG + LP); Gurobi; Chuffed `[established]` | established | Optimal trail weights; inequality inference from leakage; MILP trail search (Mouha–Wang–Gu–Preneel 2011; Sun et al. ASIACRYPT 2014) |
| SAT/SMT trail search | Mouha–Preneel ePrint 2013/328 (Salsa20); Kölbl–Leander–Tiessen CRYPTO 2015 (SIMON, CryptoSMT); Sun–Wang–Wang ToSC 2021(1); Erlacher–Mendel–Eichlseder ToSC 2022(1) (Ascon bounds) `[established]`; Gerault–Minier–Solnon CP 2016; Gerault–Lafourcade–Minier–Solnon AIJ 2020 (AES RK via CP) `[established]` | established | Differential/linear/boomerang characteristic search; CP for byte-level, SAT for bit-level |
| Hash inversion via SAT | Mironov–Zhang SAT 2006; De–Kumarasubramanian–Venkatesan 2007; Morawiecki–Srebrny IPL 2013 (Keccak); Nejati et al. VSTTE 2017; Alamgir–Nejati–Bright 2024 (programmatic SAT, SHA-256 SFS 38 steps) `[verify venue/ID]` | established (reduced-round) | Confirms SAT competitive only at low step counts or given a trail |
| Gröbner / algebraic | msolve (Berthomieu, Eder, Safey El Din, ISSAC 2021); F4 (Faugère 1999) `[established]` | established | Keccak linearization-based preimages; FOPT-style structural attacks (not applicable to HQC) |

### 2b. Cryptanalytic frontier (strongest results through cutoff; costs as stated by the sources)

| Target | Attack class | Best result (classical) | Cost (as reported) | Practical? | Source | Status |
|---|---|---|---|---|---|---|
| MD5 (full) | Collision | Identical-prefix | ≤ seconds on a PC | Yes | Wang–Yu EUROCRYPT 2005; Stevens ePrint 2006/104 `[verify]` | established |
| MD5 (full) | Chosen-prefix collision | Rogue CA | ~2^39 MD5 (hours on cluster) | Yes | Stevens, Lenstra, de Weger EC 2007; Stevens et al. CRYPTO 2009 | established |
| MD5 (full) | Preimage | — | 2^{123.4} time, 2^{45} memory | No | Sasaki–Aoki EUROCRYPT 2009 | established |
| SHA-1 (full) | Collision | SHAttered | 2^{63.1} SHA-1 | Yes (GPU-years) | Stevens, Bursztein, Karpman, Albertini, Markov, CRYPTO 2017 | established |
| SHA-1 (full) | Chosen-prefix collision | Shambles | ~2^{63.4} | Yes (~$45k GPU, 2020) | Leurent–Peyrin EC 2019; USENIX Sec 2020 | established |
| SHA-1 (full) | Free-start collision | — | practical | Yes | Stevens–Karpman–Peyrin EC 2016 | established |
| SHA-1 | Preimage | 62 steps | ~2^{159} `[verify]` | No | Espitau–Fouque–Karpman CRYPTO 2015; Knellwolf–Khovratovich CRYPTO 2012 (57 steps) | verify numbers |
| SHA-256 | Collision | 31 steps | first practical 31-step collision; also 39-step SFS practical `[verify exact figures]` | Yes (31-step) | Li, Liu, Wang, EUROCRYPT 2024 "New Records in Collision Attacks on SHA-2" `[verify]`; prior: Mendel–Nad–Schläffer EC 2013 (31-step, 2^{65.5}) | verify |
| SHA-256 | SFS collision via programmatic SAT | 38 steps | solver-hours scale `[verify]` | Yes | Alamgir, Nejati, Bright 2024 (arXiv) `[verify ID]` | verify |
| SHA-512 | Collision / SFS | 27-step collision practical; 39-step SFS | — | Yes | Dobraunig, Eichlseder, Mendel, ASIACRYPT 2015; Li–Liu–Wang 2024 improvements `[verify]` | verify |
| SHA-256 / SHA-512 | Preimage | 45 / 50 steps; pseudo-preimage 52 / 57 steps `[verify]` | 2^{255.5} etc. | No | Khovratovich, Rechberger, Savelieva, FSE 2012 | established (numbers verify) |
| Keccak/SHA-3 | Collision | up to 5 rounds practical for SHAKE128/SHA3-224 variants; 4-round SHA3-384 practical; 6-round results for SHAKE128 via SAT-found trails `[verify which variants]` | varies | partly | Dinur–Dunkelman–Shamir FSE 2012/2013; Song–Liao–Guo CRYPTO 2017; Guo et al. JoC 2020; Huang et al. ToSC 2022(3); Guo, Liu, Song, Tu ASIACRYPT 2022; Zhang–Hou–Liu EC 2023 | verify details |
| Keccak/SHA-3 | Preimage | 4 rounds theoretical (Keccak-224 ≈2^{207}, -256 ≈2^{239} per Li–Sun 2019; later MQ/MITM improvements) | theoretical | No (3-round variants partly practical for SHAKE128) | Guo–Liu–Song ASIACRYPT 2016; Li–Sun EC 2019; Liu–Isobe–Meier–Yang ACISP 2021; Qin et al. EC 2023 (MITM) `[verify]` | verify |
| Keccak-f[1600] | Differential trail bounds | 3-round min weight 32 (exact); 6-round ≥ 92 | — | — | Daemen–Van Assche FSE 2012; Mella–Daemen–Van Assche ToSC 2017 `[verify 6-round figure]` | established |
| ML-KEM | Key recovery (math) | None beyond core-SVP; dual-attack claims disputed | MATZOV 2022 claimed reductions; Ducas–Pulles CRYPTO 2023 showed the independence heuristic fails | No | MATZOV (Zenodo 2022); Ducas–Pulles CRYPTO 2023; Pouly–Shen EC 2024 (provable dual) `[verify]` | established dispute |
| ML-KEM | Quantum lattice | None; Chen 2024 claim retracted | — | — | Chen ePrint 2024/555 (bug acknowledged April 2024) | established retraction |
| ML-KEM (implementations) | SCA / fault key recovery | PC-oracle attacks: hundreds–thousands of traces; fault-enabled CCA; KyberSlash timing | varies | Yes (unprotected) | Ravi et al. TCHES 2020; Rajendran et al. TCHES 2023; Pessl–Prokop TCHES 2021; Hermelink et al. TCHES 2023; KyberSlash (Bernstein et al. 2024) `[verify]` | established |
| ML-DSA (implementations) | Fault / SCA | Loop-abort + ILP key recovery; DFA on deterministic signing | few faulty sigs | Yes (unprotected) | Ulitzsch, Marzougui, Tibouchi, Seifert, TCHES 2023 `[verify]`; Bruinderink–Pessl TCHES 2018; Espitau et al. SAC 2016 | established |
| HQC | Math key recovery | ISD only | ≥2^{128} (hqc-128) | No | Esser–Bellini estimator PKC 2022; Esser–May–Zweydinger EC 2022 (records) | established |
| HQC (implementations) | Timing / power | Rejection-sampling timing; RM-RS decoder power; chosen-ciphertext SCA | thousands of queries | Yes (non-CT) | Guo et al. TCHES 2022; Schamberger et al. `[verify venue]`; Goy–Loiseau–Gaborit PQCrypto 2022 | established |
| HQC | Proof issue | IND-CCA proof gap found 2024, spec amended | — | — | NIST round-4 report / HQC team note `[verify]` | verify |
| SLH-DSA / XMSS | Math | None beyond generic | 2^n | No | Hülsing–Rijneveld–Song PKC 2016; Hülsing–Kudinov ASIACRYPT 2022 (SPHINCS+ tight proof repair) | established |
| SLH-DSA / XMSS (implementations) | Fault (grafting), DPA, index reuse | one fault → universal forgery (unprotected) | — | Yes | Castelnovi–Martinelli–Prest PQCrypto 2018; Genêt et al. 2018 `[verify]`; Genêt TCHES 2023; Kannwischer et al. COSADE 2018 | established |

Quantum column (summary): Grover 2^{n/2} preimage; BHT 2^{n/3} collision with qRAM, CNS17 2^{2n/5} without; quantum sieving exponents 0.265→0.257 per dimension (Albrecht et al. ASIACRYPT 2020; Chailloux–Loyer ASIACRYPT 2021); quantum ISD (Kachigar–Tillich 2017; Kirshanova 2018). **No quantum speedup for SAT beyond Grover-on-brute-force is known**; "quantum SAT" is not an attack vector. [pcc:unverified]

---

## 3. Consensus, disagreements, and misleading comparisons

**Actually broken (practical, full-round):** MD5 collisions and chosen-prefix collisions; SHA-1 collisions (identical- and chosen-prefix) and free-start collisions. MD5 and SHA-1 preimage remain theoretical/reduced-round. [pcc:unverified]

**Reduced-round only:** SHA-256/512 collisions (≤31 steps real collision; 38–39-step SFS); SHA-2 preimages (≤45/50 steps theoretical, biclique); Keccak collisions (≤5–6 rounds depending on variant and whether quantum) and preimages (≤4 rounds, theoretical except small variants); Keccak algebraic attacks (cube/linearization) on ≤7–8 rounds for keyed modes only.

**Unbroken mathematically:** ML-KEM, ML-DSA, HQC, SLH-DSA, XMSS at all standardized parameters. All have practical **implementation** attacks on unprotected code (timing, power, fault).

**Where solvers are competitive (consensus):** (i) finding conforming message pairs / characteristics for reduced-step MD/SHA-2 given dense condition systems; (ii) low-round Keccak preimage/collision trail search and 2–3-round trail bounds; (iii) ARX/SPN trail bounds and optimal-weight characteristic search; (iv) hint-combination problems from side-channel/fault leakage (small-domain integer inference). **Where solvers are not competitive:** lattice problems (BKZ/sieving dominate by many orders of magnitude; CNF bit-blasting of MLWE is ~10^8 clauses), syndrome decoding at cryptographic sizes (ISD dominates), full-round hash preimage (no SAT result approaches 2^{n/2}, let alone brute force at scale).

**Disagreements:** (a) MATZOV-style dual attack cost claims vs Ducas–Pulles's demonstration that the independence heuristic breaks; the lattice-estimator community has not fully converged on which dual model to report `[verify 2025 state]`. (b) MILP vs SAT vs CP for trail search: results depend on encoding and problem shape; there is no benchmark-level winner, and papers routinely compare a tuned encoding of one against a naive encoding of the other. (c) Whether "programmatic SAT" results (Alamgir et al.) reflect solver progress or the imported dedicated condition-propagation logic — they are a hybrid, and should be credited as such. [pcc:unverified]

**Misleading comparisons to avoid:** [pcc:unverified]
1. Solver wall time vs exponent: "found in 10 minutes" says nothing until converted to CE and compared with the 2^k brute-force cost of the same reduced instance.
2. SFS/free-start vs real collisions; pseudo-preimage vs preimage; distinguisher vs collision.
3. Characteristic weight vs differential probability (clustering, dependent conditions in ARX — Ankele–Kölbl SAC 2018).
4. Reduced-round scaling extrapolation: SAT solve times are heavy-tailed and typically scale as 2^{c·k} with c close to 1 on the free bits; two or three data points do not establish c.
5. Solver vs GPU/ASIC: brute force on GPU is ~2^8–2^10× cheaper per hash than a CPU core; ASIC SHA-256 is ~2^20× cheaper. A CPU-bound solver must be compared against the cheapest baseline platform if the claim is "beats brute force".
6. Any UNSAT-based "bound" without a checked proof and encoder validation: an encoding bug yields vacuous UNSAT.

---

## 4. Tooling and reproducible artifacts; gaps

**Solvers:** CaDiCaL (C++, IPASIR, IPASIR-UP, LRAT/FRAT/DRAT), Kissat (C, one-shot, DRAT; LRAT in recent versions `[verify]`), CryptoMiniSat (native XOR, Gauss–Jordan, BreakID, used by ApproxMC/UniGen; FRAT-style proofs with XOR `[verify support level]`), Z3 (BV/LIA/NRA, MaxSMT νZ, no scalable checkable BV proofs `[verify]`), cvc5 (BV bit-blast on CaDiCaL/Kissat, FF theory, Alethe/LFSC proofs), Bitwuzla (QF_BV leader in SMT-COMP 2023–2024 `[verify]`), STP (used by CryptoSMT), OR-Tools CP-SAT (LCG+LP, parallel by default, no proof logging `[verify]`), Chuffed, Pumpkin (Rust LCG CP with VeriPB-style proof logging, TU Delft `[verify maturity]`), RC2/MaxHS/EvalMaxSAT/CASHWMaxSAT (MaxSAT), Gurobi/SCIP/HiGHS (ILP; VIPR MILP certificates `[verify]`), ApproxMC/GANAK/sharpSAT-TD/D4 (counting), msolve/Magma (Gröbner).

**Cryptanalysis tools:** CryptoSMT (Kölbl; STP+CryptoMiniSat), CASCADA (Ranea–Rijmen, CT-RSA 2022 `[verify]`), TAGADA (CP model generation, CP 2021 `[verify]`), Autoguess (Hadipour–Eichlseder ACNS 2022), KeccakTools (Keccak team, trail search), HashClash (Stevens, MD5/SHA-1 chosen-prefix), sha1collisiondetection (Stevens–Shumow), lattice-estimator (Albrecht et al.), G6K (sieving), fplll, Syndrome Decoding Estimator (Esser–Bellini), decodingchallenge.org records.

**Rust ecosystem relevant to a Rust-first suite:** `rustsat` (bindings to CaDiCaL/Kissat/Glucose/MiniSat plus cardinality/PB encodings `[verify scope]`), `varisat` (pure-Rust CDCL with DRAT output), `splr`, `batsat`, `cadical-sys`/`kissat-rs` bindings `[verify]`, `z3` crate, `pumpkin-solver` `[verify]`, `good_lp`/`highs` for ILP, RustCrypto `sha2`/`sha3`/`md-5`/`sha1`, `ml-kem` (RustCrypto) and `libcrux` ML-KEM (Cryspen, formally verified `[verify]`), `pqcrypto` bindings for HQC/SLH-DSA reference code. [pcc:unverified]

**Gaps between reference implementations and real attack evaluation:**
1. Encoders are seldom differentially tested against reference implementations across all rounds/variants; no published SAT-cryptanalysis artifact I know of ships an encoder-correctness harness.
2. Results are single runs/seeds; no ECDFs, no CE conversion, no declared timeouts in a common schema.
3. UNSAT-derived bounds (trail weights) almost never come with checked DRAT/LRAT/VeriPB artifacts; MILP bounds never do.
4. Portfolio/parallel results report wall time without core-seconds.
5. Tool pins are missing (solver commit, compiler, flags) — CDCL behavior changes between minor versions.
6. No shared metadata schema; see §6.

---

## 5. Research leads

Common framework: a Rust workspace `cryptosat/` with crates `cnf-core` (Tseitin gadget library emitting both pure CNF and XOR-annotated CNF; deterministic variable numbering; content-hash of every instance), `enc-{md5,sha1,sha2,keccak,mlkem,mldsa,hqc,wotsplus}`, `solve` (rustsat/CaDiCaL/Kissat/CMS; CP-SAT via FFI; Pumpkin), `certify` (model replay against RustCrypto/libcrux/reference code; LRAT→cake_lpr; VeriPB), `bench` (schema emitter, ECDF, CE conversion). All leads assume this.

Cost notation: V = variables, C = clauses, X = native XOR constraints; r = rounds/steps; k = number of unknown bits left free. All cost predictions are `[pcc:unverified]`.

---

### L1 — SHA-256 semi-free-start collisions: IPASIR-UP carry/condition propagator vs plain CNF

**Mechanism / stage replaced.** Replaces the "guess-and-determine with two-bit conditions" propagation stage of dedicated tools (De Cannière–Rechberger ASIACRYPT 2006; Mendel–Nad–Schläffer ASIACRYPT 2011/EC 2013) with a CaDiCaL external propagator that (i) reasons over signed-difference pairs and carry chains as a unit (word-level carry-difference consistency check), (ii) propagates "two-bit conditions" on Σ-related bit pairs, and (iii) early-aborts on contradiction detected by word-level checks that clause-level unit propagation cannot see. [pcc:unverified]
**Prior-art boundary.** Alamgir–Nejati–Bright 2024 used programmatic SAT with condition propagation for 38-step SFS `[verify]`; Li–Liu–Wang EC 2024 hold the records with dedicated tooling. Novel element: word-level carry-difference reasoning as an external propagator with **explanation clauses that remain LRAT-checkable** (propagator-derived clauses must be justified by the CNF), and a head-to-head against identical CNF without propagator.
**Hypothesis.** On 33–38-step SFS instances with the published starting characteristics, propagator-enabled CaDiCaL reduces median solve time by ≥8× and conflicts by ≥20× relative to the same CNF in CaDiCaL/Kissat without propagator; scaling exponent in steps improves measurably.
**Size.** Per step: C ≈ 3.7k, V ≈ 580 (one message); message expansion per word C ≈ 1.9k, V ≈ 256. Two-instance collision model with difference variables: V ≈ 2·(580 r + 256·max(0, r−16)) + 32·(8r) ; C ≈ 2·(3.7k r + 1.9k·max(0,r−16)) + 4·32·8r. For r=38: V ≈ 70k, C ≈ 420k. Propagator state: O(r) words.
**Why structure can beat baseline.** Dedicated tools already exploit these propagations; the solver adds conflict-driven learning across guesses, which the dedicated tools lack. The matched algebraic baseline is the dedicated tool's own search (not brute force).
**Smallest Rust-first experiment.** `enc-sha2` with configurable steps; propagator implemented in Rust via `cadical-sys` IPASIR-UP bindings `[verify binding exists; else C shim]`; 20 random seeds × {24, 27, 31, 33} steps, starting from published characteristics for 27/31 (Mendel–Nad–Schläffer) encoded as unit assumptions.
**Baseline and controls.** Baseline: same CNF, no propagator, CaDiCaL and Kissat; second baseline: an open reimplementation of the MNS-style guess-and-determine `[if available]`. SAT control: 24-step SFS with a known conforming pair fixed as units (must return SAT in <1 s). UNSAT control: characteristic with an injected contradictory two-bit condition (must return UNSAT with LRAT proof checked by cake_lpr).
**Support gate.** ≥8× median speedup at 31 and 33 steps, with ECDFs across 20 seeds; propagator-derived clauses all pass LRAT check.
**Kill criterion.** <2× speedup at 31 steps after propagator tuning (≤2 person-months), or explanation clauses non-checkable.
**Resource limit.** 64 cores × 2 weeks ≈ 2^{20} core-seconds; CE conversion: measure SHA-256 compressions/s per core (expect ~2^{24.5} with SHA-NI).
**Certificate.** SAT: model → two messages, chaining values, verified by RustCrypto `sha2` compression on the reduced-step variant (encoder must expose step count identically); instance content-hash + solver commit + seed. UNSAT: LRAT checked by cake_lpr.
**Proof obligations.** Encoder correctness (differential testing on 10^6 random inputs vs reference per step count); soundness of every propagator-emitted clause (each clause derivable by unit propagation from the CNF under the trail — mechanically checked by LRAT); the reduction "model ⇒ SFS collision" formalized as a Rust property test.

---

### L2 — Keccak reduced-round preimage: linear-structure guessing + residual SAT with native XOR

**Mechanism / stage replaced.** Linear-structure attacks (Guo–Liu–Song 2016; Li–Sun 2019) fix enough variables that χ becomes linear, then solve by Gaussian elimination; the residual guessing cost dominates. This lead replaces the "full linearization + exhaustive guess" stage by guessing fewer variables and handing the remaining quadratic system to CryptoMiniSat with native XOR (θ as XOR constraints, χ as AND+XOR), i.e., trading linear-algebra certainty for CDCL on a small-degree residual.
**Prior-art boundary.** Morawiecki–Srebrny 2013 (pure SAT on reduced Keccak), Liu–Isobe–Meier–Yang 2021 and MQ-solving approaches (`[verify]`) solve quadratic residuals algebraically; Guo–Liu–Song–Tu 2022 used SAT for collision trail search, not preimage residuals. Novel element: a controlled trade-off curve "guessed bits g vs residual SAT time" with native-XOR vs Tseitin encodings, including Gauss–Jordan on/off.
**Hypothesis.** For 3-round Keccak[r=1088? use SHAKE128-like r=1344 toy outputs d ∈ {64, 80, 96}] `[pcc:unverified]`, there exists g below the full-linearization threshold g* where total cost 2^g · T_SAT(g) in CE is ≥2^4 lower than 2^{g*} · T_linalg.
**Size.** Per round: C ≈ 24k (θ 12.8k, χ 11.2k), V ≈ 5.5k; with native XOR: X ≈ 1,920 (θ parities, 2–5 terms) + 1,600 (A ⊕ D), C_AND ≈ 4.8k. Three rounds: V ≈ 17k, C ≈ 72k, or X ≈ 10.6k + C ≈ 14k with XOR-native. Residual after guessing g bits: unit clauses only; instance size unchanged.
**Why structure can beat baseline.** After partial linearization, the residual has low-degree, sparse quadratic structure; CDCL+Gauss–Jordan performs implicit linear algebra plus case-splitting on few nonlinear terms, which can be cheaper than enumerating all 2^{g*} linearizing guesses when most guesses are refuted early.
**Smallest Rust-first experiment.** `enc-keccak` with lane size parameter (Keccak-f[400]/[800]/[1600]) and round count; emit DIMACS with `x` XOR lines for CMS; sweep g over 8 values; 10 seeds; measure T_SAT ECDF; compute cost curve. Start with Keccak-f[400], 3 rounds, d=64.
**Baseline and controls.** Baseline A: full linearization + GF(2) elimination in Rust (M4RI-style bit-packed). Baseline B: exhaustive search over the d output bits (2^d CE). SAT control: preimage of a known message with its first 20 bits fixed (must solve immediately). UNSAT control: impose output constraints inconsistent with the sponge padding rule (e.g., padding bit forced 0) → UNSAT with proof (XOR proofs via CMS FRAT `[verify]` or re-solve in CaDiCaL on Tseitin version for LRAT).
**Support gate.** Cost curve minimum ≥2^4 below linearization baseline at Keccak-f[400], and the exponent c in T_SAT ≈ 2^{c(g*−g)} measured < 0.75 across ≥3 values of g.
**Kill criterion.** c ≥ 0.95 (solver no better than enumeration) at two lane sizes, or no g beats baseline A.
**Resource limit.** 32 cores × 1 week.
**Certificate.** SAT: preimage message verified by RustCrypto `sha3` reduced-round fork (need a Keccak-f round-count parameter; implement in `enc-keccak`'s reference model and cross-check 2^20 inputs vs `sha3` at 24 rounds). UNSAT control proofs checked.
**Proof obligations.** XOR-native and Tseitin encodings equisatisfiable (prove by construction + property test); linearization correctness of baseline A.

---

### L3 — Exact/approximate differential probabilities of SHA-2/ARX windows via projected model counting

**Mechanism / stage replaced.** Replaces the independence assumption (product of per-step conditions) used to score characteristics in automated trail search with a projected #SAT count of conforming inputs over a sliding window of 3–5 steps; feeds corrected weights back into the trail-search objective. [pcc:unverified]
**Prior-art boundary.** Ankele–Kölbl SAC 2018 quantified clustering gaps for SPNs/ARX; Mendel–Nad–Schläffer handle two-bit conditions heuristically; Lipmaa–Moriai gives exact single-addition probabilities. Model counting for multi-step dependent conditions in SHA-2 is, to my knowledge, unpublished `[verify]`.
**Hypothesis.** For ≥30% of 4-step windows of published 27/31-step SHA-256 characteristics, the exact conforming-pair count deviates from the independence estimate by ≥2^{±2}; re-weighting changes which characteristic the search ranks best in ≥1 of 5 cases.
**Size.** Window of w steps on 8 registers: V ≈ 2·580w + difference variables; C ≈ 2·3.7k·w; projection set = free message/state bits of the window (≤ 32·w + 256). Counting cost: exact counters (sharpSAT-TD/GANAK) exponential in treewidth — expect feasible for w ≤ 3 with ≤ 96 projected bits; ApproxMC (ε=0.8, δ=0.2) needs O(log n · 1/ε² · log 1/δ) CMS calls each with ~k XOR hashes of length ~ |projection|/2 — Gauss–Jordan essential.
**Why structure can beat baseline.** Baseline is Monte Carlo sampling of conforming pairs (needs 2^{−log p} samples per estimate; impractical below p ≈ 2^{−30}); counting gives (ε,δ)-guarantees independent of p.
**Smallest Rust-first experiment.** `enc-sha2` window extractor + projection list; Rust driver invoking ApproxMC via FFI; compare with 2^{28}-sample Monte Carlo on windows with p ≥ 2^{−20} (positive control: must agree within ε).
**Baseline and controls.** Positive control: single-addition windows vs Lipmaa–Moriai exact formula (must match exactly with exact counter). Negative (UNSAT) control: window with impossible signed difference (count = 0 reported by exact counter and ApproxMC). Baseline: Monte Carlo.
**Support gate.** Agreement with controls; ≥30% windows with ≥2^{±2} deviation.
**Kill criterion.** Exact counting infeasible beyond w=2 and ApproxMC error bars exceed 2^{±1.5} at w=3 after 48 h/window.
**Resource limit.** 16 cores × 1 week.
**Certificate.** Exact counts: no standard certificate; replicate with two independent counters (GANAK and sharpSAT-TD) and pin seeds; ApproxMC: record all XOR hash seeds for replay.
**Proof obligations.** Projection set equals the set of input degrees of freedom (otherwise counts are inflated by auxiliary variables); encoder correctness as in L1.

---

### L4 — Cube-and-conquer with lookahead splitting for first-block SHA-1/MD5 conforming-pair search

**Mechanism / stage replaced.** Replaces the message-modification/neutral-bit stage with a march-style lookahead cube generator over the dense early-step conditions, followed by CDCL (CaDiCaL/Kissat) on each cube, with proof-producing merge. Targets the regime where many cubes are quickly refuted and a small fraction contain solutions — exactly the structure of conforming-pair search where early-step conditions prune. [pcc:unverified]
**Prior-art boundary.** Mironov–Zhang 2006 (SAT on MD4/MD5 given Wang trails), Nossum 2012 (SHA-1 reduced preimages); cube-and-conquer has been applied to combinatorial problems, not to hash conforming-pair search to my knowledge `[verify]`.
**Hypothesis.** On 24–28-step SHA-1 instances given a published characteristic, cube-and-conquer (lookahead cutoff tuned to ~2^{10}–2^{14} cubes) achieves ≥3× lower core-seconds-to-first-solution than plain CDCL across 20 seeds, and the cube refutation profile predicts total cost within 2×.
**Size.** SHA-1: C ≈ 2.0k/step + 24.6k expansion (80-step), V ≈ 350/step + 2k; two instances for collision at 28 steps: V ≈ 24k, C ≈ 130k. Cube tree size as above; per-cube learned-clause reuse via assumptions (IPASIR) is a variant arm.
**Why structure can beat baseline.** Lookahead picks splitting variables that maximize propagation, which on hash instances correlates with high-condition-density bits; CDCL alone chooses by VSIDS/VMTF, which has no global view. Baseline is dedicated neutral-bit search (Stevens), which already exploits this — the matched algebraic baseline.
**Smallest Rust-first experiment.** `enc-sha1`, cube generator in Rust (simple lookahead: pick variable maximizing min(propagations on both polarities), depth cutoff), cubes solved by Kissat; compare to CaDiCaL single-run and to an incremental-assumptions arm.
**Baseline and controls.** SAT control: 20-step instance with known conforming pair. UNSAT control: 24-step instance under a characteristic plus a contradictory condition; all cubes must be UNSAT and the merged DRAT (per-cube proofs + cube tautology) must check with drat-trim/cake_lpr.
**Support gate.** ≥3× core-seconds improvement at 26–28 steps; prediction error ≤2×.
**Kill criterion.** No improvement at 28 steps or cube generation dominates cost.
**Resource limit.** 64 cores × 1 week.
**Certificate.** SAT: pair verified by RustCrypto `sha1` reduced-step fork; UNSAT: merged proof checked.
**Proof obligations.** Cube cover completeness (the disjunction of cubes is a tautology — emit as a checked clause set); encoder correctness.

---

### L5 — Certified differential trail-weight lower bounds for Keccak-f / Ascon via core-guided MaxSAT with VeriPB proofs

**Mechanism / stage replaced.** Replaces "trust the MILP/SAT solver's optimum" with core-guided MaxSAT (RC2-style, or incremental SAT with totalizer bounds) producing (a) an optimal trail (SAT witness) and (b) a **checkable optimality certificate** (VeriPB cutting-planes proof covering the cardinality encoding and the SAT refutations below the bound).
**Prior-art boundary.** Erlacher–Mendel–Eichlseder ToSC 2022 (Ascon bounds via SAT), Mella–Daemen–Van Assche 2017 (Keccak dedicated tree search), Guo–Liu–Song–Tu 2022 (Keccak collision trails via SAT with cardinality). Certified bounds via VeriPB for cipher trails are, to my knowledge, unpublished `[verify]`.
**Hypothesis.** 2-round Keccak-f[1600] minimum weight 8 and 3-round minimum weight 32 can be certified end-to-end (proof checked by VeriPB/CakePB) with proof size ≤ 50 GB; Ascon 3-round bounds (known from ToSC 2022) likewise ≤ 200 GB `[pcc:unverified]`.
**Size.** Keccak trail-core model: differences through θ (XOR-linear), χ activity: per active row, weight contribution encoded via unary weight bits (weights 2,3,4 per S-box row in Keccak χ) — 320 rows × ~8 clauses + weight variables; 3 rounds: V ≈ 3·(1600 + 320·4) ≈ 8.6k, C ≈ 3·(12.8k + 320·12) ≈ 50k; totalizer for Σ weights ≤ w: O(n log n) ≈ 320·3·log ≈ 15k clauses. Core-guided MaxSAT performs ≤ w iterations of UNSAT-core extraction.
**Why structure can beat baseline.** Baseline is Mella et al.'s dedicated search (which has no machine-checkable certificate) and plain incremental SAT; core-guided MaxSAT reuses cores across bound increments and exploits that most weight mass is in few rows.
**Smallest Rust-first experiment.** `enc-keccak` trail-core model for Keccak-f[200]/[400] (known small bounds via KeccakTools), MaxSAT via rustsat RC2 `[verify rustsat has RC2]` with VeriPB logging (CaDiCaL/Kissat proof → VeriPB via `drat`-to-PB translation, or Pumpkin natively `[verify]`); verify bound against KeccakTools.
**Baseline and controls.** SAT control: known 3-round trail of weight 32 (witness must be accepted). UNSAT control: weight bound w−1 for 2 rounds (w=8) must be UNSAT with checked proof. Baseline: plain incremental SAT with totalizer and no certificate; Mella et al. numbers.
**Support gate.** Verified 3-round Keccak-f[1600] bound with proof checked by a verified checker; proof size within limit.
**Kill criterion.** Proof >1 TB for 3 rounds, or VeriPB check >10× solve time.
**Resource limit.** 32 cores × 2 weeks; 2 TB storage.
**Certificate.** VeriPB proof + checker verdict; trail witness replayed through a Rust implementation of θ/ρ/π/χ difference propagation (deterministic, no probability).
**Proof obligations.** Totalizer/cardinality encoding soundness (certified via Gocht et al. SAT 2022 CNF-translation technique); difference-propagation model equals the Keccak χ DDT weight table (property test over all 32 row inputs).

---

### L6 — ML-KEM: exact integer inference (CP-SAT/ILP) over noisy decryption-failure / fault inequalities vs belief propagation

**Mechanism / stage replaced.** Fault-enabled CCA and decryption-failure attacks yield inequalities Σ_i a_i s_i + Σ_j b_j e_j ≷ θ over the secret (s, e) with small coefficients, some fraction of responses erroneous. Belief propagation (Hermelink et al. TCHES 2023; Delvaux 2022) is the current inference stage. Replace with weighted CP-SAT/ILP maximizing the number of satisfied inequalities under domain constraints s_i, e_j ∈ [−η, η], then hand residual uncertainty to lattice reduction (DDGR20 hints).
**Prior-art boundary.** Shen et al. TCHES 2023 (majority voting under imperfect oracles) `[verify]`; Hermelink et al. 2023 (BP + lattice). Exact combinatorial inference via LCG/ILP for this problem is, to my knowledge, unpublished `[verify]`.
**Hypothesis.** At oracle error rate 15%, CP-SAT recovers ML-KEM-512 keys from ≥25% fewer inequalities than BP at equal success probability (≥90%), with wall time ≤ 24 h on 32 cores `[pcc:unverified]`.
**Size.** Unknowns: 2·k·256 integers (ML-KEM-512: 1024) with domain size 2η+1 (5–7). Each inequality is dense (≈1024 terms, coefficients from ciphertext noise, |coef| ≤ ~5). m inequalities, m ≈ 2k–8k. CP-SAT: 1024 int vars, m linear constraints, m Boolean soft indicators (reified ≤). Pure-CNF (MaxSAT) encoding is infeasible: a sequential weight counter for a 1024-term, coefficient-5 sum needs ≈ 1024 × 5·1024 ≈ 5·10^6 clauses per inequality ⇒ ~10^{10} clauses — this is the explicit reason to use native-PB solvers (CP-SAT/Gurobi/RoundingSat) rather than SAT.
**Why structure can beat baseline.** BP is approximate on loopy dense graphs; exact ML inference exploits integrality and the tiny domain; LP relaxation + LCG explanations provide global reasoning per constraint. Matched baseline: BP with the same inequality set; secondary: lattice-only with hints.
**Smallest Rust-first experiment.** Simulator in Rust for ML-KEM-like toy (n=64, k=1, η=2) generating inequalities with controllable error; CP-SAT via FFI (or Pumpkin); BP reimplemented in Rust from Hermelink et al.'s description; sweep m and error rate; measure recovery probability.
**Baseline and controls.** Positive control: error-free inequalities, m = 1.2× information bound → unique solution. UNSAT control: inject contradictory inequality set with zero soft weight tolerance → infeasible (CP-SAT) and, for the toy at n=16, a VeriPB/LRAT-checked infeasibility via a PB-to-CNF translation.
**Support gate.** ≥25% query reduction at n=256, k=2 simulation.
**Kill criterion.** CP-SAT fails to converge within 24 h at n=256 for m where BP succeeds, or query reduction <10%.
**Resource limit.** 32 cores × 2 weeks; Gurobi license optional (report both).
**Certificate.** Recovered key replayed against public key via `ml-kem` crate (t = As + e check); instance seeds recorded.
**Proof obligations.** Inequality generation model equals the actual decryption-failure condition (differentially tested against reference decryption with faulted ciphertexts at n=256).

---

### L7 — ML-DSA: integer sparse-equation key recovery (CP-SAT/ILP) from faulty or leaky y, with uniqueness certificates

**Mechanism / stage replaced.** Loop-abort or zeroing faults on y expose, for faulted coefficient positions i of polynomial j, exact integer equations Σ_t c_t · s1_{j,i−t}·(±1) = z_{j,i} (39/49/60 signed terms, no modular wrap since |sum| ≤ τη = β < q/2). Replace lattice embedding (and the ILP of Ulitzsch et al.) with CP-SAT exploiting domain [−η, η] exactly, extended to **inequality** variants when y is only bounded (|y_i| ≤ B known from a side channel) and to the hedged (randomized) signing mode where DFA fails.
**Prior-art boundary.** Ulitzsch et al. TCHES 2023 showed ILP beats lattice for loop-abort equations `[verify]`; novelty here: (a) CP-SAT vs ILP vs lattice head-to-head with ECDFs, (b) inequality variants, (c) machine-checked uniqueness (VeriPB from Pumpkin or PB-to-CNF+LRAT) for m below n.
**Hypothesis.** Per-polynomial unique recovery of s1 (ML-DSA-44) from m ≈ 100–120 exact equations (information bound ≈ 256·log2(5)/log2(157) ≈ 82) in ≤1 h/polynomial, versus lattice embedding needing m ≥ ~180 `[pcc:unverified]`.
**Size.** Unknowns 256 per polynomial, domain 5 (η=2). Equations m, each 39 terms. CP-SAT: 256 ints, m linear equalities — tiny model; hardness is in branching. Pure CNF alternative: per equation a totalizer over 39·(2 bits) unary inputs ≈ 3–5k clauses ⇒ m=120: ≈ 0.6M clauses — feasible, enabling CaDiCaL+LRAT uniqueness proofs (add "≠ known solution" clause → UNSAT proof).
**Why structure can beat baseline.** Lattice methods ignore exact integrality below the unique-SVP threshold; branch-and-bound with LP relaxation on a {−2..2}^256 box with sparse equalities propagates hard.
**Smallest Rust-first experiment.** Rust ML-DSA-44 keygen/sign (or `pqcrypto`), fault simulator zeroing y coefficients with success rate p ∈ {1, 0.9}; CP-SAT/HiGHS via FFI; CNF arm via rustsat totalizers + CaDiCaL; sweep m.
**Baseline and controls.** Lattice baseline: BDD embedding solved with fplll BKZ (block 20–40). Positive control: m=256 independent equations → direct linear solve. UNSAT control: equations from two different keys mixed → infeasible with checked proof (CNF arm).
**Support gate.** m* (CP-SAT) ≤ 0.65·m* (lattice) at ≥90% success.
**Kill criterion.** CP-SAT no better than lattice at m ≤ 150, or >1 h per polynomial at m=120.
**Resource limit.** 8 cores × 3 days.
**Certificate.** Recovered s1 verified via t = A·s1 + s2 recomputation (s2 then recovered by rounding/`t1` check) through the reference implementation.
**Proof obligations.** No-wrap lemma (|c·s1 coefficient| ≤ β < q/2) stated and checked for each parameter set; uniqueness proof artifact for the CNF arm.

---

### L8 — HQC: minimum-weight decoding-failure patterns of the RM(1,7)⊗RS concatenated decoder via CP/SAT

**Mechanism / stage replaced.** Replaces random sampling / analytic DFR bounds with a constraint search for the **lowest-weight ciphertext error patterns** that cause the inner duplicated-RM MLD plus outer RS decoder to fail, giving exact worst-case structure relevant to reaction-style and chosen-ciphertext side-channel attacks and to the IND-CCA proof's DFR assumptions. [pcc:unverified]
**Prior-art boundary.** HQC DFR analysis is probabilistic (spec); Guo et al. TCHES 2022 and Goy et al. 2022 exploit decoder behavior via side channels; a constraint-based worst-case failure-pattern search is, to my knowledge, unpublished `[verify]`.
**Hypothesis.** The minimum error weight causing RM(1,7)-dup3 MLD inner failure on a block is computable exactly (expected ≈ half the duplicated-code minimum distance region) and the RS outer failure requires ≥ δ+1 inner failures, yielding a certified minimum total weight w_min; and for hqc-128, w_min is ≥ 10× below typical weights of honest noise — quantifying the gap exploited by "near-failure" ciphertext crafting.
**Size.** Inner block: 384 bits (3× RM(1,7) of length 128); MLD = argmax over 128 affine codewords of correlation; encode correlation comparisons via adder trees: 128 codewords × 384-bit Hamming agreement counts (each ≈ 384·(sorting network ~ n log² n ≈ 15k clauses) ≈ 2M clauses) — too large for CNF; use CP-SAT with integer sums (128 integer agreement counts, 1 max constraint, 384 Booleans, cardinality on error weight). Outer: RS[46, k] over GF(256): symbol failure indicators ≤ δ — pure cardinality over 46 Booleans.
**Why structure can beat baseline.** Baseline = exhaustive search over error patterns (C(384, w) for w ≈ 60–90 is astronomically large) or Monte Carlo (never finds minimum). CP with integer sums and symmetry breaking (RM automorphism group AGL(7,2)) prunes massively.
**Smallest Rust-first experiment.** Rust RM(1,7) MLD (bit-sliced) + CP-SAT model for a single inner block: minimize weight subject to "decoded codeword ≠ sent codeword"; verify every found pattern by running the real decoder (reference HQC code via `pqcrypto` or a Rust port).
**Baseline and controls.** Positive control: weight ≥ d/2 patterns known to fail (single-codeword flip). UNSAT control: weight ≤ ⌊(d−1)/2⌋ of the duplicated code must be infeasible (unique decoding guarantee) — CP-SAT infeasibility cross-checked by a CNF arm with LRAT (small since weight bound is low).
**Support gate.** Exact w_min for the inner block certified; symmetric reduction gives ≥100× speedup over naive CP.
**Kill criterion.** CP-SAT cannot prove optimality for the inner block within 48 h.
**Resource limit.** 16 cores × 1 week.
**Certificate.** Failure patterns replayed on the reference decoder (deterministic); infeasibility certificates for lower bounds.
**Proof obligations.** CP model of MLD equals the reference's tie-breaking rule (test on 10^6 random blocks); the outer failure rule equals the RS decoder's actual radius.

---

### L9 — SLH-DSA/XMSS: scaling law of SAT second-preimage/preimage on reduced-round SHA-256 with fixed ADRS prefix (calibration lead)

**Mechanism / stage replaced.** Replaces untested intuition ("the fixed 256-bit public-seed/ADRS prefix and n=128-bit truncation do not help structured attacks") with a measured scaling law: SAT preimage/second-preimage on SHA-256 reduced to r rounds, with the exact SLH-DSA-SHA2-128 input layout (PK.seed padded block precomputed, ADRS prefix), target = 128-bit truncated output. [pcc:unverified]
**Prior-art boundary.** SAT preimage scaling studies exist for generic reduced SHA-256 (Nejati et al. 2017); none use the SLH-DSA layout or the multi-target setting (many chain nodes as targets) `[verify]`.
**Hypothesis.** The measured exponent c in T(r, k) ≈ 2^{c·k} (k = free message bits) for r ≤ 24 rounds is ≥0.9, i.e., no evidence that the fixed-prefix structure reduces security; the multi-target variant (t targets as a disjunction) gives at most the generic factor t.
**Size.** As L1, single instance: r steps + expansion; disjunctive multi-target output constraint adds 128·t clauses with t selector variables.
**Why this matters.** A null result here is the *expected* outcome and provides the calibration curve for all hash leads; a non-null result (c < 0.8 at r ≥ 20) would be a significant finding requiring immediate escalation.
**Smallest Rust-first experiment.** `enc-sha2` with SLH-DSA layout; r ∈ {16, 18, 20, 22, 24}, k ∈ {20..34}; Kissat one-shot; 10 seeds; fit c.
**Baseline and controls.** Baseline: brute force in Rust (bit-sliced reduced SHA-256), measured CE on the same machine. Positive control: k=16 solved instantly. UNSAT control: target output inconsistent with r=1 (direct contradiction) with LRAT proof.
**Support gate.** Clean fit (R² ≥ 0.95) of c with CIs; multi-target factor ≤ t.
**Kill criterion.** None (calibration always informative); escalation trigger: c < 0.8 with CI excluding 0.9 at r ≥ 20.
**Resource limit.** 16 cores × 1 week.
**Certificate.** Preimages verified against RustCrypto `sha2` reduced-round fork; CE measurement logged.
**Proof obligations.** Encoder layout equals FIPS 205 §10 SHA2 instantiation (test against a reference SLH-DSA implementation on full rounds).

---

### L10 — MD5/SHA-1 near-collision block search with incremental assumptions over the chosen-prefix difference set

**Mechanism / stage replaced.** Chosen-prefix attacks need many near-collision blocks, each cancelling one of a set of allowed chaining-value differences (Stevens et al. 2009; Leurent–Peyrin 2019 use graph-based planning over difference sets). Replace per-block independent searches with a single incremental SAT session: the compression function CNF is loaded once; each candidate (input difference, output difference) pair is a set of assumptions; learned clauses about the compression function persist across targets.
**Prior-art boundary.** HashClash and Leurent–Peyrin's tooling are dedicated; incremental SAT with assumption sharing for near-collision blocks is unpublished to my knowledge `[verify]`.
**Hypothesis.** Amortized core-seconds per near-collision block for 40-step MD5 (toy; full MD5 has 64) is ≥3× lower in incremental mode than one-shot; on full MD5 the approach remains ≥10× slower than HashClash (expected negative on full rounds — stated to avoid overclaiming) `[pcc:unverified]`.
**Size.** MD5 single-instance: C ≈ 2.0k/step, V ≈ 300/step; two instances at 64 steps + differences: V ≈ 40k, C ≈ 260k; assumptions: 128 (input difference) + 128 (output difference) literals per target; with s targets, learned-clause database grows but instance size is constant.
**Why structure can beat baseline.** Learned clauses capture generic carry-propagation facts reusable across targets; one-shot search re-derives them.
**Smallest Rust-first experiment.** `enc-md5` reduced to 32–40 steps; CaDiCaL via rustsat incremental API; 50 targets drawn from a difference set used in published MD5 chosen-prefix attacks (as a plausible distribution); compare amortized vs one-shot.
**Baseline and controls.** One-shot Kissat; HashClash (full-round) as reference point for the negative expectation. SAT control: target difference pair known satisfiable (from a published near-collision block). UNSAT control: impossible output difference under the step function's last-step structure, proof checked.
**Support gate.** ≥3× amortized improvement at 40 steps across 50 targets.
**Kill criterion.** <1.5× at 40 steps.
**Resource limit.** 16 cores × 1 week.
**Certificate.** Blocks verified by RustCrypto `md-5` reduced-step fork.
**Proof obligations.** Assumption semantics (assumption-failed vs UNSAT) handled correctly; encoder correctness.

---

### L11 — Finite-field SMT (cvc5 FF) for Z_q-linear key equations with small-range side constraints (expected-negative, fast-kill)

**Mechanism / stage replaced.** Tests whether cvc5's finite-field theory (Gröbner-based, prime fields) with Boolean range decomposition can handle ML-KEM/ML-DSA key equations augmented with structured hints better than bit-blasting (Bitwuzla/Z3) and than lattice/ILP — specifically in the regime of L7 (sparse exact equations). [pcc:unverified]
**Prior-art boundary.** Ozdemir et al. CAV 2023/2024 target ZK circuit verification; application to lattice-scheme hint problems is untested `[verify]`.
**Hypothesis (negative expected).** FF reasoning reduces to linear algebra plus Boolean range constraints and will not beat CP-SAT (L7) or bit-blasting; the lead exists to document this with numbers and to kill the recurring suggestion.
**Size.** Theory: 256 FF variables per polynomial; m linear equations (39 terms); range constraints: s = b0 + 2b1 − 2b2 − b3 type decompositions with b_i² = b_i (4 quadratic constraints per variable) ⇒ 1024 Boolean-valued FF variables per polynomial. Bit-blasting alternative: 12-bit mod-q arithmetic per equation ≈ 39 × 14·12 + reduction ≈ 7k clauses/equation.
**Smallest Rust-first experiment.** SMT-LIB2 generator in Rust (`enc-mldsa` emits `(declare-sort FF)`-style cvc5 syntax `[verify syntax]`); run cvc5 FF, Bitwuzla, Z3 on m ∈ {90, 120, 256}, n=64 toy and n=256.
**Baseline and controls.** CP-SAT from L7. Positive control: m=n (unique linear solution). UNSAT control: inconsistent equations (cvc5 should produce a proof; check Alethe/LFSC output `[verify]`).
**Support gate.** cvc5 within 2× of CP-SAT at n=256, m=120.
**Kill criterion.** >10× slower or timeout (6 h) at n=256, m=120 — expected; document and close.
**Resource limit.** 4 cores × 2 days.
**Certificate.** Model replay as L7.
**Proof obligations.** Range decomposition exactness.

---

### L12 — Encoding selection by pre-registered scaling-law extrapolation (methodological lead, cross-scheme)

**Mechanism / stage replaced.** Replaces "pick the encoding that wins on our benchmark set" with a protocol: (1) define an instance **generator family** parameterized by (rounds r, free bits k, seed); (2) split seeds into tuning and reporting sets *before* experiments; (3) for each encoding/solver pair fit log₂ T = a + c·k + d·r on the tuning set using ≥5 values of k and ≥3 of r; (4) rank by extrapolated cost at a pre-registered target (r*, k*) with bootstrap CIs; (5) confirm on the reporting set at the two largest feasible (r, k); (6) report ECDFs and heavy-tail indices, not best-of-N.
**Prior-art boundary.** SAT-competition methodology (PAR-2, timeouts) and algorithm-configuration (SMAC/ParamILS) exist; pre-registered extrapolation for cryptanalytic encodings is, to my knowledge, unpublished `[verify]`.
**Hypothesis.** Rankings by extrapolated c differ from rankings by raw median at small instances in ≥30% of (scheme, encoding) comparisons — i.e., raw-median selection overfits.
**Encoding arms to compare (minimum):** XOR3 direct (8 clauses) vs chained XOR2; ripple-carry vs carry-lookahead adders; Tseitin vs native XOR (CMS); with/without BVE; signed-difference (2-bit per pair) vs plain pair encodings for differential instances; cardinality by totalizer vs sequential counter vs native PB.
**Smallest Rust-first experiment.** Implement the protocol in `bench`; apply to L9's SHA-256 instances and L2's Keccak instances.
**Controls.** Synthetic instance family with known exact exponent (e.g., random k-bit preimage of a toy permutation) must yield c=1±0.05.
**Support gate / kill.** Support: measurable divergence between raw and extrapolated rankings; kill: none (methodology), but if the fit is never stable (CI width > 0.2 on c) the protocol is reported as inconclusive.
**Resource limit.** Shared with L2/L9.
**Certificate.** Pre-registration document hash committed before runs; all run metadata in the §6 schema.

---

### L13 — Parallel-portfolio cost accounting and heavy-tail-aware restarts for satisfiable crypto instances (cross-scheme)

**Mechanism / stage replaced.** Replaces wall-time reporting with a cost-to-success model: for a satisfiable instance family with runtime distribution F, the optimal fixed-cutoff restart cost is E* = min_t t / F(t) (Luby et al. 1993); portfolios of p independent seeds have cost p·E_p where E_p follows order statistics. The lead measures F per family and determines whether CE-cost-to-success favors many short independent runs (brute-force-like) or few long runs — the quantity that must be compared to brute force.
**Prior-art boundary.** Heavy tails in SAT runtimes are classic (Gomes, Selman, Crato, Kautz 2000); applying the cost-to-success accounting systematically in cryptanalytic claims is rare.
**Hypothesis.** For L1/L4/L10 instance families, E* is ≥3× below the median runtime, and claims using median understate attack cost by that factor in the other direction for UNSAT-heavy families.
**Smallest Rust-first experiment.** `bench` runs 100 seeds × 3 families with 4 cutoffs; compute F, E*, and E_p for p ∈ {1, 8, 64}.
**Controls.** Synthetic exponential-runtime family (E* = median·ln2 ratio known).
**Support gate / kill.** Support: measured E* ratios with CIs; kill: none (methodology).
**Certificate.** All raw runtimes and seeds in schema.

---

## 6. Encoding selection without benchmark overfitting; benchmark metadata schema

**Selection rules (binding for all leads):**
1. Generators, not fixed instance files: every instance is (scheme, variant, r, k, seed, encoding-id); tuning seeds ∈ [0, 999], reporting seeds ∈ [1000, 1999], never crossed.
2. Pre-registered target (r*, k*) and acceptance thresholds committed (hash) before any run.
3. Fit scaling exponents with bootstrap CIs; report both raw ECDF statistics and extrapolations; never report best-of-N.
4. Declared timeouts; PAR-2-style penalties stated; runs that time out are data, not discarded.
5. Positive and negative controls run under identical configuration in every batch.
6. CE conversion measured in the same batch on the same hardware (throughput of the primitive's reference implementation, bit-sliced if available, and the best GPU figure if the claim concerns brute force).
7. Solver pins: name, version, git commit, compiler, flags, seed, thread count; portfolios record per-thread seeds and sharing settings; results are treated as samples, not reproducible runs — reproducibility is provided by certificates (model replay; proof check), not by re-running.

**Schema (TOML; one record per run):**

```toml
[instance]
id = "sha2-sfs-r33-k0-s1042"            # scheme-attack-rounds-freebits-seed
scheme = "SHA-256"                       # SHA-256 | Keccak-f[1600] | ML-KEM-512 | ...
attack = "semi-free-start-collision"     # collision|preimage|second-preimage|forgery|key-recovery|bound|count
rounds = 33
free_bits = 0
seed = 1042
seed_set = "reporting"                   # tuning | reporting
encoding_id = "sha2.v3.xor3direct.ripple.signeddiff"
generator_commit = "git:cryptosat@<sha>"
cnf_sha256 = "<hex>"
vars = 70214
clauses = 421884
xor_constraints = 0
cardinality_encoding = "none"            # totalizer | seqcounter | native-pb
theory = "none"                          # QF_BV | FF | CP-int
pb_constraints = 0

[controls]
positive_control_id = "sha2-sfs-r24-known-pair"
negative_control_id = "sha2-sfs-r24-contradiction"
controls_passed = true

[solver]
name = "cadical"
version = "2.0.0"
commit = "<sha>"
build_flags = "-O3"
options = "--lrat=true"
propagator = "carrydiff-v1"              # or "none"
threads = 1
seeds = [1042]
portfolio_sharing = "none"

[hardware]
cpu = "..."
cores_used = 1
ram_gb = 256
gpu = "none"

[result]
status = "SAT"                           # SAT|UNSAT|UNKNOWN|OPTIMUM|COUNT
wall_seconds = 7312.4
cpu_seconds = 7298.1
peak_rss_mb = 1840
conflicts = 48213991
decisions = 61209334
objective = 0
count_estimate = 0.0
count_epsilon_delta = [0.0, 0.0]

[certificate]
model_sha256 = "<hex>"
model_replay = "rustcrypto-sha2-reduced@<sha>: OK"
proof_format = "LRAT"
proof_bytes = 0
checker = "cake_lpr@<sha>"
checker_verdict = "n/a"

[cost]
primitive_throughput_per_core_per_s = 2.4e7
ce_equivalent_log2 = 37.4
baseline_log2 = 44.0                     # matched baseline for this instance in same units
baseline_kind = "brute-force-cpu"        # brute-force-cpu|brute-force-gpu|dedicated-tool|lattice|isd|bp
notes = "[pcc:unverified] ..."
```

---

## 7. Prioritized next actions

| Priority | Action | Lead(s) | Why first | Effort |
|---|---|---|---|---|
| 1 | Build `cnf-core` + `enc-sha2`/`enc-keccak` with differential-test harness against RustCrypto; implement §6 schema and CE measurement | all | Everything depends on certified encoders | 3–4 weeks |
| 2 | Run L9 calibration (SHA-256 scaling law) and L12 protocol on it | L9, L12 | Establishes baseline exponents and methodology before any novelty claim | 1 week compute |
| 3 | L7 ML-DSA CP-SAT vs lattice vs CNF+LRAT | L7 | Highest expected value-per-cost; clean certificates; direct relevance to FIPS 204 implementations | 2 weeks |
| 4 | L5 certified Keccak bounds (small lane sizes first) | L5 | Produces first machine-checked trail-bound artifacts; moderate risk | 3 weeks |
| 5 | L1 propagator vs plain CNF at 31–33 steps | L1 | Highest potential record impact but needs propagator engineering | 6–8 weeks |
| 6 | L6 ML-KEM inequality inference at toy size | L6 | Tests whether exact inference beats BP; informs SCA countermeasure evaluation | 3 weeks |
| 7 | L3 counting windows, L2 Keccak preimage trade-off | L3, L2 | Medium risk; feed into trail search | 3 weeks each |
| 8 | L4, L10, L13 | — | Lower marginal novelty; run after infrastructure matures | 2 weeks each |
| 9 | L8 HQC failure patterns | L8 | Valuable but depends on 2025+ spec stability (verify first) | 3 weeks |
| 10 | L11 cvc5 FF fast-kill | L11 | Cheap; closes a recurring question | 2 days |

---

## 8. Post-cutoff verification required (2025-03 → 2026-12)

Exact queries and primary sources to check before any of the above is reported externally:

1. **"New Records in Collision Attacks on SHA-2" Li, Liu, Wang (EUROCRYPT 2024)** — confirm exact step counts/complexities; search IACR ePrint and EUROCRYPT/CRYPTO/ASIACRYPT 2025–2026 proceedings and ToSC 2025–2026 for "SHA-256 collision 32 steps", "SHA-512 collision", "semi-free-start 40 steps". Source: iacr.org/cryptodb, eprint.iacr.org. [pcc:unverified]
2. **Alamgir, Nejati, Bright, "SHA-256 collision attack with programmatic SAT"** — confirm venue/arXiv ID and step count; check for 2025 follow-ups ("programmatic SAT SHA-256 39 steps").
3. **Keccak/SHA-3**: query "6-round SHA-3 collision", "Keccak preimage 4 rounds 2025", "conditional internal differential SHA-3" at ePrint/ToSC 2025–2026; verify Guo–Liu–Song–Tu 2022 variant list.
4. **SAT Competition 2025 and 2026 results** (satcompetition.github.io): main-track winners, LRAT support in Kissat 4.x, CaDiCaL 2.x changes to IPASIR-UP.
5. **CryptoMiniSat proof logging with Gauss–Jordan** (github.com/msoos/cryptominisat releases 2025–2026): FRAT/VeriPB status.
6. **cvc5 finite-field theory** updates (cvc5.github.io; CAV/FMCAD 2025–2026).
7. **Pumpkin CP solver** (github.com/ConSol-Lab/pumpkin): proof-logging status, Rust API stability. **rustsat** crate: supported solvers/encodings.
8. **MaxSAT Evaluation 2025/2026** certified tracks and VeriPB/CakePB versions.
9. **NIST**: FIPS 206 (FN-DSA) status; HQC draft standard (query "NIST HQC draft FIPS 2026"); SP 800-227 (KEM guidance) final; SP 800-131A Rev. 3 and SHA-1 retirement timeline; any FIPS 203/204/205 errata.
10. **HQC specification 2025 revision**: parameter changes, IND-CCA proof fix details (pqc-hqc.org; NIST IR 8545).
11. **Lattice**: lattice-estimator changelog 2025–2026 on dual-attack models; new sieving/SVP challenge records (latticechallenge.org); any claimed quantum lattice algorithms post-Chen (and their status).
12. **Decoding**: decodingchallenge.org records 2025–2026; "ISD with hints" follow-ups; new HQC SCA papers (TCHES 2025–2026).
13. **ML-KEM/ML-DSA implementation attacks**: TCHES 2025–2026 PC-oracle, fault, KyberSlash-class timing results; libcrux/formally verified implementations status.
14. **SLH-DSA/XMSS**: TCHES/PQCrypto 2025–2026 fault/SCA results on FIPS 205 implementations; any multi-target security analysis updates.
15. **Model counting competition 2025/2026** results (ApproxMC/GANAK versions).
16. **Ducas–Pulles / MATZOV dispute** resolution papers (CRYPTO/EC 2025–2026).

---

## 9. Sources checked (from memory; not browsed)

Status key: E = established in my knowledge; V = needs verification of a stated detail.

- RFC 1321 (MD5) — E. FIPS 180-4 (SHA-1/SHA-2) — E. FIPS 202 (SHA-3) — E. FIPS 203/204/205 (Aug 2024) — E; parameter minutiae V. RFC 8391 (XMSS), SP 800-208 — E.
- Wang–Yu EC 2005; Stevens–Lenstra–de Weger EC 2007; Stevens et al. CRYPTO 2009; Sasaki–Aoki EC 2009 — E.
- Stevens et al. CRYPTO 2017 (SHAttered); Leurent–Peyrin EC 2019 and USENIX Security 2020; Stevens–Karpman–Peyrin EC 2016; Karpman–Peyrin–Stevens CRYPTO 2015 — E. Espitau–Fouque–Karpman CRYPTO 2015; Knellwolf–Khovratovich CRYPTO 2012 — E (numbers V).
- De Cannière–Rechberger ASIACRYPT 2006; Mendel–Nad–Schläffer ASIACRYPT 2011, EC 2013; Dobraunig–Eichlseder–Mendel ASIACRYPT 2015; Khovratovich–Rechberger–Savelieva FSE 2012 — E (numbers V). Li–Liu–Wang EC 2024 — V. Alamgir–Nejati–Bright 2024 — V.
- Dinur–Dunkelman–Shamir FSE 2012/2013; Song–Liao–Guo CRYPTO 2017; Guo et al. JoC 2020; Huang et al. ToSC 2022; Guo–Liu–Song–Tu ASIACRYPT 2022; Zhang–Hou–Liu EC 2023; Guo–Liu–Song ASIACRYPT 2016; Li–Sun EC 2019; Liu–Isobe–Meier–Yang ACISP 2021; Qin et al. EC 2023; Daemen–Van Assche FSE 2012; Mella–Daemen–Van Assche ToSC 2017; Morawiecki–Srebrny IPL 2013 — E/V as marked.
- Mironov–Zhang SAT 2006; De–Kumarasubramanian–Venkatesan 2007; Nejati et al. VSTTE 2017; Nossum 2012 — E/V.
- Soos–Nohl–Castelluccia SAT 2009; Han–Jiang CAV 2012; Laitinen et al. SAT 2012; Choo et al. DATE 2019 (Bosphorus); Nieuwenhuis–Oliveras–Tinelli JACM 2006; Z3 TACAS 2008; cvc5 TACAS 2022; Bitwuzla CAV 2023; Ozdemir et al. CAV 2023 (+ CAV 2024 follow-up V); Fazekas et al. SAT 2023 (IPASIR-UP); Biere et al. CAV 2024 (CaDiCaL 2.0); Balyo et al. 2016 (IPASIR); Heule–Kullmann–Wieringa–Biere HVC 2011; Heule–Kullmann–Marek SAT 2016; Cai–Zhang SAT 2021; Wetzler–Heule–Hunt SAT 2014; Cruz-Filipe et al. CADE 2017; Baek–Carneiro–Heule TACAS 2021; Tan–Heule–Myreen TACAS 2021; Pollitt–Fleury–Biere SAT 2023; Philipp–Rebola-Pardo JELIA 2016; Gocht–Nordström AAAI 2021; Gocht et al. SAT 2022; Chakraborty–Meel–Vardi (ApproxMC); Sharma et al. IJCAI 2019 (GANAK); Korhonen–Järvisalo SAT 2021; Ignatiev et al. SAT 2018 (PySAT/RC2); Gomes–Selman–Crato–Kautz 2000 — E.
- Mouha–Preneel ePrint 2013/328; Kölbl–Leander–Tiessen CRYPTO 2015; Sun–Wang–Wang ToSC 2021; Erlacher–Mendel–Eichlseder ToSC 2022; Gerault–Minier–Solnon CP 2016; Gerault et al. AIJ 2020; Mouha–Wang–Gu–Preneel 2011; Sun et al. ASIACRYPT 2014; Ankele–Kölbl SAC 2018; Hadipour–Eichlseder ACNS 2022; Ranea–Rijmen CASCADA (V) — E/V.
- Albrecht–Player–Scott 2015; Alkim et al. USENIX 2016 (core-SVP); Albrecht et al. EC 2019 (G6K); Ducas–Stevens–van Woerden EC 2021; MATZOV 2022; Ducas–Pulles CRYPTO 2023; Pouly–Shen EC 2024 (V); Albrecht et al. ASIACRYPT 2020; Chailloux–Loyer ASIACRYPT 2021; Chen ePrint 2024/555 retraction; Dachman-Soled et al. CRYPTO 2020 — E/V.
- Ravi et al. TCHES 2020; Rajendran et al. TCHES 2023; Pessl–Prokop TCHES 2021; Hermelink et al. TCHES 2023; Delvaux TCHES 2022; Shen et al. TCHES 2023 (V); KyberSlash 2024 (authors V); Bruinderink–Pessl TCHES 2018; Espitau et al. SAC 2016; Ulitzsch et al. TCHES 2023 (V) — E/V.
- Prange 1962; Stern 1989; Dumer 1991; MMT 2011; BJMM 2012; May–Ozerov 2015; Both–May 2018; Bernstein 2010; Kachigar–Tillich 2017; Esser–Bellini PKC 2022; Esser–May–Zweydinger EC 2022; Guo et al. TCHES 2022; Goy–Loiseau–Gaborit PQCrypto 2022; Schamberger et al. (venue V); Horlemann et al. 2021 (ISD with hints); NIST IR 8545 (V) — E/V.
- Hülsing–Rijneveld–Song PKC 2016; Bernstein et al. CCS 2019; Hülsing–Kudinov ASIACRYPT 2022; Castelnovi–Martinelli–Prest PQCrypto 2018; Genêt TCHES 2023; Kannwischer et al. COSADE 2018 — E.

All quantitative predictions in §5 are `[pcc:unverified]`; all "to my knowledge unpublished" novelty claims require an ePrint/DBLP search before use.
