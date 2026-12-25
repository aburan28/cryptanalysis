# SAT/SMT experiments for prime-field ECDLP — a kill-first design

Everything below is a proposal or recollection, **[pcc:unverified]**. Nothing was run or looked up; prior-art pointers are from memory and must be checked before citation.

## 0. Rules of evidence

**Targets.** (p,a,b,P,Q) derived by a published deterministic recipe (SHA-256 of `ecdlp-sat/v1/w/i`): p the largest prime below 2^w; (a,b) rejection-sampled until #E is prime (O(p) point counting for w≤28, PARI `ellcard` cross-checked by a second tool above); k from the same hash. The generator emits only (p,a,b,P,Q,n) and a commitment H(k‖salt). The solving harness never reads k; no information about k's range, weight or length enters any encoding except in labelled positive controls.

**Cost ledger** (one row per run): point-count/setup time; encode time; vars/clauses/XORs; solver wall/CPU; peak RSS; outcome class; certificate size and check time; failure cause; for relation pipelines: attempts, relations found, matrix size/rank, elimination time, descent attempts. Rho, BSGS and enumeration are logged on the same ledger (group ops and seconds, same machine). **Replay:** each row stores CNF SHA-256, solver binary hash/version, seed, command line; a script re-executes any row.

**Verification.** A second Rust crate sharing no code recomputes k·P and every relation; acceptance also requires a Lean-extracted checker (Λ0) to agree.

**Outcome taxonomy** (mandatory on every row):
- SAT-V: model verified externally. SAT-U: model fails verification ⇒ encoding bug, halt.
- UNSAT-C: LRAT certificate checked by cake_lpr or Lean's LRAT checker.
- UNSAT-U: solver says UNSAT, no checked certificate — a claim, never evidence.
- BOUNDED_UNKNOWN(B,R): conflict budget B or resource cap R exhausted — never evidence of nonexistence. Cells containing such rows have censored timings; fitted slopes are lower bounds.
- ERROR.

"No scalar/decomposition exists in the group" is a *derived* statement: UNSAT-C **plus** the completeness lemma (Λ2/Λ4) of that encoding. A timeout is never nonexistence; UNSAT-C without completeness is only "unsatisfiable encoding".

## 1. Component review

- **Field/point arithmetic as CNF.** w-bit vectors, canonical r<p; multiplication a·b=q·p+r with witness q (q·p is a constant multiplier). Affine addition via slope witness: λ(x₂−x₁)≡y₂−y₁, x₃≡λ²−x₁−x₂, y₃≡λ(x₁−x₃)−y₁ — no inversion gadget. Exceptional cases (x₁=x₂, infinity) get flag literals forced false, so completeness holds only for exception-free chains (exclusion probability ≈ steps/p, logged). Renes–Costello–Batina complete projective formulas remove the caveat at ~3× gadgets.
- **Semaev/PDP as CNF.** S₃ is quadratic per variable; S_{m+1} has degree 2^{m−1} per variable and bit-blasts badly for m≥3. The point-sum encoding (y_i²=x_i³+ax_i+b, chained affine additions) is lower degree and is the default; Semaev form is a comparison arm. Over F_p the only factor base free in CNF is a bit-prefix interval {x<2^l}; no algebraic factor base with cheap decomposition is known (Petit–Kosters–Messeng obstruction).
- **XOR-rich constraints.** In F_p encodings XOR appears only in adder sum bits; the carry network is F₂-nonlinear. Gauss–Jordan is expected useless here, unlike F_{2ⁿ} (F₂-bilinear multiplication, F₂-linear reduction; WDSat setting). Control, not lead.
- **Bit-blasting choices** (ripple vs Wallace, Barrett/Montgomery vs quotient witness, Tseitin vs direct): constant factors; logged, not leads.
- **Cardinality systems.** Hamming-weight factor bases (|x|_H≤h via totalizer) and positive controls (low-weight k). They change |F| and existence probability, not solver power.
- **Relation-matrix rank.** Elimination over Z/nZ; rank deficiency, duplicates and relations-to-full-rank logged so pipeline totals are honest.
- **CDCL/VSIDS, learned clauses.** Branching heuristics (VSIDS/VMTF) are constant-factor knobs. SAT beats enumeration only if one refutation covers many scalars — measurable via UNSAT-core size under assumptions and conflict reuse across incremental calls (L5).
- **SMT algebraic reasoning.** QF_NIA/MCSAT engines (Z3 nlsat, Yices MCSAT, cvc5 nl-ext) vs QF_BV; F4 Gröbner as external algebraic baseline. "Unknown" is BOUNDED_UNKNOWN.
- **Incremental solving / assumptions / UNSAT cores.** Cube the scalar space; cores reveal whether a refutation generalizes beyond the queried cube.
- **Proof certificates.** CaDiCaL (LRAT native) or Kissat (DRAT→LRAT via drat-trim), checked by cake_lpr. CryptoMiniSat with Gauss–Jordan may not emit checkable proofs → UNSAT-U.
- **Matched enumeration/rho.** r-adding rho with distinguished points, BSGS, plain enumeration in the same crate — the yardstick, not an afterthought.

## 2. Does solver engineering change relation-generation cost?

Index calculus costs ≈ (#relations)/P[success] × T_attempt + T_linalg + T_descent. For a factor base of ≈2^l points and m-term decompositions, P[success] ≈ 2^{lm}/(m!·2^w) (heuristic, uniform-sum assumption) is a combinatorial invariant of (F,m); no solver changes it. Solver engineering acts only on T_attempt, the time to decide one PDP instance. With ≈2^l relations needed and the target 2^{w/2} (rho), one needs T_attempt ≤ 2^{w/2−l}; at l≈w/m (P≈1) that is 2^{w(m−2)/(2m)}, versus enumeration 2^{l(m−1)}=2^{w(m−1)/m}. For m=2 the bar is O(1) per attempt; for m=3 it is 2^{w/6} against 2^{2w/3}. Hence solver engineering changes relation-generation cost **only if it changes the exponent of T_attempt relative to enumeration**; constant factors are irrelevant. L2 measures this exponent; L5 measures the analogue for direct search. Encoding size, XOR extraction and SMT engine choice are search-time constants unless they move these exponents. (Shoup's generic bound does not constrain SAT, which sees the representation; but no exploitable structure is known.)

## 3. Common infrastructure (Rust-first)

Crate `ecdlp-sat`: `field` (u128 Montgomery, p<2^63), `curve`, `gadgets` (Tseitin; optional native-XOR emission), `enc_direct`, `enc_pdp`, `baseline` (rho/BSGS/enum), `harness` (CaDiCaL/Kissat/CryptoMiniSat/Z3/Yices subprocesses; JSONL ledger; getrusage), `certs` (drat-trim, cake_lpr). Crate `ecdlp-verify`: independent. Lean project: **Λ0** verified checker k·P=Q against Mathlib's affine Weierstrass group; **Λ1** gadget soundness/completeness (mulmod/addmod/comparator; fixed w≤12 by `bv_decide`, general w by induction); **Λ2** chain soundness (model ⇒ Σk_iC_i=Q) and conditional completeness; **Λ3** cube cover; **Λ4** PDP soundness/completeness, including S_{m+1}=0 ⇒ a sign choice exists; **Λ5** the counting identity behind the existence heuristic (independence stays labelled heuristic).

**Encoding E0 (direct):** constants C_i=2^iP; start at public random offset R; chain (x_{i+1},y_{i+1}) = k_i ? (x_i,y_i)+C_i : (x_i,y_i) via muxes; final point = Q+R; assert k<n. Per step: 3 mulmod, ~5 addmod, 2 muxes; ≈50–80 w³ clauses with ripple-carry (≈0.3M at w=16, ≈1M at w=24, ≈2.5M at w=32).

**Control C0:** same circuit with p replaced by a random odd w-bit modulus and a,b,C_i by random strings; k planted by forward evaluation so SAT status matches. If real and C0 statistics are indistinguishable, the solver does circuit search and exploits no group structure.

## 4. Leads

### L1 — Direct E0 scaling vs rho/enumeration [pcc:unverified]
- **Encoding:** E0; arm (a) k<n (always SAT); arm (b) k<n/2 (≈50% UNSAT, variance-free full-search timing). Kissat and CaDiCaL (LRAT); VSIDS vs VMTF logged.
- **Plausibility/failure:** beating rho implausible; the deliverable is a measured exponent and a certified pipeline. Failures: SAT heavy tails (use medians, conflicts, arm (b)); exceptional-case exclusions (Λ2 caveat); UNSAT-C in arm (a) is a bug unless the exception log explains it.
- **Prior-art boundary:** toy SAT-ECDLP reports exist; none claims sub-generic scaling over F_p.
- **Experiment:** w∈{12,…,24}, 30 instances per w, both arms, C0 controls, and a labelled positive control (k of weight ≤4 with totalizer) confirming planted structure is found. Fit slope s of log₂(median conflicts) vs w; rho 0.5 and enumeration 1.0 measured on the same ledger.
- **Support:** s≤0.45 with 95% CI excluding 0.5 over ≥6 sizes, all models SAT-V, real≠C0. **Kill:** s≥0.5 or real≈C0.
- **Caps:** 1 CPU-h, 16 GB, 10⁸ conflicts per instance; ≤120 CPU-h total.
- **Replay/certs:** SAT-V via `ecdlp-verify`+Λ0; UNSAT-C (arm b) via LRAT/cake_lpr, proof size and check time logged as cost.
- **Lean:** Λ0, Λ1, Λ2 (soundness before any SAT-V counts; completeness before any UNSAT-C is read as "k≥n/2").

### L2 — PDP over F_p with interval factor base [pcc:unverified]
- **Encoding E1** (m∈{2,3}): x_i with l bits (upper bits absent), y_i with w bits, y_i²≡x_i³+ax_i+b, chained affine additions with slope witnesses, result R (constants); symmetry breaking x₁≤x₂≤…; y-signs free. Arm (b): Semaev S₃(x₁,x₂,x₃) = (x₁−x₂)²x₃² − 2[(x₁+x₂)(x₁x₂+a)+2b]x₃ + (x₁x₂−a)² − 4b(x₁+x₂), and S₄ as its resultant, bit-blasted. Choose l≈(w−1+log₂m!)/m so P[decomposable]≈½: half the instances are UNSAT by existence — the informative half.
- **Plausibility/failure:** low. Failures: S₄ blow-up; y-sign symmetry; ground truth needs exhaustive enumeration (w≤28); planted instances easier than random (measure both).
- **Prior-art boundary:** Semaev 2015; Petit–Kosters–Messeng 2016 (Gröbner, interval base over F_p: no gain over generic). CDCL against the explicit §2 bar is unmeasured.
- **Experiment:** w∈{16,…,28}, m∈{2,3}; per cell 40 random R with ground truth by enumeration plus 20 planted. Controls: (i) shifted interval {(x−s) mod p<2^l}, public random s (same size, different bit structure); (ii) Hamming-weight base of matched size (cardinality encoding); (iii) C0 scrambling. Measure the T_attempt exponent against l(m−1) (enumeration) and the §2 bar w(m−2)/(2m). Run the full toy pipeline: collect ≈2^l relations, eliminate over Z/nZ (rank, duplicates, relations-to-full-rank), descend Q+rP, compare total with rho.
- **Support:** T_attempt exponent < l(m−1) − 0.1w on ground-truth-UNSAT instances, consistent across w, with UNSAT-C and SAT-V throughout, and pipeline total < rho. **Kill:** exponent ≈ enumeration within CI, or total > rho at every w, or control (iii) indistinguishable.
- **Caps:** 30 min, 8 GB, 10⁸ conflicts per attempt; ≤200 CPU-h.
- **Replay/certs:** each relation SAT-V (independent m-point sum); per-attempt UNSAT-C certifies "no decomposition in E1", upgraded to "no decomposition" only via Λ4.
- **Lean:** Λ4, Λ5; final scalar via Λ0.

### L3 — XOR extraction and Gauss–Jordan: F_p vs F_{2ⁿ} control [pcc:unverified]
- **Encoding:** E0 with sum bits emitted as native XOR constraints and carries as majority clauses; arm (b) carry-save redundant representation to raise the F₂-linear fraction; control: same pipeline on a binary curve over F_{2^w}, where XOR reasoning is reported to help.
- **Plausibility/failure:** very low for F_p; the control validates the tool. Failures: XOR extraction perturbs preprocessing; Gauss–Jordan runs lack checkable proofs (UNSAT-U); a failing binary control makes the run inconclusive, not a kill.
- **Prior-art boundary:** Galbraith–Gebregiyorgis 2014 (SAT for binary PDP); Trimoska–Ionica–Dequen 2020 (parity reasoning, binary). No F_p measurement known.
- **Experiment:** w∈{12,…,20}, 20 instances per w, Gauss on/off, both fields; log XOR fraction, conflicts, time.
- **Support:** on F_p, Gauss-on/off median conflict ratio ≤0.5 and slope change ≥0.05, with binary control positive. **Kill:** ratio ≥0.8 on F_p with binary control positive.
- **Caps:** 20 min, 8 GB per instance; ≤60 CPU-h.
- **Replay/certs:** SAT-V only; UNSAT classed UNSAT-U unless a proof-capable configuration exists.
- **Lean:** Λ1 for XOR-form gadgets (equivalence to clause form).

### L4 — SMT algebraic engines vs bit-blasting [pcc:unverified]
- **Encoding:** E0 as QF_NIA (bounded integers, quotient and slope witnesses), as QF_BV, and the F_p polynomial system to an F4 implementation as algebraic baseline. Engines: Z3 nlsat, Yices MCSAT, cvc5; push/pop vs fresh.
- **Plausibility/failure:** low; algebraic engines on modular nonlinear systems tend to return unknown or bit-blast internally. Failures: unknown misread as UNSAT (forbidden); nlsat memory blow-up; nondeterminism (fixed seeds, 5 repeats).
- **Prior-art boundary:** SMT reports on factoring/ECDLP toys exist; no sub-generic claim known.
- **Experiment:** w∈{10,…,18}, 20 instances per w, all arms, C0 control.
- **Support:** an algebraic engine reaches SAT-V with slope ≤ BV slope − 0.1 and ≤0.45. **Kill:** BOUNDED_UNKNOWN dominates at w≥16, or slope ≥ BV slope.
- **Caps:** 20 min, 16 GB; ≤60 CPU-h.
- **Replay/certs:** SAT-V only; SMT unsat proofs are UNSAT-U unless an Alethe/LFSC checker is wired in.
- **Lean:** Λ0 only; only models are trusted.

### L5 — Assumption-cubed descent, UNSAT cores, learned-clause reuse [pcc:unverified]
- **Encoding:** E0 with k<n; the top t bits of k as assumptions, enumerating cubes inside [0,n) (cubes above n excluded, so range-check cores cannot masquerade as pruning). CaDiCaL incremental: solve each cube; on UNSAT extract the failed-assumption core and LRAT proof; core-guided enumeration skips every cube consistent with a returned core. Compare incremental (learned clauses kept) with a fresh solver per cube.
- **Mechanism tested:** CDCL beats per-cube enumeration only if (a) cores are smaller than t (one refutation covers 2^{t−|core|} cubes) or (b) learned clauses transfer, lowering conflicts on later cubes. Both are measured directly.
- **Plausibility/failure:** low–moderate for small, size-independent effects from circuit propagation; an effect growing with w would be new. Failures: cores small for trivial arithmetic reasons (replay the cube on C0); reuse inflated by shared preprocessing (compare conflicts, not time); SAT cubes contaminate statistics (UNSAT cubes only).
- **Prior-art boundary:** cube-and-conquer and core-guided pruning are standard; their behaviour on group-subset-sum circuits over F_p is unmeasured.
- **Experiment:** w∈{14,…,22}, t∈{4,6,8}, 20 instances per cell. Metrics: |core| histogram; pruning factor (#cubes−1)/(#refutations needed to cover all non-solution cubes); conflicts per cube incremental vs fresh; total vs BSGS/enumeration on the ledger. Controls: C0 under identical cubing; positive control with planted low-weight k and totalizer (should prune strongly).
- **Support:** median log₂(pruning) grows with w (slope >0.1, CI excluding 0) or incremental total exponent ≤0.45, both absent on C0. **Kill:** pruning ≈1 and reuse gain a constant ≤2× across w, or identical behaviour on C0.
- **Caps:** 2 CPU-h per instance over all cubes, 16 GB, 10⁷ conflicts per cube; ≤150 CPU-h.
- **Replay/certs:** per-cube LRAT via cake_lpr; SAT cube SAT-V. For a target in ⟨P⟩, a checked refutation of all cubes plus Λ3 would certify an encoding bug — a built-in test separating "UNSAT of the encoding" from group nonexistence.
- **Lean:** Λ2, Λ3; **Λ6:** a core of size c refutes all 2^{t−c} cubes extending it.

## 5. Ranking and first experiment

Information per CPU-hour (prior odds of a positive × decisiveness of the kill ÷ cost):
1. **L5** — tests the only mechanism able to move the direct-search exponent; cheap, sharp kill, reuses L1's CNF.
2. **L1** — base exponent plus end-to-end certification; near-certain negative, but every lead depends on it.
3. **L2** — the §2 bar makes the kill quantitative; prior art already negative.
4. **L3** — settles the XOR question with a positive control; expected negative.
5. **L4** — mostly taxonomy discipline (unknown ≠ UNSAT).

**First experiment:** L1 at w∈{12,…,20}, both arms, C0 controls, with Λ0/Λ1/Λ2 discharged for the gadgets before any number is reported. It costs tens of CPU-hours, exercises SAT-V, UNSAT-C and BOUNDED_UNKNOWN end to end, and yields the generator and ledger that L5 and L2 consume. Expected outcome [pcc:unverified]: conflict slope ≥1, real≈C0 — a clean negative that turns "SAT for prime-field ECDLP" from folklore into a number with a certificate trail.
