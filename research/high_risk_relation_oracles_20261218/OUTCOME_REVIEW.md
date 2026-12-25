# Review: run-diagnostic.json against PROTOCOL.md v0.2

**Decision: REVISE** (labeling, missing fields, one protocol deviation, cost-vector self-consistency). No top-level overclaim found. **Ceiling REPLAY_OK_FIXTURE_ONLY: accepted as the correct upper bound**, with the qualifiers in §C. All outcomes below are [pcc:unverified] (hand re-derivation of the stated numbers; no code, hashes, or seeds could be checked).

## A. What the report supports (re-derived by hand) [pcc:unverified]

**A1. DEC on F_17.** For y²=x³+2x+2, the QR set is {0,1,2,4,8,9,13,15,16}; x∈{0,3,5,6,7,9,10,13,16} each give two points → 18 affine + O = 19, prime ✓. With P=(5,1), all 19 (scalar→target) pairs in the events match the multiples table (16P=(10,11), 6P=(16,13), 13P=(16,4), …) ✓. The planted events force F_i=(i+1)P, i=0..4, i.e. F={(5,1),(6,3),(10,6),(3,1),(9,16)}. Every one of the 14 uniform-verified and 20 planted decompositions sums to its target ✓. Reachable sums are {3..9} (m=2) and {6..12} (m=3), both of size 7 → uniform_verified=7 ✓; heuristic C(5,m)/19=10/19 ✓, and 10 subsets − 3 collisions = 7 ✓ for both m. Wilson intervals [0.1915,0.5896] and [0.7225,1.0] ✓. Per-target generation ops equal bitlen+popcount−1 (planted: m) ✓; failed=19−7=12 ✓. [pcc:unverified]

**A2. QREL on 389a1.** Planted row [−K|e]=[−7,11,1]; HNF with positive pivot = [7,−11,−1] = certified relation = §5 sign normalization ✓. Rung sums 2+1+1+1+1+1+1=8 candidates, 3 failed, 46 swaps; control 14/14/35 ✓; 46/1 ✓. Random-matched: zero certified ✓. No §9 Integrity-KILL trigger (no certified relation on the control, no reported verifier disagreement, no replay divergence) is present.

**A3. Replay.** Bit-exact self-replay asserted; H_code/H_pre/blake3 hashes cannot be checked here.

All real-height/ψ, XFER, recovery, rho, scaling, binomial, decoy/planted-blind, LA, RSS/wall-clock items are correctly marked BLOCKED; `security_claim:false` throughout ✓; `standing` correctly says producer self-check ✓.

## B. Inconsistencies and exact corrections [pcc:unverified]

### QREL

**B1. Ladder deviates from §5.** Preregistered B_k=64·2^k = 64,128,256,512,1024,2048,4096. Reported: 64,128,**192**,256,512,1024,4096 (192 inserted, 2048 omitted). Either restore the rung set or record the deviation in H_pre. The §5 stability factor 2^{−(B_j−B_{j−1})+8} depends on spacing, so the stability test actually applied is not the preregistered one.

**B2. ψ provenance.** `approximate_data_status: "supplied rational fixture"` means §5's AGM/elliptic-log pipeline did not run; `precision_bits` up to 4096 is therefore nominal. Add `psi_source`, `psi_effective_bits` (the `Precise{bits}` width — the loader must reject rungs exceeding it), and whether the ψ(2P_i) convention applies. Restate the QREL claim as "exact BigInt/BigRational LLL+HNF on supplied lattice input"; the stability-across-rungs result on synthesized ψ is plumbing evidence only.

**B3. Stage-1 acceptance not met.** §11 requires planted and random-matched controls on all three fixtures for k=4..10. The report exercises 389a1 only, with K=[7,−11] (k=4). Change `qrel.panel_status` to `"PASS_FIXTURE_ONLY (389a1, k=4; Stage-1 acceptance NOT MET)"`.

**B4. Vacuous control field.** `random_matched.hnf_matches: true` with `planted_hnf: null` → set `null`/"N/A". The control criterion is `random_control_zero_certified:true` (keep). Remove or label the duplicate `random_control_zero_certified` inside the planted block.

**B5. Missing per-rung audit data.** §5 requires per-rung `uncertifiable_within_budget` (absent; report 0 explicitly), residuals ρ_j and bounds E_j, and the extracted (a,k) vectors. `ladder_stable:1` at rung 2 presupposes the identical (a,k) at rungs 0–1, where those candidates are simultaneously billed as failures (2 and 1); without the vectors this cannot be audited. Also report the two §5 unit controls (all-zero rejection; period row cannot certify).

**B6. Fixture metadata incomplete (§3).** `q_instances` lacks a-invariants, torsion order, retrieval date, basis provenance (displayed/alternative + U), short-model transform, basis images, the exact nontorsion check [2520]B_i≠O, and H_cert. Which 389a1 basis K was applied to is not stated; `basis_points_exactly_on_curve:true` is unverifiable without the points.

### DEC

**B7. "Uniform" is a census and includes Q=O.** The 19 "uniform" events are scalars 0..18 exactly once (a shuffled exhaustive enumeration), not a sample, and include x=0 (`target:null`), outside §3's x∈[1,n−1]. Relabel `uniform_targets`→`census_targets`, drop event index 1 (or mark it "out-of-spec control"), recompute rate 7/18=0.3889 for both m, and mark Wilson as "not a sampling CI (population census)". Likewise planted = all C(5,m)=10 subsets, so σ is not secret and `revealed_after_verdict` is nominal (no verdict was issued).

**B8. Misnamed statistic; collisions not logged.** `empirical_unique_decomposition_fraction` (7/19) is the *reachable* fraction. Targets with a unique decomposition are {3,4,8,9} (m=2) and {6,7,11,12} (m=3) → 4/19 each. Rename to `reachable_target_fraction` and add `collisions` per §7: m=2 {5:(0,3)/(1,2); 6:(0,4)/(1,3); 7:(1,4)/(2,3)}, m=3 {8:(0,1,4)/(0,2,3); 9:(0,2,4)/(1,2,3); 10:(0,3,4)/(1,2,4)}. State that the returned decomposition differs from planted indices for 3/10 planted targets (m=2: planted [1,2],[1,3],[2,3]; m=3: [0,2,3],[1,2,3],[1,2,4]) and that the verifier checks the sum, not index equality.

**B9. Factor base undisclosed and off-spec.** F={P,2P,3P,4P,5P} is neither "x-coordinate < f" nor a seeded subset (§3). Add `factor_base_points` and the selection rule, and state "ℓ_i=i known by construction; `linear_algebra_lower_bound_w_f_squared` (=(m+1)·f²=75/100) and `descent_group_ops` are hypothetical".

**B10. Table/per-call cost mismatch.** §7's m=2 baseline is a hash set of F (5 entries; per-call 5 ops ✓) — reported `table_entries:7`. §7's m=3 baseline is hashed pair sums (10 computed, 7 distinct; per-call 5 ops) — reported per-call 25=f², which describes exhaustive pair enumeration against a 5-entry set. Identical `algorithmic_table_bytes:392` in both arms suggests copy-through. Fix one algorithm per arm and itemize setup: summed event target-generation ops are 83 (census) + 20/30 (planted) = 103/113, leaving 30/40 of 133/153 unitemized.

**B11. Verification provenance.** `verified:true` does not state §4 dual-implementation agreement, and §13 "verifier hashes" are absent. If a single implementation was used, relabel "checked (single implementation)". [pcc:unverified]

**B12. Instance size.** p=17 is outside §3's p∈[2²⁰,2⁴⁸]; label "toy, out-of-range". (The §4 order certificate still holds: 2n=38 > p+1+2√p≈26.2; (p+1−n)²=1 ≤ 68.)

**B13. Terminology.** `failed_candidates:12` counts failed *targets*; under §0 billing the failed candidate checks are 12·5 (m=2) and ≤12·25 (m=3). Rename `failed_targets` and add the check count. `descent_group_ops_per_verified_target` re-verifies Σ, not IC descent; rename. [pcc:unverified]

### MLSEL / XFER

**B14.** `mlsel.base_rate: 0.0` can be misread as a measured p₀ and conflicts with DEC's 7/19>0; set `null` with status "not claimed (§1: MLSEL iff claimed)". `xfer.recoveries: 0` → `null` (cell not run; §1 permits exactly one of XFER/DEC, and DEC ran).

### Secrecy / replay / status

**B15. Commit–reveal unauditable.** Only SHA256(s_v‖s_o) is given; reveal s_v and s_o (post-verdict per §2) so both commitments and the combined seed can be recomputed. `decoy_independent_seed_revealed_after_verdict` contradicts §2 (decoy streams are keyed by SHA-256(seed‖"decoy-i"), not an independent seed) — rename or derive per spec. `rng` omits per-label keying; "ChaCha20Rng" (rand_chacha's djb layout, 64-bit counter/64-bit stream) is not §2's IETF 96-bit-nonce/32-bit-counter layout unless configured — record the exact construction, otherwise third-party replay will diverge.

**B16. Required statements.** §11 Stage 0 mandates the literal "panel not implemented"; add it, plus "no §9 verdict issued (no committed-target run; INCONCLUSIVE not applicable)". Keep top-level `status: BLOCKED` as a non-lattice label.

**B17. Replay label.** `independent_signature:false` → the ceiling must read "REPLAY_OK_FIXTURE_ONLY (self-replay; unsigned)". Add which inputs (H_code, H_pre, fixture hashes) were regenerated from, since no committed targets exist.

## C. Ceiling assessment [pcc:unverified]

REPLAY_OK_FIXTURE_ONLY is the correct ceiling. The evidence is exactly three fixture-level facts: (i) exact LLL+HNF reproducing one planted HNF on supplied 389a1 lattice input, with a passing random-matched null; (ii) a hand-checkable DEC-S direct-PDP baseline census at n=19 with no oracle under test (`novel_dec_oracle_supplied:false`, "BASELINE_ONLY"); (iii) bit-exact self-replay. Nothing supports QREL Stage-1 acceptance, any XFER/recovery statement, MLSEL, or any §9 lattice position (SUPPORT/EQUIV/INCONCLUSIVE all presuppose committed targets and computable nulls). Planted, null and control results do not contradict one another; the defects are labeling (B4, B7, B8, B13, B14, B17), missing audit fields (B5, B6, B9, B11, B15, B16), one preregistration deviation (B1), provenance of numerical input (B2), and cost-vector self-consistency (B10). After these corrections the report may be accepted at the stated ceiling and no higher.
