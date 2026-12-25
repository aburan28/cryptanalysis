# Review of run-diagnostic.jsonl against PROTOCOL v2

**Verdict: REVISE.** The file is arithmetically self-consistent and the toy fixture is mathematically sound, but several fields assert protocol-defined statuses ("certified", "COMPLETE", "holdout", "sealed", "G2/G4/G6", "transport") that the run does not earn. No G0, G1–G5, exponent, slope, or constant claim is justified; nothing in this run may be cited as evidence for any arm. All outcomes below are [pcc:unverified] (my hand recomputation, not an executed audit).

## 0. Fixture recomputed

- p = 168631 = 2310·73 + 1; trial division through 409 (> √p) finds no factor → prime. ℓ = 73 prime, 73 ∤ 2310 → ℓ ∥ p−1. ✓
- g = 12700: g² = 78764, g³ = 152339, g⁴ = 1837, g⁵ = 58822, …, g³² = 40405, g⁶⁴ = 47314, g⁷² = 142460, g⁷³ ≡ 1. Exact order 73. ✓
- base = {g¹, g², g³, g⁵}; large_primes = {g⁷, g¹¹, g¹³, g¹⁷, g¹⁹, g²³, g²⁹, g³¹} (exponents = primes 7…31).
- targets: 66556 = g²⁴, 118151 = g¹¹ (= large_primes[1]), 79257 = g²⁰. The "sealed, evaluator-only" T1 logs are 24, 11, 20 and are recoverable by anyone in seconds; the commitments are unverifiable (no salts).
- The fixture is a bare cyclic group of order 73 with exponent-labelled synthetic "primes". A bare cyclic group has no natural decomposition law; the acceptance law actually implemented is unstated. k = 7 bits versus registered F1T k ∈ {40,…,64}. L0 certificates are absent from the registry block.

## 1. A1 — cycle/rank claims

Verified: [pcc:unverified]
- Probe totals: 38+218 = 38+114+104 = 38+191+27 = 256. probe.accepted bucket identical across modes (same stream, same B). ✓
- partial_record_bytes = 24·partials: 2736 = 24·114, 4584 = 24·191. ✓
- Cycle rank: graph on L ∪ {⊥} = 9 vertices, 1 component: 114−9+1 = 106, 191−9+1 = 183 = lp_cycle_rank = composed_verified. Consistent with L3 and all 8 large primes hit. ✓
- recovered_target_log = 24 is correct for target 0 (g²⁴ = 66556, confirmed via two exponentiation routes). ✓
- Every cost_scaled_10 and every total recomputes exactly as 10·(mul+sqr+lmul) + add + 200·inv + wop; gop = mul_equivalents = mul+sqr. ✓

Defects:
1. `certified_base_rank` is produced by "exact dense Gauss-Jordan"; §4 explicitly excludes dense elimination as the rank certificate. The value 4 is exact for 4 columns, but the field name claims a certificate the protocol defines as randomized sparse rank.
2. `matrix_rows` (19/36/33) is below `accepted` (38) in all modes, and 2LP has fewer rows than 1LP despite 77 more cycles. The likely cause (256 probes over ≤73 distinct elements → duplicate rows) is not recorded; no dedup accounting exists.
3. L is 8 fixed elements, not U∖B; A1 is registered only on F2/F3/F5. This is a union-find/composition unit test, not the A1 mechanism.
4. `verify` bucket is 0 in every arm although base-log and target verification are required and chargeable.
5. Per-rejected-probe cost rises 235 → 2270 → 5300 (scaled) across modes; acceptable if the failed LP search is charged to rejected, but it must be stated. la lmul (141/199/254) does not track matrix_rows (19/36/33); explain.

## 2. A2 — Kummer accept/reject and cost

Verified: [pcc:unverified]
- accepted 32, rejected 0 matches the registered accept-all assertion (probes in ⟨g⟩, gcd(m,73)=1, 73 | N/m). ✓
- Cost is exactly five left-to-right exponentiations per probe by N/m with N = 168630: exponents 84315, 56210, 33726, 24090, 15330 have Σ(bitlen−1) = 16+15+15+14+13 = 73 sqr and Σpopcount = 9+9+9+8+9 = 44 mul; ×32 = 2336 sqr, 1408 mul — identical to the reported tower_on counts. 5120 + 37440 = 42560; ratio 8.3125. ✓ hard_subgroup_unchanged = 73 is the trivial L9 statement. ✓

Defects:
6. The 37,440 scaled units of filter cost sit in `probe.rejected` while rejected = 0. §5 charges filter exponentiations to the probe's outcome bucket → move to `probe.accepted` (or a registered `probe.filter` sub-bucket). The ratio is unchanged.
7. `exact_cost_ratio` is a filter-only probe ratio (no setup/la/descent); label it so. Nonidentity-probe count is not reported.

## 3. A5 — orbit lifting and target logs

Verified: [pcc:unverified]
- λ = 72 ≡ −1 (order 2); 27² = 729 ≡ −1 → order 4; 9² = 8, 9³ ≡ −1 → order 6. L10 satisfied. ✓
- Free action on nonzero exponents gives orbit size m: widths 6→3, 8→2, 12→2; quotient rank = quotient width; full rank = full width. ✓ All buckets/totals recompute. ✓

Defects: [pcc:unverified]
8. **No `recovered_target_log` or target index appears in any A5 entry.** Target logs cannot be verified; each must be reported and must equal 24, 11, or 20 with its index.
9. No `rank_algorithm` field; "certified_full_base_rank" is again dense elimination.
10. The 6/8/12-element full bases are not listed anywhere.
11. F1T has no registered A5 arm. z ↦ z²⁷ and z ↦ z⁹ are not automorphisms of F_p^* (gcd(27, p−1) = gcd(9, p−1) = 3); they are scalar actions on ⟨g⟩ whose equivariance holds by construction. These runs are instances of L2, not the G2/G4/G6 geometric mechanisms; the tags must be renamed.
12. Predicted constants are untested: probe cost is identical by construction (same B in both arms), and la ratios are 2661/2647 = 1.005 (G2; prediction e^{−2 ln 2} = 0.25), 5063/7222 = 0.70, 7600/15886 = 0.48, dominated by lifting/verification lmul at 2–12 columns. `width_ratio` is tautological. `target_verified_in_source_group` is A6 terminology.

## 4. A6(i) — source-group transport

Verified: costs recompute; gcd(5,73) = 1; the L4 pullback is correct for a scalar homomorphism. [pcc:unverified]

Defects: [pcc:unverified]
13. Not an isogeny: Φ = [5] on a cyclic group with Φ̂ = id. None of the registered certificate (Vélu kernel polynomials, codomain, rational maps, dual, deg ∈ {2,3}, chain ≤ 64) is exercised, nor is §2's "one prime-field rational 2-isogeny". The A6(i) implementation-matrix row stays NOT IMPLEMENTED.
14. No destination-side solve: la = 0, all probe buckets 0, `known_answer_fixture: true`. The run verifies [x]Φ(g) = Φ(h) and [x]g = h for a planted x. `status: COMPLETE` is not the §4 COMPLETE (rank certificate + all base logs + target).
15. The 64-pair homomorphism check (mul 892, sqr 936 = 18,280) is charged to `match`; it belongs to `setup` (certificate) or `verify`.
16. G4 is not evaluable (no paired sizes, no Φ-cost comparison, no independently recovered x). pairing SKIPPED is permitted but vacuous.

## 5. Replay digest

Only single-run digests exist (six relation_set_sha256, three matrix_sha256, config_freeze_hash, master seed; the seed-derivation string matches §3). There is no second-run comparison and no replay_match field; core_seconds = 0 in every bucket, so the ±10% tolerance is vacuous; RSS is absent. "holdout/…" seeds derive from the public master (the custody field admits this). Nothing about replay is verifiable from this file.

## 6. Gates and exponent claims

None justified: single size (7 bits), no ladder, no per-seed slopes, no comparator (B2/B3 blocked), no κ̂, no holdout custody, no C0 (G0b), no Lean build, dense rank, and A1/A5 run outside their registered families. The file's blocked list is incomplete: C0, B1/B2/B3, κ̂, the Stage-0 replay round trip, and L0–L10 are also blocked. The run supports exactly one kind of statement: Stage-0 arithmetic/bookkeeping smoke tests on a toy cyclic group passed.

## Exact corrections

1. Retitle the file "Stage-0 arithmetic smoke test, F1T toy fixture ℓ = 73; no gate evidence". Rename `config_freeze_hash` → `diagnostic_config_hash` (H_cfg exists only after Stage 4 and tuning).
2. Registry: add L0 certificate fields (Pocklington for p with p−1 = 2·3·5·7·11·73); add `g_order_check: g^73 = 1`; record base = {g,g²,g³,g⁵}, L = {g^p : p prime, 7 ≤ p ≤ 31}, h₀ = g²⁴, h₁ = g¹¹ ∈ L, h₂ = g²⁰; rename `holdout/…` → `public-synthetic/…`; change target law to "public-stream fixture; x trivially recoverable"; publish salts or drop commitments.
3. A1: rename `certified_base_rank` → `exact_rank_dense`; add `accepted_distinct`, `composed_distinct`, `duplicates_dropped` so matrix_rows reconciles; add `target_index: 0`; state the acceptance law and that L ≠ U∖B; add "F1T not a registered A1 family"; charge verification to `verify`; explain la lmul versus row counts.
4. A2: move mul 1408 / sqr 2336 / 37,440 from `probe.rejected` to `probe.accepted` (or registered `probe.filter`); rename `exact_cost_ratio` → `filter_only_probe_cost_ratio`; report nonidentity-probe count.
5. A5: add `recovered_target_log` and `target_index` to all three entries; add `rank_algorithm`; drop "certified"; list the 6/8/12-element bases; rename `orbit` tags to `scalar-orbit fixture m = 2/4/6 (L2 instance); not registered for F1T`; add a line stating predicted constants are not tested (probe identical by construction; la ratios 1.005/0.70/0.48); rename `target_verified_in_source_group` → `target_verified`.
6. A6(i): set `status: KNOWN-ANSWER FIXTURE` (not COMPLETE); set `model: scalar homomorphism [5], Φ̂ = id`; move the 64-pair check cost to `setup`; add "no destination-side solve; L4 instance only; registered 2/3-isogeny certificate not exercised".
7. Replay: add a second-run digest comparison with `replay_match` per hash and counter; instrument timing or set `timing: not instrumented`; report RSS.
8. Blocked list: add C0, B1, B2, B3, κ̂, Stage-0 replay round trip, L0–L10, and the implementation-matrix statuses (all gated rows remain NOT IMPLEMENTED).
9. Add a closing field `gate_outcomes: none; exponent/constant claims: none` so the file cannot be read as G0/G1–G5 or Δe evidence.

[pcc:unverified]
