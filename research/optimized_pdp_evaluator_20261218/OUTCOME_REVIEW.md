# Review of run-diagnostic.jsonl against PROTOCOL.md

**Verdict: REVISE.** The record is acceptable only as a single-instance correctness smoke test. It satisfies no §11 pre-freeze gate item as written, and supports no C/E/D/S/N outcome. Everything below is [pcc:unverified]: I inspected the record and redid arithmetic by hand; I could not execute code or recompute BLAKE3.

## 1. Instance validity (hand-checked)

y²=x³+2 over F₆₇, N=73, n=12. 4·67=5²+27·3², so the six j=0 twists have orders {52,57,63,73,79,84}; 73 is one of them and prime; ord₇₃(67)=36, so N∤67ᵏ−1 for k≤20 ✓. All 12 factor-base points lie on the curve with y=min(y,p−y) ✓; x∈{0,1,4,8,9,14,15,16,18,19} are correctly excluded (f(x) a non-residue) ✓, so F₁₂ is exactly the §0 factor base.

Two scope caveats. (a) A=0: j=0, CM, automorphism x↦ωx (ω∈{29,37}), visible as f(2)=f(7), f(3)=f(20), f(5)=f(11), f(6)=f(21), f(12)=f(13). Every A-dependent term in S₃, b(t), the quartic constants and λ_i=(3x²+A)/(2y) is zero-tested only. (b) b≈6 bits, 32 targets — not the toy rungs b∈{16,18,20}, 200 targets.

## 2. Relation sets and byte-exactness

`byte_exact`/`oracle_exact` are self-reported. Consistency checks that pass by inspection:
- identical R ⇒ identical list and digest (targets 5/21, 14/24, 16/25, 26/30);
- R and −R (targets 0/12 at x=61; 7/10 at x=40) have sign-negated lists of equal size (31/31);
- lists are lexicographically sorted on index arrays; every D vector carries equal signs on the repeated index (no uncanonical cancellations survive); H/T canonical.

Hand group-law verification (seven relations, all correct):
- t1 (R=P₁): −P₀+P₂+P₆=(3,30); −P₀+2P₅ (note 2P₅=P₂+P₆=(51,44), a genuine FB relation); 2P₃−P₈; and −P₃−P₆=2P₁=(54,4), i.e. the 2R=±Pᵢ±Pⱼ configuration.
- t22: 3P₁=(43,39), so −3e₁ ✓.
- t6 (R=P₁₁): P₀+P₁₀=2P₁₁=(46,11) — exercises the coincident-k G path (L3 at t=x_R) in A1 and τ_η(k)=x(2R) in A2/A3 ✓.
- t29 (54,4)=2P₁: −P₁−P₂+P₃ requires P₃−P₂=3P₁ ✓; and correctly no [1,1,·] D vector appears (2P₁=R alone is not a PDP₃ class).

Mean natural yield 31.7/target vs μ_G+μ_D+μ_H+μ_T=24.4+7.3+0.33+0.33=32.4 ✓. Natural T hits (targets 1,6,9,13) = 4 vs expectation 16/3 ✓.

## 3. Planted recall

Asserted, not demonstrable: the planted witness (class, indices, signs) is absent; only the target's origin label is recorded. At N=73, n=12, P(no G relation)≈e⁻²⁴ and P(no D)≈7·10⁻⁴ for *any* target, so planted-G/D recall is vacuous here. Planted H/T are checkable because R determines them: targets 18/22/26/30 contain an H, 19/23/27/31 a T ✓. Planting collided: 26=30 (both −3P₆), 21 = natural 5, 25 = planted-G 16. Counts are 4/4/4/4, not the protocol's 24/16/8/16.

## 4. Operation counts

**A0 — fully reproducible from Table 1 (the strongest content of the record).** 352 cells = 220 G + 132 D. G cell = 2·S₃+R_f = 13M+5S+20A+1E; D cell (a₂=0, case ii) = 2·S₃+R_lin = 10M+6S+18A+1E → 4180M/1892S/6776A/352E ✓. For the eight coincident targets with index k: 11 D-cells become case (iv) (2M+1E; −2M−2S−2A, resultants −11) and C(k,2) G-cells become case (iii) (−3M+1S−2A). Predicted deltas for k=1,11,10,0,6,10,7,5 match all eight (M,S,A) triples exactly (k=11: −187/+33/−132; k=6: −67/−7/−52; k=7: −85/−1/−64; k=5: −52/−12/−42) ✓.

**A1 — not reproducible.** E=352 ✓; horner_steps=1144=4·220+2·132 ✓, so Horner contributes 1144M+1144A+352E. The remainder 4782M/444S/6150A cannot be derived from Table 1: 66 quartic setups (28M+3S+22A) + 12 quadratic setups (9M+2S+6A) + target constants (2M+1S+12A) give 1958M/223S/1536A; even adding per-target recomputation of all 78 S₃ triples (a1 setup counters are 0, contradicting §2 "A1 stores (a₂,a₁,a₀) per pair") gives 2192M/379S/2160A. Observed non-Horner M is 2.4× that, S 1.2×, A 2.8×; no integer split into 66 (or 55 non-empty-suffix) pair setups + 12 diagonal setups + fixed cost matched any documented per-item costs (S alone forces fixed-S ≡ 0 mod 6, excluding the documented 1S target constant). Also, coincident targets show −22A, −22 horner_steps, ΔM=0: the 11 D-cells with coincident k take a 2M+1E special path, contradicting §1 ("valid at t=x_R too, 2M+2A+1E per t"). A synthetic-stream reproduction containing a coincident k would fail against Table 1 as written.

**A2-aff.** E=1144=4·220+2·132 ✓; Ld=1496=5·220+3·132. ⊥-skipping verified: for coincident k the E deficit is 2·C(k,2)+11 for all eight targets (k=11→1023, k=10→1043, k=7→1091, k=6→1103, k=5→1113, k∈{0,1}→1133) ✓. Target table: 60M/24S/12I → 5M+2S+1I per k — one explicit inversion per entry, not I/256; coincident k costs 4M+2S+0I vs ledger 1M+2S+6A+1I. Per-target A=0 for A2 and A3: additions are uninstrumented (the target table alone should log ≥96A). [pcc:unverified]

**A2-proj.** M=1204=60+1144=60+4·220+2·132: 4M per G triple and 2M per D cell vs Table 1 "2M+4E per triple" (D-cell cost absent from Table 1). Setup counters equal a2_aff/a3 (744M/312S/78I/900A): no projective pair table is built; A2-proj runs on the affine table with 78 inversions plus 12 per target. The "no inversions" mechanism that defines the A2-proj vs A1 comparison is not implemented in this run.

**A3.** probes=146=2 (H/T) + 2·66 + 12 ✓. E equals the number of G+D relations in every target (t0: 30; t11: 39; t14: 40; t19: 25; t27: 34), i.e. zero bitset false positives — expected, since the 2¹⁶ bitset is exact for p<2¹⁶; the bitset path is not stress-tested. No chain-length or multi-entry-key statistics, so the multimap collision path (≈C(24,2)/72≈3.8 key collisions/target expected) is unevidenced.

**Setup accounting.** a0/a1 setup=0 although both consume the H/T probes, so the {x(3Pᵢ)} table build is unaccounted in every arm; shared setup I=78 is exactly one inversion per pair, leaving none for the 12 additions 2Pᵢ+Pᵢ. 744M=66·10+12·7 and 312S=78·4 match no ledger line (generic 5M+2S+8A, diagonal 4M+2S+6A, proj 4M+2S+14A).

## 5. Replay digest and certificate

Per-target digests are internally consistent (§2) but unrecomputable here. The record lacks §9 fields: commit, build flags, CPU, instance digest/MANIFEST, primality certificates, Π/logs/ℓ_Q/rho witness (blocked), `prev` chain, certificate BLAKE3. The backend is unstated (oracle_u64 vs Fp<L>); if arms and oracle both run on u64%p, Stage 1 is untested. Oracle provenance is absent (no raw-combination count — should be 8·220+8·132+8·12=2912 — no canonical-set size, no separate code-path identity), so circularity with A0 cannot be excluded. Seed contexts are `…/toy/0`, not the §5 `targets/b/i`.

## 6. What is and is not supported

Supported, [pcc:unverified]: on (p=67, A=0, B=2, N=73, n=12), five evaluators agree byte-for-byte with the exhaustive oracle on 32 targets, covering coincident/T, H, D and 2R=±Pᵢ±Pⱼ configurations, with group-law-correct output (seven relations hand-confirmed), and A0's operation counts reproduce Table 1 including cases (ii)–(iv).

Not supported: any component outcome (no cycles, no L∈{2,4}, no SIMD, no A1 floor rule, A2-proj not implemented as designed, A1 counts irreconcilable), any end-to-end outcome (no LA, descent, rho, censoring), any S score, any scoped negative, and the §11 items "Ops counts reproducing Table 1 on synthetic streams", "100% planted recall", "toy-oracle set equality on all toy instances", "fuzz pass", "Lean build".

## 7. Exact corrections

1. **A≠0 instances.** Add instances with A≠0 (and B of both residue types) and at least one non-CM curve; the terms (x₁x₂±A), −2(x_R²+A)t, (2Ax_R+4B), A²−4Bx_R, (3x²+A) are untested at A=0.
2. **Run the pre-registered toy rungs**: b∈{16,18,20}, n≤2⁸, 200 targets/instance, 64 planted (24G/16D/8H/16T). Write the planted (class, indices, signs) into each target record; define recall as set membership. Report planting collisions.
3. **Synthetic-stream Ops records, one per arm, with Table 1 arithmetic shown.** Reconcile: A1 non-Horner 4782M/444S/6150A vs 1958M/223S/1536A ledger; state whether 66 or 55 pairs receive quartic setup and whether S₃ is recomputed per target; A1 D-stream coincident-k path (amend §1 to "2M+1E case (iv)" or remove the branch); A2-proj 4M vs 2M per triple and add a D-cell line; target table I=n per target vs I/256 and coincident entry 4M+2S+0I vs 1M+2S+6A+1I; instrument A for A2/A3; account the H-table build (12 additions or batched) in setup for every arm.
4. **Implement the projective pair table for A2-proj** (expected pair-table I=0) or withdraw the "no inversions" mechanism from §3 and the A2-proj vs A1 pre-registered comparison.
5. **Oracle and multimap evidence.** Record the oracle's raw-combination count (2912 at n=12), canonical set size, and code-path hash; add multimap statistics (keys with ≥2 entries, entries processed per hit, max chain).
6. **Replay fields.** Add commit, build flags, CPU, backend, instance digest, primality certificates, `prev` chain and certificate BLAKE3, or relabel the format "smoke-v1" and exclude it from §11 evidence. Include the Fp<L> vs num-bigint cross-check for the backend actually used.
7. **Text fixes.** §2/§3: "A1 stores (a₂,a₁,a₀) per pair" is contradicted by a1 setup=0 — state the actual policy. L11: the in-stream proof needs only 2P=O impossible (N odd) and distinct abscissae; delete or justify the "{±2,±4} coefficients" wording. §8 "Censoring/E" predictions should carry the explicit note that no measurement in this record bears on them.

**Decision:** accept as smoke test; revise before any §11 gate item or taxonomy class is claimed. [pcc:unverified]
