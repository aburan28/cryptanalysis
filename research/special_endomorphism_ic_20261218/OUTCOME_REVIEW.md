# Review of SEF-IC/v1.2 diagnostics (commit `364aefd61`) — every outcome below remains [pcc:unverified]

## 1. Independent recomputation from the artifacts

**Instance A.** y²=x³+3 over F₇: f(0)=3 is a non-square; x=1,2,4 give y=±2; x=3,5,6 give y=±3 ⇒ #E=13, h=1, n=13. Hasse interval [3,13] contains one multiple of 13 ✓. P=(1,2): [2]P=(6,3), [3]P=(2,2), [4]P=(4,5), [5]P=(3,3), [6]P=(5,3) ⇒ order 13 ✓. Base logs in listed order (x=1…6): e=(1,3,5,9,6,2). The recorded λ=9 holds iff ζ=4 (φ(P)=(4,2)=[9]P); ζ=2 would give λ=3. x-orbits {1,4,2},{3,5,6} ⇒ U_OI=2 ✓. With N=6 the base is *all* x-classes of G.

**Instance B.** y²=x³+3x over F₁₇: f(x) is a square for x∈{1,3,4,5,6,8,9,11,12,13,14,16}, plus (0,0) ⇒ #E=26, h=2, n=13; −a=14 is a non-square ✓. P=(13,14): [2]P=(8,3), [3]P=(9,5), [4]P=(16,9), [5]P=(4,5), [6]P=(1,15), [7]P=(1,2)=−[6]P ⇒ order 13 ✓. Base logs (5,2,3,12) equal the certified NF/OC solution ✓. μ=8 holds iff i=13 (ι(P)=(4,12)=[8]P). Antipodal x-pairs {4,13},{8,9} ⇒ U_OI=2 ✓. Caveat: n=13<4√17≈16.5, so the §2 uniqueness argument fails at this size (13 and 26 both lie in the Hasse interval); only the exhaustive count certifies 26.

**Tables.** A: N(N−1)+N=36; the diagonal φ-action on entries is free (a fixed entry has x=0, absent) ⇒ 12 ✓. B: 16 ⇒ 8 ✓; f_B=0 ✓; exactly 2 antipodal one-unknown orbits ✓. Rnd: 2²=4 in both runs ✓.

**Ranks.** B-NF: rows reduce to 2e₁=10, e₃−e₂=1, e₁+e₄=4, e₃−e₁=11 ⇒ rank 4, solution (5,2,3,12) ✓ (rows 4,5,6 are ±-duplicates of rows 1,2,3). B-OC rank 4 ✓. B-OI [[12,8,5],[2,0,10]] ⇒ (5,11), rank 2 ✓. B-T: rows 2 and 4 equal 9·rows 1 and 3 with 9=1+μ; rows 1,3 have det 6≠0 ⇒ rank 2, transport increment exactly 0 ✓ (Lean T1 instance). B-Rnd (2,9)=logs of (8,3),(16,8) ✓. A-Rnd (5,6)=logs of (3,3),(5,3) ✓, though its rows 1 and 2 are ±-duplicates.

**Compatibility fold (§4, 𝒞_B).** OC gives e(8,3)=2, e(9,5)=3; OI's u₂=11=μ·3=−2. Agreement holds only if OI's orbit-2 representative is (8,14)=ι(9,5), not the listed canonical-y base point (8,3). The fold agrees, but cannot be read from the log (error 5).

**Replay roots.** Not recomputable without execution. Structural checks pass: the roots quoted in RESULTS_DIAGNOSTIC equal the `replay_certificate` records; event counts 31 and 36 equal the number of preceding records; freeze roots cover a different prefix and correctly differ. The byte-level hashing rule for `sefic-jsonl-v1` is unstated.

## 2. Narrow claims

**A.** 36→12 confirmed. "Main arms rank-capped" is rejected as a *diagnosis*: the arms are key-saturated and no cap would help (error 3). Rnd rank 2 with reversed pivots confirmed.

**B.** 16→8, f_B=0, two antipodal rows, ranks 4/4/2/2, zero transport increment: all confirmed, with the representative-point caveat above.

## 3. H_A, H_B, end-to-end

None justified, as expected:

- One toy instance per mechanism, replicate 0 only `[pcc:unverified]`; §6 requires R∈[24,48] paired replicates and CIs. Deterministic G! quantities (H_A2=3, H_B2=2, transport increment 0 in B) hold on this instance as implementation checks only; a G! gate needs every replicate of the frozen run.
- S1 "steps" are confounded by the stop-at-rank policy: B-NF 8 walks×1 step vs OI 2×1 gives 4, not a yield ratio; H_B1 is uninterpretable. Every table key is hit at step 1 at p=7,17.
- S1 cost is 33 scalar multiplications per walk of adding-table setup (verified: Rnd-A 132=4×33, B-NF 264=8×33), not search.
- No rho, GLV, W, planted targets, or null panels. S3 is vacuous (error 2). E* is unreached everywhere, so §9's precondition for any positive component evidence is unmet.

## 4. Implementation and reporting errors — exact corrections

**1. `W_status` placeholder contradicts §3.** "BLOCKED: corrected square-root coefficient not frozen" appears on every stage, including stages with `square_roots: 0`. §3 froze W=M+0.8S+60I+0.1A+2·probe, charges Tonelli–Shanks in place, and states "W has no separate square-root term because that would double count". No square-root coefficient exists to freeze; W is computable now. Example: B-NF S1 W₆₀=1422+0.8·1231+60·711+0.1·5311+2·8=45,613.9 (W₄₀=31,393.9; W₁₀₀=74,053.9); B-OI S1 W₆₀=340+233.6+10,140+126.2+8=10,847.8. Inversions are ≈93% of W, which is exactly why §5 demands the I∈{40,100} variants. Correction: replace `W_status`/`combined_W: null` with `W_40`, `W_60`, `W_100` per stage; delete the sentence "corrected square-root weight and full static op-count schedule are not frozen" from RESULTS_DIAGNOSTIC; if a probe count is missing (A S1 records log no `walks`/`probes`), say "W blocked: probes not logged" instead. The A ratio 45,613.9/10,847.8≈4.2 must not be reported as H_B1W evidence (see §3 above).

**2. Endpoint: 3 distinct natural targets, all base points, 0 planted.** [pcc:unverified] Both holdout manifests list four natural targets with one repeat: A (2,2),(4,2),(1,2),(2,2); B (9,5),(4,5),(9,5),(8,3). Every distinct target is a base point — A inevitably (N equals all classes), B by chance (base covers 8 of 12 nonzero points) — and (1,2) is P itself. S3 therefore re-verifies base logs; `verified_holdouts: 3` is not descent evidence. No planted targets exist; `planted_secret_withheld: false` misreads as "the secret was disclosed". Corrections: (i) RESULTS_DIAGNOSTIC: "Three distinct natural targets verified" → "Four natural draws yielded three distinct targets, all base points; S3 was trivial; planted targets absent; E* endpoint 0/6"; (ii) holdout manifest: add `distinct_natural: 3`, `duplicate_natural: 1`, `planted_count: 0`, and set `planted_secret_withheld: null`; (iii) protocol §2: require the four natural targets to be distinct and outside the base x-classes, logging such rejections; (iv) `descent_certificate` must flag `target_in_base: true`.

**3. One relation per x-key: the real cause of A's rank failure.** Evidence: (a) in B-NF, each of three keys (x=9,13,16) was hit twice and returned the *same* entry both times, although each key carries ≥3 entries; (b) the OI-A canonical table has only two keys (min-of-orbit x∈{1,3}), six entries each, including independent pairs such as B+C→(12,0) and D−E→(0,5) at key 1 — if all matching entries were emitted, one hit would give rank 2; (c) NF-A and OC-A each produced exactly 12 distinct rows from ≈40 walks (scalar-mult counts 1323≈40×33, 1324), which is the maximum 6 keys×2 signs, so the collected row set is complete and rank<6 is permanent; OI-A's 24 walks (endomorphism_evaluations 72=24×3) gave 10 of the 12 possible rows with rank 1. Hence the recorded reason "rank-deficient at deterministic relation cap" is a misdiagnosis: raising the cap cannot help. Corrections: implement the x→entry index as a multimap and emit every matching entry (or log `collisions_dropped`); record `walks`, `restarts`, `cap`, `distinct_keys_hit`, `max_rank_from_keys` in blocked S1 records; rename "rows" to `distinct_rows`; reword RESULTS_DIAGNOSTIC A to "key-saturated: at p=7 the table has 6 (NF/OC) or 2 (OI/T) keys and the stored entries span rank <U". Protocol §4 should state the collision policy; "probes…find each decomposition exactly once" presumes distinct x-values, false here and rarely false at 32 bits (≈1,300 expected collisions among 1536² entries).

**4. Relation hashes are not domain-separated or canonical.** Hash `9a18743d…` appears in both A-Rnd and B-OI: it is the digest of the row vector [2,0,10] mod 13 alone. Hashes bind neither instance, mechanism, arm, base, nor geometric content, so they cannot support the §10 replay. Dedup is also not canonical: ±-duplicates (B-NF rows 1/4, 2/5, 3/6; A-Rnd rows 1/2) survive and inflate S2 M (relevant to H_B3). Correction: hash (mechanism‖instance digest‖arm‖base digest‖points, signs, powers‖row normalised to leading coefficient 1); report unit-scaling duplicates separately in `duplicate_rows`.

**5. Representative points, ζ, i absent.** `public_instance` omits ζ (A) and i (B); λ=9 and μ=8 were only verifiable by reconstruction (ζ=4, i=13). OI/T rank certificates omit the representative point per unknown; u₂=11 is unexplained unless the representative is (8,14). Rnd arms have no `base_certificate` (B-Rnd used classes {8,16}, not a subset of the shared base). No fold-agreement record exists for 𝒞_B. Corrections: add `zeta`/`i`; add `unknown_representatives: [{x,y}]`; emit a `base_certificate` per arm; emit `fold_agreement {class, common_rank, status}`.

**6. Base-phase stream accounting is inconsistent.** A base: `stream_bytes: 24` (3 u64 draws) for 6 accepted +1 rejected candidates; B: 72 bytes (9 draws) for 4+7 candidates and 10 square roots. Holdout phases are consistent (56=7 draws=4+3; 40=5=4+1). §7 requires one logged draw per candidate. Correction: document the actual base construction (exhaustive/closure at toy size?) and reconcile `rejected_candidates` with draws, or fix the counter.

**7. S0 canonicalisation exceeds §3 frozen targets.** OI-A S0 charges 444 M to 444 endomorphism evaluations for 36 entries (target: 2M each, 72 M); OI-B charges 74 M where the frozen canonical rep is 1 negation+compare (0 M). H_D3 (G!) would fail as implemented. Correction: either rewrite canonicalisation to the §3 straight-line costs or re-freeze §3 before any pilot, with the change logged.

**8. A certificates use B-specific fields.** `fixed_entry_count_f_B` and `antipodal_*` appear in mechanism-A records; the A analogue (same-orbit one-unknown rows) is unreported. For A each base orbit yields two canonical one-unknown pair rows ({A+B,A+C,B+C} and {A−B,A−C,B−C}), i.e. 2N/3 rows, plus N/3 doubling orbits; here 4+2. Corrections: rename to `fixed_entry_count` with `mechanism`-specific semantics; add `same_orbit_one_unknown_rows: 4`; amend §4 "(N/3 orbits)" to "2N/3 one-unknown pair rows".

**9. Walk pathology unhandled.** A-Rnd walk 2 ran 4096 steps with one restart and no hit although the table covers 3 of 6 x-classes: the deterministic walk cycled within non-table points. Correction: add cycle detection or a documented step cap to S1 and log `stuck_walks`.

**10. Protocol/labeling deviations.** `protocol` string says "SEF-IC/v1" (should be v1.2); contexts omit the `experiment-seeds/v1.2 ` prefix; per-arm S3 randomness is drawn under the `holdout` phase, which §7 reserves for target selection (add a `descent` phase); the B order certificate should state that §2's n>4√p condition is not met and exhaustive counting substitutes; `relation_verification` lacks an explicit `semaev_zero: true` per row (§4 requires S₃=0 re-verification).

## 5. Verdict

The B run is internally consistent and its certificates are independently reproducible by hand: counts 16/8/4, f_B=0, ranks 4/4/2/2/2, solution (5,2,3,12), fold-consistent OI/T solution (5,11), transport increment 0. The A run reproduces 36/12/4 and the Rnd solution (5,6), but its rank failures are a structural artifact of one-relation-per-key lookup at p=7, not a cap. Neither run supports any H_A, H_B, N_*, E_* or scaling statement; the blocked list in RESULTS_DIAGNOSTIC is accurate except for the two mislabeled items (W "square-root coefficient" and A "rank-capped") and the overstated "three natural targets verified". All of the above is [pcc:unverified].
