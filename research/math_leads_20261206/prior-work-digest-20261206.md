# Prime-field ECDLP prior-work digest — compiled 2026-12-06

Purpose: a single map of what has already been investigated, so the next
mythos-5-1/5-2 lead-generation round (math-framed, not cryptanalysis-framed)
can be steered onto genuinely new ground. Sources: the strategic-ecdlp lead
program, the operator's measured state, the delphi pipeline goal briefs, the
pdp-lattice task, the cryptanalysis repo's ACTIVE ledger, and the isogeny-labs
repo summary.

## 1. The strategic-ecdlp lead program (2026-12-01 to 2026-12-06)

- 216 paired model runs (claude-mythos-5-2 x gpt-6.2-astra), 15 angles,
- 648 individual lead write-ups (each run's synth kept its top 3), all readable under runs/.
- Only 5 near-duplicate titles across the whole corpus; coverage is broad, not repetitive.
- Verdict trend: passes from 2026-12-06 onward repeatedly return 'all three weak,
  decision value only' on complex-multiplication, cover-decomposition and wildcard
  angles. The current angle set is close to exhausted.

## 2. Measured state and closed negatives (operator-owned)

Instance: p = 2^31 - 1, a = -3, b = 21, n = 2147487637 (prime), B = 1536.
Gate: charged IC < 170.113 ms over a 1024-target corpus vs shared BSGS
(setup 103.84 + online 66.27 ms).

Current frontier (2026-12-01, anchor64): 48-anchor x 32-stride base with 49
unknown logs; charged 111.191 ms (ratio 0.6536), rank 49/49, 1024/1024 targets
verified, median of 5 = 138.0 ms on a load-93 host. Bottlenecks now the
pair-graph build (~41-46 ms) and the 1024-target descent (~67-69 ms).

Scaling: relation-stage log-log slope alpha = 0.716 [0.700, 0.732] vs rho 0.500;
stay-in-F_p Semaev-class IC has a cost floor Omega(p^(2/3)); no fit of this family
reaches alpha < 1/2. A subexponential claim needs a relation source whose own
alpha is below 1/2.

Closed negatives (do not re-propose without a new mechanism):
- exact 2^31 bitmap membership (6.09 vs 4.24 ns, +50 ms build); 2^24 prefilter;
  packed graph value (-2.1 ms only);
- signed-pair family x(P_i - P_j): 1.62x fewer trials but doubled table+probe;
- rank-tail via DSU/components: the p31 pair graph is one component;
- rational x = a/b bases: yield a function of B alone; a/b targets not enriched;
- B sweep closed at 1536 (1344/1536/1728/1920 medians 91.9/70.7/73.1/92.7 ms);
  anchor/stride split closed within noise at 48/32;
- field-multiply / Mersenne-fold audit: no div/idiv in the hot ranges;
- anchor compression: already derived; do not re-derive.

## 3. Prior delphi programs and audited no-gos

- 2026-11-05/06 pipeline goals: lattice/Jochemsz-May recovery of planted Semaev
  S_4 roots killed by the JM heuristic (beta <= 1/8, density-one roots);
  degree-controlled relation generation and structured bases h^(-1)(mu_N),
  deg h <= 4 left as a d_reg-scaling falsification test, no measured gain;
  FAM-1 never fully specified. The 100-idea round (2026-11-06) recommended
  candidate 50 (elimination making relation generation cheaper) as the one to test.
- 2026-12-03 pdp-lattice task: Coppersmith/Howgrave-Graham lattice relation
  source, double-audited (mythos-5.1 + astra). Result: lambda_1 = p^t in the
  C_t family via a surviving-pivot proof, so even exact SVP gives no strict HG
  norm certificate at B; GH-admissible X is ~2-6. One surviving evasion candidate
  (7-dimensional truncated fiber lattice per guessed pair, 91 x C(1537,2)
  reductions per target) is unpriced on yield.
- 2026-12-02 three chased leads, all FAIL with obstructions named: L1
  Riemann-Roch L(nO) principal-divisor relations (rr/rrsub), L2 xedni-style
  lifted-point relation collection, L3 rho walks with distinguished-point
  relation harvesting.

## 4. cryptanalysis repo families (isogeny-labs), near and older

- P-192 quartic / bielliptic / horizontal-fiber / antipodal-secant factor bases
  (2026-11-28/29): closed ranks measured (1,648 on 4,944 cols; 3,664 residual;
  936 expanded), subgroup-closure constraint 9.64e-48 uniform-sum yield; no solve.
- M31 signed-pair / known-log MITM (2026-11-27/28): B256 panels beat archived rho
  but lost to the stronger same-target BSGS control; torus, single-generator
  anchor, B512, paired x-filter all missed gates.
- PKM p^k-tower / Kummer / isogeny presentations: gains only m = 2-4; m >= 5
  unsupported (dense presentation does not fit).
- ic hec high-genus engine (genus 2-32, hyperelliptic/trigonal/superelliptic/
  Picard/plane quartics, F_q up to 256-bit, Pohlig-Hellman and Frobenius
  accelerations) — infrastructure; honest headline across ~4,850 priced runs:
  IC never beats rho on prime-field or prime-degree binary curves.
- Actively open in the repo right now (2026-12-06): growing-m genus-2 m-sum and
  support-coverage instruments, class-group composition growth, FPPR Eurocrypt
  2012 slide-deck leads, hyp-quartic-ic-rho task.

## 5. What the latest mythos/astra verdicts say is still missing

- CM angle: a cheap non-sign endomorphism action with verified witness recovery
  that displaces more charged work than it adds; factor-base closure under
  small-order scalars unmeasured.
- Cover angle: a target-conditioned selector with verified witness recovery;
  the descent probe model (910 probes/target, 1.1e-3 per probe) needs
  re-derivation from the ledger; the genus-2 kill rests on a wrong exponent
  attribution and should be re-based.
- Wildcard: measured Coppersmith reach re-aimed at m >= 5 (T_dec <= 5 ops,
  beta >= 1/5); a sub-Bezout m-sum decomposer; a coordinate-to-witness source
  outside the closed 2ST family.

## 6. Appendix: every lead title generated 2026-12-01 to 2026-12-06, by angle


### accounting-audit — 48 leads, 48 distinct (models: astra, mythos)

- [2026-12-03] Answer-key and seed-selection assertions (#8 + #5)
- [2026-12-02] BSGS setup parity — retain the cold comparison
- [2026-12-01] Charge trials to rank-full index, not to the round budget (#2)
- [2026-12-01] Check that both arms buy the same result
- [2026-12-06] Check the shared-BSGS denominator
- [2026-12-03] Check verification scope, not setup amortization
- [2026-12-01] Cold-corpus charge reconciliation — closed
- [2026-12-03] Comparator arithmetic parity (#6)
- [2026-12-03] Comparator build re-price at equal kernel (absorbs 2, 5, 7)
- [2026-12-03] Comparator retuned to the cheapest same-corpus BSGS (#4)
- [2026-12-04] Comparator tuning check (was #4)
- [2026-12-06] Enforce the setup subtotal
- [2026-12-01] Gate and IC on a common baseline (#3)
- [2026-12-02] IC descent through the BSGS probe kernel (direction #2)
- [2026-12-02] IC setup charge — closed
- [2026-12-03] Independent rho agreement
- [2026-12-01] Independent rho agreement — not established
- [2026-12-01] Interleaved ABAB paired medians on one pinned core (#2)
- [2026-12-03] Ledger completeness and symmetric verification (#4 + #2)
- [2026-12-02] Matched BSGS build charge
- [2026-12-02] Matched-statistic cold comparison
- [2026-12-06] One-harness row reconciliation
- [2026-12-03] Pair the cold-corpus receipts
- [2026-12-06] Paired ABAB comparator
- [2026-12-03] Paired BSGS/IC timing on one host at load 93 (#1, with #2/#3/#6 checklist)
- [2026-12-03] Paired cold-corpus timing
- [2026-12-04] Paired quiet-window gate with row reconciliation (was #3 + #5 + #7 + #8)
- [2026-12-03] Paired-window comparator retime (#1)
- [2026-12-01] Per-trial attribution of the descent's 72 ns (#7 ⊕ #3)
- [2026-12-03] Receipt reconciliation
- [2026-12-01] Reconcile rows to headline, resolving the elimination double-count (#1 ⊕ #6)
- [2026-12-03] Reconcile stage ownership
- [2026-12-03] Reconcile the BSGS denominator
- [2026-12-01] Reconcile the relation diagnostics without subtracting them
- [2026-12-02] Reconcile timer boundaries
- [2026-12-02] Rho verification — gate open, not a speed lead
- [2026-12-01] Same-code, same-allocator comparator (#1 ⊕ #5 ⊕ #4)
- [2026-12-02] Same-window interleaved timing (direction #4)
- [2026-12-06] Separate independent agreement from timing
- [2026-12-03] Separate timing clearance from rho agreement
- [2026-12-03] Shared-kernel rule for walk-engineering (absorbs 6, 7)
- [2026-12-02] Symmetric build kernel for the BSGS baby table (direction #1)
- [2026-12-03] Symmetric timer and paired-window protocol (absorbs 3, 4, 8)
- [2026-12-01] Tie the headline to the corpus clock
- [2026-12-06] Verification and allocation symmetry
- [2026-12-03] Verify the corpus denominator
- [2026-12-01] Warm-query reclassification — not a lead
- [2026-12-04] Window-content symmetry (was #1 + #2 + #6)

### algebraic-escapes — 42 leads, 42 distinct (models: astra, mythos)

- [2026-12-02] Arithmetic receipt bundle (#1, #2, #3, #4, #6, #7)
- [2026-12-02] Audit the genus-two fiber receipt
- [2026-12-05] Automorphism dividend accounting (negation is already spent)
- [2026-12-01] Bounded pairing-transfer screen (#6)
- [2026-12-02] Check the Weil-restriction diagonal
- [2026-12-03] Closure certificate script (#8, absorbing #3/#4/#6)
- [2026-12-04] Closure confirmation script (order, primality, embedding degree, j)
- [2026-12-04] CM-order structure as a rho constant (strike from CLOSED)
- [2026-12-03] Cover / Weil-descent floor (arithmetic kill, no run)
- [2026-12-02] Cover transfer (#3): reject the default solver, not the cover
- [2026-12-01] Degree-four image-base certificate (#8)
- [2026-12-01] Descent and covers: require an actual cheaper relation row
- [2026-12-02] Embedding-degree and anomaly receipt (direction #1)
- [2026-12-01] Embedding-degree and trace-zero control script (directions #4 + #3 bundled)
- [2026-12-01] Embedding-degree closure (direction 1, corrected)
- [2026-12-03] Embedding-degree measurement (#1)
- [2026-12-02] Endomorphism-ring certificate (direction #7)
- [2026-12-01] Endomorphism-ring closure (direction 8)
- [2026-12-03] Exact torus-degree certificate
- [2026-12-03] Explicit-cover admission gate
- [2026-12-04] Extension-embedding decomposition (E(F_p) ⊂ E(F_{p^k})) — price it to kill it
- [2026-12-05] Falsifier battery (converts hand closure into measured closure)
- [2026-12-01] Genus-two cover base-size gate (#5)
- [2026-12-02] Isogenous-model arithmetic (#8): the only direct timing candidate
- [2026-12-02] Isogeny displacement budget
- [2026-12-03] Isogeny row-displacement gate
- [2026-12-05] Isogeny-class endomorphism bound (zero-cost identity)
- [2026-12-03] One-second pari audit of the four isogeny/pairing invariants
- [2026-12-02] Pairing transfer (#7): compute the rejection certificate first
- [2026-12-01] Petit–Kosters–Messeng prime-field decomposition — measure the per-solve slope (direction #7)
- [2026-12-02] Screen the rational 3-isogeny destinations
- [2026-12-02] Structured-base Gröbner kill (#5, corrected N)
- [2026-12-02] Subfield and trace-domain check
- [2026-12-03] Summation-polynomial / Petit–Quisquater decision (measured negative, no run)
- [2026-12-01] Torus transfer: strengthen the existing lower bound for free
- [2026-12-03] Trace-zero coincidence check (#5) with corrected Joux–Vitse falsifier (#2)
- [2026-12-01] Trace-zero transfer: test preservation before pricing arithmetic
- [2026-12-02] Transfer-degree check
- [2026-12-01] Transfer-route exponent ledger (directions 3, 5, 6, 7)
- [2026-12-02] Xedni lift calibration (#8, corrected gate)
- [2026-12-02] Xedni price-kill (direction #8)
- [2026-12-01] Xedni replication (direction #8) — do not run

### amortization-1024 — 48 leads, 48 distinct (models: astra, mythos)

- [2026-12-01] Anchor-stride re-sweep after #1/#2 land
- [2026-12-03] Balanced handoff: 512/512, full capture
- [2026-12-03] Balanced handoff: thin before buffering
- [2026-12-01] Batch-inverted pair-graph build (direction #5)
- [2026-12-03] Batched verification via random-linear-combination MSM
- [2026-12-03] Batched-rho comparator across L (merges directions 1 and 7)
- [2026-12-03] BSGS giant-step per-probe diagnostic (#6)
- [2026-12-01] Bucketed insertion for the pair-graph build
- [2026-12-03] Cold paired decision
- [2026-12-01] Compress relation collection to 64 anchor logs
- [2026-12-01] Confirmed large-page graph backing
- [2026-12-01] Conjugate probe x(Q−rG) sharing the offset-table denominator
- [2026-12-01] Descent ns/trial split and 1,024-way batched descent (#4 ⊕ #8)
- [2026-12-02] Distinguished-point merge store (#1)
- [2026-12-03] Early handoff: 256 producers, 768 consumers
- [2026-12-02] Extend the solved dictionary after rank completion
- [2026-12-04] Full promotion with lazy witness resolution
- [2026-12-01] Gate re-price (directions #7 + #8, merged)
- [2026-12-01] Interleave existing chained descents
- [2026-12-04] Kuhn–Struik DP pool over the descent walks
- [2026-12-03] Kuhn–Struik multi-target rho as the amortized floor
- [2026-12-04] Like-for-like BSGS comparator at the IC's table size
- [2026-12-04] Lockstep descent with cross-target merging
- [2026-12-04] Multi-target DP-rho comparator (frontier audit)
- [2026-12-01] No third qualifying lead
- [2026-12-02] Pair signed probes on a shared offset stream
- [2026-12-01] Plateau truncation (direction #1, with #2 as fallback)
- [2026-12-01] Prune within-anchor pair construction
- [2026-12-04] Quarter-rate promotion
- [2026-12-04] Radix-partitioned flat pair table
- [2026-12-01] Re-price the gate with a complete batched-rho run
- [2026-12-03] Re-price the shared BSGS comparator
- [2026-12-02] Reconstruct the ordinate only on a match
- [2026-12-02] Relation walk folded into the lock-step kernel (#7)
- [2026-12-03] Round-based generate→partition→join descent
- [2026-12-01] Screen doubled-chain setup replacement for residual-rank yield
- [2026-12-02] Shard graph insertions by radix prefix
- [2026-12-02] Share a denominator across signed probes
- [2026-12-01] Shared-denominator mirror probe (#1 ⊕ #7)
- [2026-12-03] Signed-offset tiled descent
- [2026-12-03] Staged sort-merge descent with lane refill (#1 + #5)
- [2026-12-04] Substitute promoted trials for pair emits
- [2026-12-01] Targets as tagged table entries (#2)
- [2026-12-02] Tile by offset rather than by active target
- [2026-12-01] Two-core descent over one immutable graph
- [2026-12-02] Two-pass prefetched probe inside lock-step descent (#3)
- [2026-12-01] Use corpus targets rather than external anchors
- [2026-12-04] Verify batching / attribution of the 28 ms descent excess

### base-design — 48 leads, 48 distinct (models: astra, mythos)

- [2026-12-02] Addition-chain base generation — conditional engineering rider
- [2026-12-04] Anchor-major emit order as a free input to partitioned inserts
- [2026-12-02] AP-only table (#7) — weak
- [2026-12-05] B-balance closure (zero take)
- [2026-12-01] Certify and price the Sidon replacement (#1–#3)
- [2026-12-02] Certify the hit set of the actual probe
- [2026-12-05] Certify the pair builder, not a random-base speedup
- [2026-12-02] Certify the single-anchor coverage ceiling
- [2026-12-01] Close fixed-family coverage
- [2026-12-02] Closure audits: discriminant factorization + key-count census (directions #3, #2, #4, #7)
- [2026-12-05] Collapse the relation system to one anchor
- [2026-12-04] Collision-ceiling audit across rungs
- [2026-12-01] Count incumbent coverage before building anything (#4, #7)
- [2026-12-03] Coverage certificate (measurement only, zero speedup)
- [2026-12-03] Coverage over a walk, not at one probe
- [2026-12-02] Degenerate direct-chain base as the pair-structure falsifier (direction #8)
- [2026-12-03] Enumerated coverage and the cap (directions #2 + #3)
- [2026-12-01] Erdős–Rényi coverage fit on the frozen 5,533-hit trace (direction 4)
- [2026-12-02] Global pair-sum code, gated by the frontier’s actual coverage
- [2026-12-01] Harvest pair-table x-collisions as free rows (stacks on #1)
- [2026-12-05] Hit-rate reconciliation, 1/855 vs 1/910 (count check, ≤ 4 ms)
- [2026-12-05] Interval base — the only base with a coverage proof (credit: amortization-1024 #2)
- [2026-12-02] M re-sweep under the flat-relations ledger (direction #1, absorbing #5)
- [2026-12-05] Measure the frontier’s actual coverage deficit
- [2026-12-01] No independent second lead
- [2026-12-01] No independent third lead
- [2026-12-03] One grounded row for the common anchor
- [2026-12-03] Paired first-hit descent replay
- [2026-12-03] Parameterized-base kill by the same dedup (direction #7)
- [2026-12-03] Pre-build feasibility bound for the allowed base family
- [2026-12-02] Price perfect coverage against random bases
- [2026-12-02] Price the single-anchor setup independently
- [2026-12-04] Prune same-anchor blocks
- [2026-12-01] Re-tune table size S after the walk collapses
- [2026-12-02] Replace the 32 strides on each of the 48 anchors
- [2026-12-02] Replay corrected blocks with paid restarts
- [2026-12-01] Replay through actual rank (#5, #6, #8)
- [2026-12-02] Same-rank matched walk — attribution control, not another speedup
- [2026-12-01] Scalar-class anchors, 64 unknowns (direction 1 ⊕ sweep 2)
- [2026-12-01] Scalar-orbit base F = C·F0, |C|=8, |F0|=192
- [2026-12-03] Shifted global ruler with an exact coverage gate
- [2026-12-03] Sidon (B₂) stride set
- [2026-12-02] Sidon stride set (#1)
- [2026-12-03] Sidon strides per anchor (direction #1)
- [2026-12-01] Sidon-anchor calibration arm (direction 3)
- [2026-12-03] Single-probe closure: no implementation
- [2026-12-03] Skip collapsed emits (fallback, exclusive with #1)
- [2026-12-02] Table-size re-optimization under the anchor regime (#2)

### complex-multiplication — 24 leads, 24 distinct (models: astra, mythos)

- [2026-12-06] Adopt the probe-rate reconciliation before quoting "72 ns"
- [2026-12-06] Automorphism comparator fixture (j = 0 at 31 bits)
- [2026-12-06] Bound the GLV-addressable time without building GLV
- [2026-12-06] Bound the scope of the transfer claim
- [2026-12-06] Certify embedding degree beyond k = 2
- [2026-12-06] Certify the CM order and its units
- [2026-12-06] Certify the discriminant arithmetic
- [2026-12-06] Certify the transfer degree
- [2026-12-06] Check what a CM image contributes to a relation
- [2026-12-06] Correct the scalar-action closure
- [2026-12-06] Endomorphism-labelled second descent direction
- [2026-12-06] Enforce the independent-relation accounting rule
- [2026-12-06] Measure factor-base closure under small-order scalars
- [2026-12-06] One-shot PARI certification of every reopen condition
- [2026-12-05] Parameter falsifier script
- [2026-12-06] Re-base the CM closure on the corrected ledger
- [2026-12-06] Recover a descent witness from a CM image
- [2026-12-06] Remove pair emits before materialization
- [2026-12-06] Replace relation trials with independent CM relations
- [2026-12-06] Resolve the conductor on the actual curve
- [2026-12-05] Scalar-orbit equivalence-class count
- [2026-12-06] Separate the discriminant bound from an evaluation price
- [2026-12-06] Strike the endomorphism-cost claim as a load-bearing argument
- [2026-12-05] Twist and F_{p²} guard

### cost-per-trial — 48 leads, 48 distinct (models: astra, mythos)

- [2026-12-01] 4-way prefix-product ILP in the build's batch inversion (dir 3)
- [2026-12-04] 8-lane fold walker (descent arithmetic)
- [2026-12-04] Adds-only sink kernels (build + descent step)
- [2026-12-01] Amortize inversion before tuning the inverse
- [2026-12-01] Batch descent inversions over precomputed offsets
- [2026-12-03] Bucketed two-pass insert (#5)
- [2026-12-02] Build split, then counting-sort layout (#2 → #6)
- [2026-12-04] Chain interleave → lazy-reduced 2-lane kernel
- [2026-12-02] Change relation-inversion batch cadence
- [2026-12-01] Conjugate probes sharing one denominator
- [2026-12-01] Dispatch elimination only on hits
- [2026-12-03] Fixed inversion chain versus the incumbent
- [2026-12-04] Four independent inversion chains
- [2026-12-04] Four-lane walk update
- [2026-12-03] Interleave independent batch-product chains
- [2026-12-03] Interleave independent walk chains
- [2026-12-01] Interleave the walk and stripe batch inversion
- [2026-12-01] Interleaved walk: Mersenne fold + M-way batch inversion (merges #1, #2, #3)
- [2026-12-01] Key-only probe table with deep software prefetch (#5)
- [2026-12-03] Lazy addition reduction, with Montgomery multiplication unchanged
- [2026-12-04] Mersenne fold for `Fp::mul`
- [2026-12-03] Mersenne-31 multiply, gated by the arithmetic floor (#2 + #3 + #7)
- [2026-12-04] Mersenne-fold + AVX2 pair-sum kernel (build arithmetic)
- [2026-12-01] Montgomery batch 2 → 128 (#3)
- [2026-12-02] Native 2³¹−1 fold replacing Montgomery REDC (#3, with #4 rider)
- [2026-12-03] NEON 4-wide affine step over 8 interleaved inversion chains (#4 + #5)
- [2026-12-03] NEON active-lane descent (rider on #6; conditional)
- [2026-12-04] Normalize four lanes into the existing lookup
- [2026-12-03] Overlap normalization and unchanged-table lookup
- [2026-12-01] Pair-graph build with row batch inversion (#7)
- [2026-12-01] Pipeline normalization and full-graph probes
- [2026-12-01] Pipeline normalization and probing
- [2026-12-01] Probe: batch prefetch ⊕ huge pages (#4 ⊕ #5)
- [2026-12-04] Radix-partitioned streaming inserts (build)
- [2026-12-02] Remove proven redundant walk corrections
- [2026-12-02] Separate normalization from probes
- [2026-12-02] Shorter dependent inverse as lock-step fallback (#8)
- [2026-12-03] SoA batched pair-graph build (absorbs #2, #4)
- [2026-12-01] Specialize the walk kernel, then test independent lanes
- [2026-12-03] Streaming partition of Build emits (#6)
- [2026-12-02] Stripe batch inversion
- [2026-12-03] Tune inversion batch cadence
- [2026-12-01] Two-pass partitioned hash build (dir 2, gated by dir 1)
- [2026-12-01] Vectorize graph-entry arithmetic — attribution gate only
- [2026-12-02] Vectorize independent relation walks
- [2026-12-02] Vectorize independent walk updates
- [2026-12-01] Walk arithmetic: Mersenne fold ⊕ step-index log (#1 ⊕ #2)
- [2026-12-01] x-only descent probe step (dir 8, rider on the offset-table descent)

### cover-decomposition — 27 leads, 27 distinct (models: astra, mythos)

- [2026-12-06] Audit target-dependent translate selection
- [2026-12-05] Bound witnesses on the pullback image
- [2026-12-06] Certify the scope of the coverage bound
- [2026-12-06] Check for a target-to-witness path
- [2026-12-06] Check that the (2,2) glue exists for the fixture
- [2026-12-06] Check which population the closure counts
- [2026-12-05] Correct the cover-existence premise
- [2026-12-06] Correct the exponent ledger
- [2026-12-06] Correct the genus-2 exponent line
- [2026-12-06] Derive the descent probe model from the ledger
- [2026-12-05] Implicit-test cost microbench (prices the reopen condition's second half)
- [2026-12-06] Isogeny-class and Weil-restriction guard script
- [2026-12-05] Isogeny-class invariant check (paper, zero cost)
- [2026-12-06] Kummer-surface implicit test, timed against the 4.24 ns probe
- [2026-12-06] Measure the cover-IC comparator unit cost
- [2026-12-06] Measure the genus-2 op cost at p = 2³¹−1
- [2026-12-06] Measured hit-rate exponent on the glued genus-2 cover
- [2026-12-05] Price a free choice of lift via the norm
- [2026-12-06] Price a pooled-translate index before building it
- [2026-12-06] Price a verified witness against the probes it replaces
- [2026-12-05] Rationality and cost battery (converts a wrong-on-paper closure into a measured one)
- [2026-12-06] Re-base cross-angle sentences on their owners' current closures
- [2026-12-06] Re-base the genus-2 kill on the correct exponent
- [2026-12-06] Reconcile probes with lookups
- [2026-12-06] Reconcile the per-probe hit rate with the probe ledger
- [2026-12-06] Resolve the pair-table denominator
- [2026-12-06] Retire the two measured negatives into the ledger

### descent — 48 leads, 48 distinct (models: astra, mythos)

- [2026-12-04] 3-sum MITM descent step (alternative to #1)
- [2026-12-03] 8-byte descent slot (#4)
- [2026-12-06] Admit one quarter of trace keys (#5)
- [2026-12-02] Batched verification by random linear combination
- [2026-12-01] Bucketed pair-table inserts (#3)
- [2026-12-03] Build split and sort-into-bucket (prior lead, re-gated)
- [2026-12-02] Cancel work after the first usable hit
- [2026-12-01] Close the 28.5 µs/target fixed overhead (#4)
- [2026-12-03] Coarse-bin selector, conditional on sort cost
- [2026-12-02] Collapse same-anchor emissions (#2)
- [2026-12-02] Cross-target relative edges via per-target strides (#1, simplified)
- [2026-12-06] Delete per-probe normalization (was #5, split-conditioned)
- [2026-12-04] Descent probe sub-row instrumentation + inversion batching
- [2026-12-02] Descent-probe gap diagnostic and batched-kernel port (#3, with #8 as its payload)
- [2026-12-04] Deterministic walk with distinguished-point reuse across targets
- [2026-12-02] Distinguished-point walk descent replacing table + relations (#5 reversed)
- [2026-12-01] DP merge of descent into setup trails (#2 + #3 stacked)
- [2026-12-01] Early stop + retry rows (#1 ⊕ #8)
- [2026-12-03] Exact-gap selective repair
- [2026-12-02] Fill tail batches with disjoint offsets
- [2026-12-03] Free-placement ceiling before implementation
- [2026-12-06] Freeze 128 solved traces in the pair table (#1 + #3)
- [2026-12-01] Generate same-anchor stride sums once (#4)
- [2026-12-01] Harvest duplicate-key relations during setup (#1)
- [2026-12-03] Huge-page backing of the pair table (#1)
- [2026-12-02] Insert relation-walk points rG as single-point entries
- [2026-12-03] Join unfinished trails, conditional on #2’s trace
- [2026-12-03] k-major batched descent gate (prior lead, now the angle's gate)
- [2026-12-01] Merge targets by verified differences (#2)
- [2026-12-02] Pair opposite descent offsets (#5)
- [2026-12-01] Precomputed rG table with per-target batch inversion (#1 ⊕ #2 rider)
- [2026-12-01] Random-coefficient MSM verification (#5)
- [2026-12-06] Refresh the fused table every 32 completions (#4)
- [2026-12-03] Reuse completed trails at distinguished points
- [2026-12-02] Reuse relation-walk points as descent entries (#1)
- [2026-12-01] Reuse resolved relation-trial points (#1)
- [2026-12-03] Reuse the relation trials as grounded descent entries
- [2026-12-02] Salvage relation trials, screened for stride overlap
- [2026-12-01] Sample labeled setup checkpoints (#4)
- [2026-12-06] Second probe per step (was #2)
- [2026-12-02] Separate probe keys from witness payloads (#4)
- [2026-12-02] Signed target linking (#3, including its #1 prerequisite)
- [2026-12-06] Split, then batch the descent kernel (was #1)
- [2026-12-03] Stride-chain emission with batched inversion, then B re-sweep (#3 + #2)
- [2026-12-02] Suppress forced same-anchor duplicates (#7)
- [2026-12-01] Two signed probes per denominator (#3)
- [2026-12-02] Two-pass partitioned pair-graph build
- [2026-12-03] x-only build emits (rider)

### experiment-design — 36 leads, 36 distinct (models: astra, mythos)

- [2026-12-03] Active-lane batched descent
- [2026-12-03] Active-lane batched descent (k-major, order-preserving)
- [2026-12-01] Batch descent inversions over 8,192 precomputed offsets
- [2026-12-02] Batch live inversions across 32 targets
- [2026-12-04] Batch-inversion sub-row rider (from #1 instrumentation)
- [2026-12-01] Batched inversion over a precomputed rG table (dirs 1⊕2⊕3⊕5–8)
- [2026-12-03] Bounded-tile prefetch, T = 32
- [2026-12-03] Bounded-tile prefetched descent (the A/B)
- [2026-12-04] Build insert-loop port (#6)
- [2026-12-04] Close the setup double-count on source
- [2026-12-02] Combined first-hit replay
- [2026-12-03] Comparator re-price at equal kernels
- [2026-12-03] Counting-sorted packed table with deferred y₃ (fallback)
- [2026-12-04] Descent four-row profile with batch-width CSV
- [2026-12-04] Descent probe stall A/B (huge pages + interleaved prefetch; #1–#5)
- [2026-12-04] Descent-stage attribution
- [2026-12-04] Eight-ahead prefetch in live descent
- [2026-12-04] Hash-vs-sorted-key probe microbench (consistency check)
- [2026-12-03] Independent rho gate
- [2026-12-02] Interleave targets with scalar inversions
- [2026-12-02] Live-width normalization replay
- [2026-12-02] Lock-step descent, equivalence, paired A/B, gate (directions #4–#7)
- [2026-12-03] Longer tile, T = 64
- [2026-12-04] Matched lookup replay
- [2026-12-02] Matched-kernel comparator (direction #8)
- [2026-12-03] Matched-prefix headroom diagnostic
- [2026-12-02] Ordered probe replay
- [2026-12-01] Ordered-trace equivalence
- [2026-12-01] Paired cold-total decision
- [2026-12-03] Per-probe cost decomposition (go/no-go for batching)
- [2026-12-03] Pre-coding phase decomposition (the 3-hour falsifier)
- [2026-12-03] Short tile, T = 16
- [2026-12-01] Software prefetch of the 64 probe lines (dir 4)
- [2026-12-02] Suppress forced same-anchor duplicates
- [2026-12-02] Three-way falsification before any rewrite (directions #1–#3)
- [2026-12-01] Two signed probes per inverse (fallback if #1's attribution kills, or stacked on it)

### meta-rank — 42 leads, 42 distinct (models: astra, mythos)

- [2026-12-04] Accounting reconciliation
- [2026-12-03] Active-lane batched descent
- [2026-12-01] Amortized descent inversion (lockstep W=64 ⊕ precomputed rG table)
- [2026-12-02] Batch and compact descent lanes
- [2026-12-03] Bounded-tile prefetch for descent
- [2026-12-01] Bucket-staged graph inserts
- [2026-12-03] Counted contiguous pair buckets
- [2026-12-03] Counting-sort pair-graph build
- [2026-12-03] Descent kernel riders (bucketed-hash probe, paired-offset tiles, 1.5-mulmod)
- [2026-12-03] Descent rider bundle (no separate credit)
- [2026-12-01] Early stop at rank ≈1531 ⊕ retry rows
- [2026-12-01] Early-stop descent with retry rows
- [2026-12-03] Exact-gap selective repair
- [2026-12-01] Field-multiply audit → Mersenne-31 fold
- [2026-12-03] First-hit-screened relation salvage
- [2026-12-04] Four-chain prefix product, one inversion (#7)
- [2026-12-02] Interleave targets and batch live inversions
- [2026-12-03] k-major batched descent (1,024 lanes, one inversion per step)
- [2026-12-02] Lock-step descent with batch inverse and compaction
- [2026-12-03] Lock-step prefetched descent
- [2026-12-03] m = 3 closure: d_reg and tableless three-summand decision
- [2026-12-04] Memory-stall lead (prefetch chunks + huge pages + stride-chain re-sweep, charged jointly)
- [2026-12-02] Merged BSGS audit: symmetric build *and* symmetric descent kernel
- [2026-12-01] Offset-table descent
- [2026-12-04] Paired cold-corpus timing with rho arm (control, not a speedup)
- [2026-12-03] Paired-offset tiles
- [2026-12-02] Partition pair-graph inserts
- [2026-12-01] Probe harness ⊕ interleaved/prefetched probes ⊕ chain-length column
- [2026-12-04] Probe-budget (merged sorted-key + descent anomaly)
- [2026-12-04] Reduce memory stalls on descent probes
- [2026-12-02] Replay the usable-rank prefix
- [2026-12-04] Reuse grounded relation states
- [2026-12-02] Reuse labeled relation points for descent
- [2026-12-01] Same-code, same-allocator comparator
- [2026-12-01] Scalar-orbit compression
- [2026-12-01] Signed duplicate-key rows
- [2026-12-04] Sorted-merge probe fallback
- [2026-12-04] Split the batch-inversion prefix chain
- [2026-12-02] Suppress same-anchor duplicates before addition
- [2026-12-01] Two signed probes per denominator
- [2026-12-01] Two signs per denominator
- [2026-12-02] Two-pass partitioned pair-graph build

### multi-sum — 48 leads, 48 distinct (models: astra, mythos)

- [2026-12-01] 2+1 MITM probe loop, repriced (#1 + #8 merged)
- [2026-12-01] 65-wide affine potentials for the forest solve (#5)
- [2026-12-05] Admission test for a genuinely new implicit decomposition filter
- [2026-12-02] Anchor-shared-denominator hybrid (direction #8)
- [2026-12-02] Bucketed lookup with early stopping
- [2026-12-03] Calibrate the tableless decision budget before testing a solver
- [2026-12-01] Conditional table-size bracket
- [2026-12-02] Distinct-anchor quadruple table
- [2026-12-02] Distinct-anchor triple table
- [2026-12-02] Eliminator admission test
- [2026-12-03] Emit both relative signs per final addition
- [2026-12-02] Empirical identity receipt: probes per completion vs k
- [2026-12-03] Enumerative tableless baseline (gap measurement)
- [2026-12-05] Explicit 3-sum table at B = 192 with anchor base
- [2026-12-02] Exponent re-fit on the live frontier (direction #7)
- [2026-12-03] Four-anchor table as a competing implementation
- [2026-12-02] Four-list materialization
- [2026-12-01] Full 3-sum table at B=193 (direction 1 ⊕ 6)
- [2026-12-03] Grounding and sign audit
- [2026-12-01] Hits-to-rank for 2+1 rows (#6)
- [2026-12-02] Index-calculus slope receipt (2/3 vs 1/2)
- [2026-12-02] Joint elimination — feasibility screen only
- [2026-12-05] k = 3 merge microbench (settling test)
- [2026-12-04] k=3 inner-loop probe cost (sorted-merge probes)
- [2026-12-01] Locate the crossover with a size-matched pair control
- [2026-12-01] Materialized quadruples at \(B=71\)
- [2026-12-01] Materialized triples at \(B=191\)
- [2026-12-05] Measure the equal-budget interval-table crossover
- [2026-12-01] Memory-balance sweep ⊕ 4-sum arm (directions 5 ⊕ 4)
- [2026-12-03] MITM 3-sum descent certificate
- [2026-12-03] MITM 3-sum descent confirming run (kill measurement, not speedup)
- [2026-12-04] Offline 3-sum coverage count (confirms 2,730 without charging descent)
- [2026-12-03] Prefix-filtered 3-sum enumeration (B-shrunk T_3, parity check)
- [2026-12-02] Prefix-reuse triple emitter
- [2026-12-01] Relation-row exponent at M = p^{2/3} (direction 7)
- [2026-12-03] Right-sized three-anchor table
- [2026-12-04] Rung-scaling check of probes/hit for k=3 (exponent bookkeeping)
- [2026-12-02] Sort-merge batched descent (k-sum reformulated as stream)
- [2026-12-03] Store a partial witness; finish it only on a hit
- [2026-12-02] Table-scan descent (direction #5)
- [2026-12-03] Table-size rebalance B ≈ 1744 (≤4 ms, constant-factor)
- [2026-12-01] Test four-anchor quadruples as a fallback
- [2026-12-01] Test three-anchor triples for usable rank
- [2026-12-05] Test whether batching, rather than decomposition, buys the online saving
- [2026-12-02] Three-list materialization
- [2026-12-05] Wagner k-list paper kill (join-key argument)
- [2026-12-02] Whole-query constrained-solver falsifier
- [2026-12-03] |T| retune to 1.49 M (B = 48 anchors × 36 strides)

### rank-and-hits — 45 leads, 45 distinct (models: astra, mythos)

- [2026-12-01] 128-wide batched anchored walks with batch prefetch (#4)
- [2026-12-02] Admit a new encoding only on time to verified rank
- [2026-12-01] Anchored relation walks ⊕ nullspace-anchored retries (#1 + #2 + #5)
- [2026-12-02] Audit alternate witnesses at already-paid hits
- [2026-12-02] Audit the frontier stopping point
- [2026-12-03] Audit the zero-cost relations bound
- [2026-12-01] B-probe descents, pipelined (directions #8 + #7, merged)
- [2026-12-03] Build-collision relation harvest
- [2026-12-03] Build-collision rows as a seed, not a replacement solver
- [2026-12-02] Check for paid work after the last pivot
- [2026-12-03] Check the provenance of the reported tail
- [2026-12-02] Count closure of the 1,537-row rank tail
- [2026-12-05] Count-model calibration across primes (prerequisite, zero take)
- [2026-12-01] Defer elimination to one end-of-walk solve (#3, repriced)
- [2026-12-04] Dependent-hit provenance (is 1.73 hits/row structural or random?)
- [2026-12-02] Early termination at first rank-49 attainment
- [2026-12-03] Early termination of the Relations row at rank 49
- [2026-12-02] Fold relation trials into the lock-step descent batch
- [2026-12-01] Harvest collisions before overwrite (#1)
- [2026-12-03] Hits-per-row and rank-tail scaling audit (guard, not a speedup)
- [2026-12-02] Hits-per-row extrapolation — not a mechanism
- [2026-12-03] Hits-per-row scaling check across rungs (27/29/31-bit)
- [2026-12-02] Hits-to-rank-49 variance census
- [2026-12-03] Known-log anchors: test whether the relations row is needed
- [2026-12-03] Known-log-anchor control as the angle's upper bound
- [2026-12-01] Mixed-parent pivots (#2)
- [2026-12-02] Prefix-rank early stop — queued, not a new lead
- [2026-12-02] Price the dependent hits before proposing a filter
- [2026-12-03] Rank-49 early-termination audit from the saved log
- [2026-12-02] Rank-49 stop-index audit
- [2026-12-04] Rank-saturation trace (bounds early termination)
- [2026-12-04] Rank-tail risk across cold seeds (robustness, not speed)
- [2026-12-02] Rank-targeted early stop (already queued under relation-source — not double-counted)
- [2026-12-02] Rank-yield closure audit (decision value only)
- [2026-12-02] Receipt check that the stage bound is 108.181 ms
- [2026-12-05] Relation walk as descent control (hits/row calibrates the 72 ns anomaly)
- [2026-12-02] Replace the random rank tail with targeted anchor descents
- [2026-12-02] Retired 1,537-row tail — no live work
- [2026-12-01] Signed union-find rank maintenance (direction #4)
- [2026-12-03] Stop at the first sufficient paid checkpoint
- [2026-12-03] Stop at the first sufficient rank-49 prefix
- [2026-12-01] Stop on certified functionals (#5)
- [2026-12-02] Switch sources only when the rank tail justifies it
- [2026-12-01] Tail closure by S-probe on the unchanged pair table (direction #2, with #5 as its gate)
- [2026-12-05] Unknown-count collapse: u = 49 → 1 deletes the angle's rows by construction

### relation-source — 45 leads, 44 distinct (models: astra, mythos)

- [2026-12-02] Anchor-targeted rank pinning (direction #2)
- [2026-12-04] Audit whether descent needs the pair table
- [2026-12-04] Bound the relation-only saving
- [2026-12-01] Buy the eight residual pivots with a scalar bank
- [2026-12-02] Capped extraction on uniform shifts
- [2026-12-03] CM-discriminant check (#7)
- [2026-12-02] Convert verified witnesses into usable rank
- [2026-12-04] Descent-trail recycling inside the IC (#2) — weak, conditional
- [2026-12-03] Distinct-coverage gate for a uniform source
- [2026-12-04] Exponent crossover sweep (#8)
- [2026-12-01] Full-base multi-target rho with scaling fit (#2 ⊕ #8)
- [2026-12-04] Half-table descent scaling (falsification of "table is consumed by descent")
- [2026-12-02] Hit-gap uniformity receipt (direction #3)
- [2026-12-03] Independent-row generator — screened out
- [2026-12-01] Intake lock: the "900 trials/row" misattribution
- [2026-12-03] Known-log anchors (merged #1 + #2)
- [2026-12-03] Known-log anchors — conditional constant-factor win
- [2026-12-03] Known-log-anchor control
- [2026-12-02] Known-scalar anchors (direction #1)
- [2026-12-04] Kuhn–Struik multi-target rho as the charged comparator (#1 ∪ #3)
- [2026-12-02] No qualifying build-saving candidate
- [2026-12-02] No qualifying table-free candidate
- [2026-12-01] No qualifying table-free source
- [2026-12-01] No third lead
- [2026-12-04] Numeric reopening ticket for table-free sources
- [2026-12-01] Offset-doubled chain
- [2026-12-03] Pair-build deletion — screened out
- [2026-12-01] Plant 1,528 pivots and substitute to eight unknowns
- [2026-12-03] Rank gate for relations generated by construction
- [2026-12-01] Rank-tail rho on pivot-free columns (#1)
- [2026-12-01] Rank-targeted early stop of the relation search
- [2026-12-01] Rank-targeted stopping — outside the angle
- [2026-12-02] Rank-yield audit — decision value only
- [2026-12-01] Re-baseline the gate: multi-target rho on the 1024-Q corpus (#3)
- [2026-12-01] Relation-walk arithmetic rider (shares the descent inversion budget)
- [2026-12-02] Reuse the predicate for descent
- [2026-12-04] Screen future sources by rank, not hits
- [2026-12-03] Shrink the unknown count
- [2026-12-01] Single doubled chain
- [2026-12-01] Stream pair sums against a corpus shift bank
- [2026-12-03] Stride retune to T ≈ 1.5 M (#3)
- [2026-12-04] Sub-row ceiling confirmation (zero the relation row)
- [2026-12-03] Table rebalance for the descent (conditional)
- [2026-12-01] Tripled chain

### walk-engineering — 51 leads, 51 distinct (models: astra, mythos)

- [2026-12-02] 4-lane Mersenne SIMD batched add + inversion (#3, corrected)
- [2026-12-02] Adjacent-center descent windows (#2)
- [2026-12-02] Arithmetic/memory split of both walks (#1 + #8's split)
- [2026-12-01] Audit runtime odd-stride construction (#5)
- [2026-12-02] Balanced batch-inversion tree (#3)
- [2026-12-02] Batch affine inversions across active targets
- [2026-12-01] Bound the cost of r-adding dispatch (#2)
- [2026-12-05] Bucketed sequential emit for the pair-table build
- [2026-12-05] Descent arithmetic: stride audit plus two probes per inversion
- [2026-12-03] Descent sub-row split (gate)
- [2026-12-01] Descents as 1,024 lanes of one progression (#6)
- [2026-12-01] Field-multiply audit (direction #2)
- [2026-12-01] Fixed-step progression + deferred mask, on a shared visited set (#1 + #5)
- [2026-12-03] Hoist ordinary-batch exception handling (#8)
- [2026-12-03] Huge-page table
- [2026-12-02] Interleave independent probes on one pinned core
- [2026-12-03] Interleave independent tiles
- [2026-12-03] Interleave prefix products within the existing batch (#7)
- [2026-12-03] Interleaved lanes with chunked software prefetch
- [2026-12-03] k-major batched descent (1,024 lanes, one Montgomery inversion per step)
- [2026-12-02] Lock-step descent with one Montgomery batch inverse per step (direction #1)
- [2026-12-05] Lockstep descent (one Montgomery-trick inversion per round across 1,024 targets)
- [2026-12-04] Lockstep descent with one inversion per 1,024 steps, fixed-addend chain (was #2 + #3)
- [2026-12-01] Lockstep descents, W=64 Montgomery trick (direction 2)
- [2026-12-02] Mask exceptional denominators
- [2026-12-03] Mixed Jacobian–affine stepping through lookup
- [2026-12-02] Montgomery-form keys, delete the normalize (#4)
- [2026-12-02] NEON two-lane Mersenne kernel for the lane loop (direction #4)
- [2026-12-02] Omit unused affine output \(y\) (#2)
- [2026-12-01] Overlap pending probes with existing walk work (#8)
- [2026-12-01] Overlap probe latency across two ready blocks (#8)
- [2026-12-05] Overlap two existing batches (#8)
- [2026-12-02] Paired graph-build emissions (#1)
- [2026-12-03] Paired-offset affine tiles
- [2026-12-05] Partitioned write-combining insert for the pair graph
- [2026-12-04] Phase-split prefetch in the lockstep descent (was #4)
- [2026-12-05] Pipelined probes across lockstep targets (gated, evidence against)
- [2026-12-05] Repair exceptional lanes only (#6)
- [2026-12-01] Row-batched pair build with partitioned inserts (direction 6)
- [2026-12-02] Share a denominator across midpoint probes (#1)
- [2026-12-02] Software prefetch in the post-inverse probe pass (direction #3)
- [2026-12-03] Sort-to-bucket Build (re-specified: no offset index)
- [2026-12-04] Sorted key array + L1 directory (was #6)
- [2026-12-03] Specialize observed constant-index runs (#5)
- [2026-12-02] Stripe inversion prefix chains (#8)
- [2026-12-05] Stripe the inversion chain (#7)
- [2026-12-01] Tile the inversion chains (#7)
- [2026-12-01] Tune inversion block length at fixed lane count (#7)
- [2026-12-01] Two probes per shared inverse (direction 1)
- [2026-12-03] Two-pass probe with prefetch inside the batched step
- [2026-12-05] Two-stage probe pipeline on top of #1

### wildcard-subexponential — 48 leads, 48 distinct (models: astra, mythos)

- [2026-12-03] Certify the materialized-table boundary
- [2026-12-03] Certify the offset model against the trace
- [2026-12-03] Check the independent-log premise
- [2026-12-03] Check whether the build is actually removable
- [2026-12-02] Concentrated or implicit coverage — no submitted source
- [2026-12-04] Coverage-certificate audit
- [2026-12-06] d_reg scaling on μ_d bases, fixed-p design
- [2026-12-04] Dense-polynomial base: d_reg scaling with p at fixed β
- [2026-12-06] Embedding degree check
- [2026-12-03] Exact torus degree (fold of the prior algebraic-escapes item; bears on the MOV exit)
- [2026-12-01] Exact transfer closure script (#4 ⊕ #5)
- [2026-12-01] Explicit pair-sum source — closed
- [2026-12-02] Explicit-table source — closed
- [2026-12-02] Fixed-base scan descent (#6)
- [2026-12-04] Fixed-corpus amortization check
- [2026-12-04] Implicit-source cost gate
- [2026-12-01] Instance preflight script (closure (ii)–(iv) as code)
- [2026-12-04] k=4 count-model validation (prerequisite, zero take)
- [2026-12-03] Kosters–Yeo d_reg measurement for the m = 3 line
- [2026-12-01] Ladder-slope admission harness
- [2026-12-03] Logged, not inferred, kill of the h⁻¹(μ_N) base
- [2026-12-03] m = 2 floor correction audit
- [2026-12-06] Measured Coppersmith reach, re-aimed at m ≥ 5
- [2026-12-01] Measured m=3 floor (convert an argued closure to a measured one)
- [2026-12-03] Multi-p exponent fit of the m = 2 floor
- [2026-12-02] Multiple independent rows per probe — no submitted source
- [2026-12-04] Multiplicative-coset base: test-cost slope in N
- [2026-12-02] No second admissible lead
- [2026-12-01] No second admissible source
- [2026-12-01] No second qualifying lead
- [2026-12-02] No third admissible lead
- [2026-12-01] No third admissible source
- [2026-12-01] No third qualifying lead
- [2026-12-03] Price a non-enumerative source per independent row
- [2026-12-03] Reopening gate priced in the current ledger
- [2026-12-01] Retain the pair-table closure
- [2026-12-06] Screen for a witness source outside the \(2ST\) bound
- [2026-12-06] Separate coverage budget from observed stopping cost
- [2026-12-01] Size–degree obstruction + admissibility gate (#1 ⊕ #2 ⊕ #6 ⊕ #7 ⊕ #8)
- [2026-12-02] Smoothness-predicate witness closing the dichotomy (#1 + #8)
- [2026-12-03] Stage-resolved relation-slope harness
- [2026-12-03] Structured-base d_reg falsifier (corrected N)
- [2026-12-01] Structured-base measurement as the lemma's witness (#3)
- [2026-12-06] Test exponent admissibility before timing a decomposer
- [2026-12-02] Three-sum table relation slope (#2)
- [2026-12-03] Time a tableless three-summand decision on the actual base
- [2026-12-03] Transfer the angle's budget to the two open constant-factor rows
- [2026-12-02] Uniform-shift probing — closed

Repeated across angles (possible near-duplicates already proposed):
- 2x no third qualifying lead
- 2x two pass partitioned pair graph build
- 2x exact gap selective repair
- 2x active lane batched descent
- 2x known log anchor control
