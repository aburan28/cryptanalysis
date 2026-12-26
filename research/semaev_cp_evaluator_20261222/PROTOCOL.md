# Protocol: charged Semaev CP/Waring same-target evaluator (`SEMAEV-CP-EVALUATOR-20261222`)

Status: frozen before evaluator outcomes. Public synthetic toy curves only. Every result is `[pcc:unverified]`; no general speedup, asymptotic, or sub-rho claim is permitted.

## Question and fixed algebraic frontend

Does the exact fixed-target S5 CP/Waring split produce a complete same-target relation evaluator whose cold charged work is below 0.90 of the direct-grid evaluator on every development and held-out cell? A rank identity without a complete relation-output pipeline is not a gain.

The selected decomposition is the published G33-009 S5 split, including its S4 left feature. For `S5(x,y,z,w;t)=Res_u(S3(x,y,u),S4(z,w,u,t))`:

- `L(x,y)` is the 15-element degree-four feature vector of `S3(x,y,u)=[c2,c1,c0]` in its three coefficients.
- `R(z,w;t)` is the 15-element quadratic-in-`u` product transform of `S4(z,w,u,t)=[d4,...,d0]`, using the exact universal 15-by-15 matrix with 22 nonzero entries from `crypto-autoresearcher:research/g33_tranche3_20261122/s5_evaluator_circuit_20261123/native_relation_cpp/main.cpp`.
- `S5(x,y,z,w;t)=dot(L(x,y),R(z,w;t))` on all 225 feature positions and all 81 expanded symmetric monomials. The independent direct-grid arm evaluates the nested quadratic resultants directly, without this matrix.

The source of the accepted lead is `crypto-autoresearcher:knowledge/leads/ecdlp/ic-engine/LEAD-ICE-semaev-tensor-rank-waring.yaml`. The completed tensor crate at `research/prime_field_semaev_cp_tensor_20261221/native/src/` supplies the S3/S4 formulas and decoder conventions. The completed rank census is not rerun.

## Arms and complete charged pipeline

Each arm independently receives only `(p,a,b,base_abscissae,target_x,target_y)` and returns `BTreeMap<RelationKey,Witness>`. `RelationKey=(min(x,y),max(x,y),min(z,w),max(z,w))`; `Witness` is the lexicographically smallest ordinate tuple among all valid signs for that key. Exact maps must agree across arms and with independent group replay. Infinity is a valid pair-sum bucket; base abscissae may repeat between left and right pairs with independent signs.

1. **cp_split**: construct the 22-entry split; lift all base signs and validate the target; precompute left/right features; enumerate the full ordered `(x<=y,z,w)` grid; classify zero cells by exact polynomial GCD and rational common roots; extract all signs; canonicalize and independently verify every retained relation.
2. **direct_grid**: perform the same grid, root classification, signs, canonicalization, and verification, but evaluate each S5 cell directly through S3/S4 quadratic resultants and do not construct or use the split matrix.
3. **secant_join**: lift both signs of every base abscissa; form every unordered signed-pair sum, including doubles and inverse pairs; bucket by full point; probe `Q-S` once per distinct bucket key; visit every complementary pair record; canonicalize and independently verify every retained relation. No polynomial grid is allowed.
4. **expanded_f4**: for each unordered left abscissa pair, expand the specialized S5 polynomial in `(z,w)`, add both factor-base membership polynomials, and call the suite's actual `f4_fp::solve` with grevlex and maximum pair degree 12. Retain only base roots, lift signs, normalize right pairs, canonicalize, and independently verify. Undetermined, timeout, or mismatched cells remain explicit failures and cannot count as wins.

No arm may call another arm or use its outputs. Shared code is limited to field/curve arithmetic, canonicalization, and independent verification.

## Accounting boundary

Cold one-target accounting includes input validation, split/coefficient preprocessing, factor-base and target ordinate extraction, all root work, signs, point lifting, relation-key inserts/lookups/candidate visits, canonicalization, and final group verification. There is no warm amortization in the primary metric.

`charged_work = field_adds + field_muls + field_inversions + key_inserts + key_lookups + candidate_pair_visits`. Group additions, square roots, F4 runs/matrices, grid cells, GCDs, sign trials, and verifications are diagnostics whose arithmetic is already included in the field counters; they are not added again. F4's own `FieldOpCounts` are converted into the same three field categories. Key operations count one unit per BTreeMap insert/probe and per visited complementary pair. Output serialization and fixture construction are excluded.

Logical retained memory is reported separately under a frozen model: 8 bytes per retained field element, 24 per point, 32 per pair record, 64 per relation key/witness, and 16 per bucket key. Allocator overhead and process runtime are not inferred from this model. Actual wall seconds, process CPU, and direct-child peak RSS are secondary and require the checkpoint, benchrec, hardware, isolation, raw-artifact, SVG, and PDF gates. Counted runs are diagnostics and are unsuitable for timing.

## Frozen cells and target custody

Development is the nine-cell Cartesian product of curves `(p,a,b)=(103,0,5),(103,-3 mod 103,45),(103,2,11)` and `B in {3,5,8}`. Held-out cells use `p=101` and `p=107`, the first ordinary non-special prime-order short-Weierstrass curve selected by the frozen SplitMix64 rule in `SEEDS.json`, and the same three base sizes. Development and held-out panels are both frozen before any outcomes; held-out results do not tune the implementation or seeds.

For every cell, sort all abscissae having two affine lifts, choose the first `B` as the base, choose the last as the target abscissa, and use the canonical ordinate `y <= p-y`. The evaluator never receives a target scalar or generating endomorphism. Fixture code may use scalars only for separate positive-control construction; scalar/sign witnesses remain in evaluator custody and are never arm inputs.

Planted controls choose four signed base points, set `Q` to their sum outside the arms, and require the planted key to occur with exact group replay. Planted relations are correctness controls, not natural-yield estimates. Mutated negative controls change one split coefficient, one witness ordinate, and one target ordinate to an off-curve value; each must be rejected. A wrong-field input is also rejected.

## Seeds, replay, and controls

`SEEDS.json` fixes the master seed, SplitMix64 algorithm, stream derivation, and cell/replicate identities before outcomes. Compatible arms share byte-identical public instances. Two independent replicates use fresh curve-selection streams at each held-out prime; a repeated deterministic run is only a replay check.

Independent group replay consumes only public coordinates and emitted maps, checks every key/witness by affine group addition, checks canonical minimality by trying all 16 sign choices per key, and compares exact maps across arms. It does not call an evaluator arm. At least one development and one held-out case per arm must replay exactly if the frozen operation-count run is admitted.

## Gates and stop rules

- **Correctness gate:** zero relation-map mismatches; every witness and planted relation replays; every mutated control is rejected; no arm silently drops undetermined F4 cells.
- **Primary escalation:** `cp_split.charged_work / direct_grid.charged_work < 0.90` on every development and every held-out cell, with all correctness controls passing and both held-out replicates agreeing in direction.
- **Enumeration gate:** the CP arm must also demonstrate a concrete reduction in grid/enumeration work, not merely a different contraction over the same full grid. A lower arithmetic constant over identical grid cells does not establish avoidance of the original enumeration.
- **Kill rule:** kill the CP relation-engine route if it only reorganizes full-grid enumeration, loses on complete work, or fails the primary ratio gate. Preserve positive and negative evidence; rank theorems remain algebra.
- **Secondary comparison:** report exact charged-work ratios to `secant_join` and `expanded_f4`, plus logical memory, without combining them into the primary ratio or claiming an end-to-end DLP result.
- **Access rule:** run `scripts/checkpoint.sh gate` and `scripts/checkpoint.sh push` before every frozen operation-count or performance run. If either fails, do not bypass it; frozen/timed runs stay explicitly unrun. Development unit controls are permitted.
