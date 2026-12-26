# Protocol: target-dependent nonconvex tropical Semaev shifts (`TROPICAL-SEMAEV-20261223`)

Status: frozen before candidate outcomes. Base source: Semaev evaluator r5 commit `706319be3d57394a03a493a171d520ce0175f0cb`. Public synthetic toy curves only. Every result is `[pcc:unverified]`; no general speedup, asymptotic, or sub-rho claim is permitted.

## Question and prior-art boundary

Can target-dependent p-adic valuation data select a genuinely nonconvex set of Semaev ideal shifts that reduces pre-elimination or realized F4 Macaulay work while preserving every exact finite-field relation? Standard full-box Newton bounds are accepted background and are not rerun.

The atlas source `crypto-autoresearcher:knowledge/leads/ecdlp/ic-prime/LEAD-ICP-coppersmith-smallroot-semaev.yaml` closes convex `(p,f)^t` small-root reach under its stated hypotheses and explicitly leaves nonconvex monomial sets open. This experiment concerns F4 relation extraction, not a Coppersmith reach claim. The fixed algebraic frontend and direct reference are the r5 S5 evaluator in `suite/src/cryptanalysis/semaev_cp_evaluator.rs`.

The lead-atlas CLI could not import `orchestration.fast_yaml`; the atlas entry was read directly. `scripts/research-kb status` reported no executable. These are tooling limits, not evidence of absence.

## Exact construction

For each unordered left pair `(x,y)`, specialize the r5 expanded S5 polynomial to `f(z,w)` in two variables. Let `D=deg(f)` and let `B_D` be every exponent `(i,j)` with `i,j>=0`, `i+j<=D`. The canonical integral lift `F` has one term at every exponent in `B_D`:

- if the coefficient of `z^i w^j` in `f` is nonzero `c`, the lifted coefficient is `c` and its p-adic valuation is `0`;
- if that coefficient is zero, the lifted coefficient is `p` and its valuation is `1`.

Thus `F mod p = f`, including its zero coefficients. This is an actual coefficient valuation/support computation over the declared integral lift, not a valuation assigned to field elements. A null arm sets every valuation to zero while retaining identical exponents and coefficients.

For an integer weight `u=(u_z,u_w)`, compute `m_F(u)=min_(a in B_D)(v_p(c_a)+a.u)` and the initial support `in_u(F)={a: v_p(c_a)+a.u=m_F(u)}`. The bounded integral tropical prevariety is the set of weights for which the initial support has at least two points. Integer comparisons and initial-support construction are charged.

The shift graph has nodes `G_2={(i,j): i,j>=0, i+j<=2}` and unit right/up edges between nodes in `G_2`. A node `u` is tropical-compatible exactly when `|in_u(F)|>=2`. The candidate shift set is `{u in G_2: |in_u(F)|>=2}`; node zero is always present by construction or inserted explicitly. The full reference uses all six nodes. Every node `u` constructs the full polynomial `z^(u_z) w^(u_w) f`, never only its initial form. Candidate and full arms add the two r5 factor-base membership polynomials and call the same `f4_fp::solve` with grevlex, maximum pair degree 12, and a five-second deadline per left pair.

Because node zero is present and every other generator is a multiple of `f`, both generator sets have exactly the ideal `<f,membership_z,membership_w>`. This proves ideal-root preservation before any experiment `[pcc:unverified]`. It does not prove that truncated or timed-out F4 extraction is complete. Every returned root is checked against `f`, both membership polynomials, and every selected shift (the saturation check); signed relations then undergo r5 canonicalization and independent group replay.

The implementation must report whether each selected shift set has a discrete nonconvexity witness: retained nodes `a,c` and an omitted node `b=(a+c)/2` with integer coordinates in `G_2`. If no tested target produces such a witness, the outcome is `no_nonconvex_family_observed`; ordinary monomial filtering must not be renamed tropical geometry. A target-mutation control reruns valuation and selection after changing to a distinct on-curve target and records the exact selected-node difference.

## Arms and charged pipeline

1. **direct_grid:** the unchanged r5 direct quadratic–quartic resultant evaluator on the full ordered right grid. It supplies the exact canonical relation map.
2. **full_shift_f4:** all six shift nodes, actual F4, saturation checks, sign extraction, canonicalization, and verification.
3. **tropical_shift_f4:** only tropical-compatible shift nodes, with the same solver, checks, extraction, and replay.
4. **null_valuation_f4:** the tropical algorithm with all valuations forced to zero. This separates p-adic holes from ordinary support filtering.
5. **tropical_cell_screen (diagnostic only):** for a direct-grid root `(z,w)`, use weight `(0,0)` when both coordinates are nonzero, `(1,0)` when `z=0`, `(0,1)` when `w=0`, and `(1,1)` when both are zero. Skip direct evaluation when the initial support at that weight is a singleton. This screen is not root-safe by assumption. It is included to measure any exact root loss and to expose the valued-lift/finite-field barrier; it cannot escalate even if its counted work is lower.

No candidate arm calls direct grid or uses its output. Shared code is limited to the r5 algebraic frontend, arithmetic, canonicalization, and verification. Direct and candidate outputs are compared only after all arms finish.

## Complete accounting

Cold one-target accounting starts with public coordinates and includes curve/target validation, point lifting, S4/S5 construction, integral-lift support and valuation work, graph nodes and edges, selected shifts, F4 normalization and solver-internal maps, saturation and original-equation checks, root and sign extraction, relation maps, and final verification.

`complete_work = r5_charged_work + tropical_integer_ops`. The r5 component is field additions, multiplications, inversions, key inserts/lookups, and candidate-pair visits. `tropical_integer_ops` counts every valuation lookup, valuation/minimum comparison, initial-support insertion, graph node/edge insertion or lookup, shift-support union operation, and discrete nonconvexity test; the source must expose subcounters so the total can be reconciled. Field work inside saturation and extraction is already in the r5 component and is not added twice.

Report full graph nodes/edges, retained nodes, lifted and shifted support terms, pre-elimination rows/columns/nonzeros, F4 runs and realized maximum rows/columns/elements, saturation checks and rejected candidates, sign/group extraction, direct evaluations and tropical-screen skips, relation verifications, errors, and all censored cells. Pre-elimination matrix size is `number of input generators × cardinality of their monomial union`; realized matrix size is the F4 report's `max_rows × max_cols`. Both are required.

Logical retained memory is an inclusive upper-bound model, not RSS: 24 bytes per live lifted term, 16 per graph node or edge, 16 per retained shift exponent, 8 per live field coefficient (including shifted inputs, normalized inputs, recursion-path bases, candidates, and matrix elements), 24 per point record, and 64 per relation entry. Take the maximum over simultaneously live states and over left pairs, include persistent S4/membership data and parent+child recursion bases, and do not infer allocator overhead.

No wall-time, RSS, or timing-tier claim is authorized on the unisolated host. Operation counts are the primary comparison.

## Frozen cells and controls

The exact public cell panel is inherited from `research/semaev_cp_evaluator_20261222/{PROTOCOL.md,SEEDS.json}`:

- all 9 development and 12 held-out cells (`B in {3,5,8}`) run direct-grid exact comparison and the diagnostic cell screen;
- the seven `B=3` cells (three development and two replicates at each held-out prime) run full, tropical, and null-valuation F4;
- F4 censoring is explicit and cannot be dropped from denominators or interpreted as exactness.

Development and held-out panels are frozen together. Held-out outcomes cannot tune weights, shift degree, code, seeds, or gates. Any implementation repair before candidate outcomes requires a dated pre-outcome amendment and a new run identifier.

Controls:

- **Planted positive:** choose four signed base points, set the target to their sum outside the arms, and require the planted relation in direct, full-shift, and every completed tropical/null F4 output.
- **Tropical arithmetic positive/negative:** fixed small polynomials check exact valuations, minima, initial supports, compatible weights, and a singleton-minimum rejection.
- **Nonconvex positive/negative:** a synthetic shift set with a midpoint hole must be detected; a full triangle must produce no witness.
- **Mutated target:** a distinct valid on-curve target must be accepted and its selected nodes recorded; an off-curve ordinate mutation and wrong-field/curve input must be rejected before graph construction.
- **Valuation mutation:** changing a declared lifted valuation without changing the underlying coefficient must be detected by the valuation validator.
- **Null arm:** all-zero valuations run on identical targets and inputs. It is not evidence of p-adic pruning.
- **Replay:** at least one development and one held-out case per completed arm must repeat with semantically identical maps and all non-timing counters identical.

Planted relations are correctness controls, not natural relation-yield estimates. All target/sign witness material remains in fixture custody; arms receive only coordinates.

## Gates and decision rules

- **Exactness gate:** every completed candidate map equals direct grid exactly, every emitted witness passes independent group replay, every returned F4 candidate passes all original and saturation equations, and every censored cell remains explicit.
- **Nonconvex gate:** at least one exact selected set must have a midpoint-hole witness. Without it, record the construction barrier and do not claim a nonconvex tropical improvement `[pcc:unverified]`.
- **Matrix gate:** on every uncensored F4 cell with a realized matrix, tropical `max_rows × max_cols <= 0.90` of full shift; on every such cell tropical complete work must also be strictly below full shift. At least one cell must have realized matrices in both arms. Zero-matrix cells and pre-elimination reductions alone cannot satisfy this gate.
- **Escalation:** all exactness, control, nonconvex, matrix, and complete-work conditions must hold on both held-out replicates, with no contrary development cell. Otherwise do not escalate.
- **Construction barrier:** if the only root-safe construction leaves roots unchanged at the ideal level but fails the matrix/work gate, report that distinction. If the diagnostic cell screen loses a finite-field root, state the precise valued-lift obstruction: tropical compatibility of an integral lift is necessary only for roots in the corresponding valued lift domain and does not certify or refute the existence of a lift of an arbitrary finite-field root. A bounded weight panel is never a global nonexistence proof.
- **Stop rule:** a failed gate closes this construction under this protocol, not all nonconvex tropical mathematics. Preserve positive, negative, null, wrong-curve, held-out, and censored evidence.
- **Access rule:** run the supported Git checkpoint gate/push before every frozen operation-count run. Do not launch if it fails.

## Tracking blocker

The user reserves `docs/ACTIVE.md` for T-948 and requires it to remain untouched. A fresh `conductor check --scope path:docs/ACTIVE.md` also reports a current T-952 `block_conflict`. The mandatory ACTIVE task line and PR annotation are unresolved; the draft PR and session log carry this blocker instead.
