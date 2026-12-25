# Resume: genus-five pair-feedback graph control

## Goal
Continue the fixed-genus g>=2 prime-field DLP objective: seek a generic algorithm with expected p^{o(1)} total work, including setup, collection, linear algebra and verification. The current finite graph control tests a feedback-walk lead; it cannot complete the full goal.

## Lead / hypothesis
The pair-to-pencil primitive in experiments/prime-field-subexponential/unique_thinned_longsum_representation.md maps a rational input pair to the complementary pair in a tetragonal fiber. The same fiber reverses the transition. A feedback walk might recycle private points and form short relation cycles; the existing one-round sparse-base screen does not cover feedback. This control maps the rational split transition graph on the same special diagonal F_31 genus-five toy curve. A short graph cycle would be a finite algebraic lead, not a generic DLP relation or speedup.

## Spec
Frozen protocol: experiments/prime-field-subexponential/genus5_pair_feedback_protocol.md. Exact script: experiments/prime-field-subexponential/genus5_pair_feedback_graph.py. It imports the earlier frozen point/pencil source genus5_pair_pencil_control.py at SHA-256 7c0965b022b2c5f94aad7570d7dc1c84c15879587a68f74feba0f8fbc9f5875b. Fixed p=31, diagonal parameters 0,1,2,3,4, all unordered rational point pairs, five diagonal components per pair. Deterministic, no random seeds or A/B arm. One process, 120-second wall cap, no private instances. Raw output path experiments/prime-field-subexponential/genus5_pair_feedback_graph.json.

## State
The prior pair-to-pencil control, raw data, failures and replay are committed. The research note and draft PR #3485 at https://github.com/isogeny-labs/cryptanalysis/pull/3485 contain the one-round private-column screen, class-only trace rigidity and rational-locator screens. No generic subexponential proof exists and these prose arguments are not Lean-formalized. Feedback graph v1 source and protocol were frozen at 4c81d5f7bf and gated by a Git checkpoint. Its 120-second command exited 0 in about 12 seconds: 48 points, 1128 input pairs, 4000 directed split transitions, 2000 undirected edges, 992 active pair states, 96 components with histogram 40 of size 4, 8 of size 8, and 48 of size 16, graph cycle rank 1104, shortest cycle length 3. Raw v1 JSON is retained as genus5_pair_feedback_graph_v1.json and metadata is genus5_pair_feedback_run1.status; exact replay matched bytes. The graph topology is valid, but cycle class interpretation needs ruling orientation: one rank-four quadric has two distinct tetragonal pencils. The v1.1 source and genus5_pair_feedback_amendment_v1_1.md were frozen at c1347cdf4a and gated before run 2. Run 2 exited 0 and matched v1 graph topology; it found 78 quadrics and 156 oriented pencil labels. Its sampled four-cycle reduces to K_C-K_C=0 using opposite rulings, as recorded in genus5_pair_feedback_run2.status. Raw JSON is genus5_pair_feedback_graph.json. Exact replay matched bytes and an independent plane-span audit confirmed opposite rulings in the sampled four-cycle. The v1 text summary saying all 96 components had size 16 was corrected; the raw JSON was already correct. The research note records the counts and the canonical K_C-K_C identity. No generic feedback claim follows. Worktree /workspace/fixed-genus-unique-thinning-20261225, branch codex/hasse-multiplicity-followon-20261225, stacked on PR #3447.

## Next steps
1. Commit and push v1.1 raw JSON, corrected run records, this handoff, and the narrow note. Update draft PR #3485, then push a final Git checkpoint.
2. Consider a separately frozen cycle-basis analysis to distinguish noncanonical feedback cycles from ruling identities, with pencil-label and relation costs charged. Do not infer a generic density from the diagonal curve.
3. Continue the broader generic prime-field fixed-genus goal, including nonrational-place and target-conditioned feedback routes. Any new experiment requires a frozen protocol and pre-run checkpoint gate.

## Runs in flight
None. No graph control has started. The exact command and output path are in Next steps.

## Stop and success conditions
The one fixed graph panel consists of every unordered pair of the 48 rational points on the frozen F_31 diagonal curve, with a 120-second cap. Retain null cycles, errors, and timeouts. An observed cycle is a toy graph result only. The broader goal succeeds only with a proved generic fixed-genus p^{o(1)} end-to-end DLP algorithm; do not mark it complete from this control.
