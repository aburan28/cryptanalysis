# Resume: genus-five pair-feedback graph control

## Goal
Continue the fixed-genus g>=2 prime-field DLP objective: seek a generic algorithm with expected p^{o(1)} total work, including setup, collection, linear algebra and verification. The current finite graph control tests a feedback-walk lead; it cannot complete the full goal.

## Lead / hypothesis
The pair-to-pencil primitive in experiments/prime-field-subexponential/unique_thinned_longsum_representation.md maps a rational input pair to the complementary pair in a tetragonal fiber. The same fiber reverses the transition. A feedback walk might recycle private points and form short relation cycles; the existing one-round sparse-base screen does not cover feedback. This control maps the rational split transition graph on the same special diagonal F_31 genus-five toy curve. A short graph cycle would be a finite algebraic lead, not a generic DLP relation or speedup.

## Spec
Frozen protocol: experiments/prime-field-subexponential/genus5_pair_feedback_protocol.md. Exact script: experiments/prime-field-subexponential/genus5_pair_feedback_graph.py. It imports the earlier frozen point/pencil source genus5_pair_pencil_control.py at SHA-256 7c0965b022b2c5f94aad7570d7dc1c84c15879587a68f74feba0f8fbc9f5875b. Fixed p=31, diagonal parameters 0,1,2,3,4, all unordered rational point pairs, five diagonal components per pair. Deterministic, no random seeds or A/B arm. One process, 120-second wall cap, no private instances. Raw output path experiments/prime-field-subexponential/genus5_pair_feedback_graph.json.

## State
The prior pair-to-pencil control, raw data, failures and replay are committed. The research note and draft PR #3485 at https://github.com/isogeny-labs/cryptanalysis/pull/3485 contain the one-round private-column screen, class-only trace rigidity and rational-locator screens. No generic subexponential proof exists and these prose arguments are not Lean-formalized. Feedback graph v1 source and protocol were frozen at 4c81d5f7bf and gated by a Git checkpoint. Its 120-second command exited 0 in about 12 seconds: 48 points, 1128 input pairs, 4000 directed split transitions, 2000 undirected edges, 992 active pair states, 96 components of size 16, graph cycle rank 1104, shortest cycle length 3. Raw v1 JSON is retained as genus5_pair_feedback_graph_v1.json and metadata is genus5_pair_feedback_run1.status; exact replay matched bytes. The graph topology is valid, but cycle class interpretation needs ruling orientation: one rank-four quadric has two distinct tetragonal pencils. The v1.1 source and genus5_pair_feedback_amendment_v1_1.md are prepared to correct labels, not graph edges, but must be committed and pushed before rerun. Worktree /workspace/fixed-genus-unique-thinning-20261225, branch codex/hasse-multiplicity-followon-20261225, stacked on PR #3447.

## Next steps
1. Commit and push the v1 raw JSON, status, v1.1 amended source and amendment protocol, and this handoff. Run CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh push and CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh gate.
2. Rerun the same fixed panel with timeout 120s python3 experiments/prime-field-subexponential/genus5_pair_feedback_graph.py > experiments/prime-field-subexponential/genus5_pair_feedback_graph.json. Preserve status. The graph topology must match v1.
3. Push a postrun checkpoint with the corrected raw JSON before exact-byte replay. Interpret the shortest even cycle using oriented pencil classes, update note and draft PR #3485, run focused gates, commit/push, and checkpoint.
4. Continue the broader generic prime-field fixed-genus goal.

## Runs in flight
None. No graph control has started. The exact command and output path are in Next steps.

## Stop and success conditions
The one fixed graph panel consists of every unordered pair of the 48 rational points on the frozen F_31 diagonal curve, with a 120-second cap. Retain null cycles, errors, and timeouts. An observed cycle is a toy graph result only. The broader goal succeeds only with a proved generic fixed-genus p^{o(1)} end-to-end DLP algorithm; do not mark it complete from this control.
