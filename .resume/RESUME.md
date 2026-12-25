# Resume: genus-five feedback relation quotient

## Goal
Continue the fixed-genus g>=2 prime-field DLP objective: establish a generic algorithm with expected p^{o(1)} total work, including setup, relation collection, linear algebra and verification. The current finite quotient control only tests whether toy feedback graph cycles give formal pencil-class relations beyond known ruling identities. The full goal remains open.

## Lead / hypothesis
The prior genus-five pair-feedback graph has many short cycles, but its sampled four-cycle reduces to the canonical identity L_(A,0)+L_(A,1)-L_(B,0)-L_(B,1)=K_C-K_C=0. A cycle-basis calculation over Q can determine whether any point-free combination of all toy graph edges gives an oriented-pencil relation outside the span of these canonical identities. A positive quotient rank is a follow-on lead, not a DLP speedup; zero would close only this special diagonal finite control.

## Spec
Frozen protocol to push before run: experiments/prime-field-subexponential/genus5_feedback_relation_quotient_protocol.md. Script: experiments/prime-field-subexponential/genus5_feedback_relation_quotient.py. It imports the frozen oriented graph source genus5_pair_feedback_graph.py at SHA-256 b1dbeb1dfd3a6c5da75767a92e6f6a32f9bf957abef0e447a6fb99250fe83127 and original base source genus5_pair_pencil_control.py at SHA-256 7c0965b022b2c5f94aad7570d7dc1c84c15879587a68f74feba0f8fbc9f5875b. Reconstruct all 2000 toy graph edges, exact rational signless-incidence kernel, and oriented-label quotient. Deterministic F_31 panel, no seeds or A/B arm, one process, 120-second wall cap, no private instances. Raw output path experiments/prime-field-subexponential/genus5_feedback_relation_quotient.json.

## State
Earlier pair-to-pencil and feedback graph controls, raw data, failures, amendments and exact replays are committed and documented in experiments/prime-field-subexponential/unique_thinned_longsum_representation.md and draft PR #3485 at https://github.com/isogeny-labs/cryptanalysis/pull/3485. The graph has 2000 edges, 96 components and 156 oriented labels; its sampled four-cycle is a canonical ruling identity. The quotient source and protocol were frozen at 86433bfbe5 and passed a Git checkpoint gate before the run. Its exact rational run exited 0 in about 13 seconds: 2000 edges in 96 components, signless-incidence kernel dimension 1048, all 1048 basis vectors canonical under ruling identities, formal oriented-label quotient rank 0. Raw JSON is genus5_feedback_relation_quotient.json and metadata is genus5_feedback_relation_quotient.status. Exact-byte replay passed. SymPy 1.14.0 independently recomputed the nullspace on the same frozen edges and verified all 1048 basis vectors lie in the canonical quotient kernel. The note now records the zero-quotient result with limits. This is a special diagonal toy result, not a generic DLP theorem. Worktree /workspace/fixed-genus-unique-thinning-20261225, branch codex/hasse-multiplicity-followon-20261225, stacked on PR #3447. No generic subexponential proof exists.

## Next steps
1. Commit and push raw JSON, run status, the updated note and this handoff. Update draft PR #3485 with the narrow zero-quotient result, then push a final Git checkpoint.
2. Continue surviving routes: target-anchored odd-cycle relations, nonrational-place rows, and feedback on generic smooth-discriminant curves. For any new experiment, freeze the protocol and sources, push a checkpoint and pass its gate first.
3. Keep the full generic fixed-genus p^{o(1)} DLP goal active. All setup, relation collection, linear algebra and verification costs remain unsolved.

## Runs in flight
None. The quotient control has not been launched. The exact command and output path are in Next steps.

## Stop and success conditions
The one fixed panel is the previously disclosed diagonal F_31 graph of all 1128 rational point pairs; the analysis cap is 120 seconds. Keep null, error and timeout outcomes. A nonzero quotient rank identifies formal toy pencil-label relations for further analysis, not a generic algorithm. The broader goal succeeds only with a proved generic fixed-genus p^{o(1)} end-to-end DLP algorithm; do not mark it complete from this finite control.
