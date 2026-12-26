# Genus-five pair-feedback graph control v1

Status: frozen before execution. This is a deterministic graph control on the existing special diagonal `F_31` curve, not a generic-curve or DLP benchmark. All conclusions remain [pcc:unverified].

## Question and input

Does the rational split pair-to-pencil operation create short feedback cycles on the toy curve? Use the exact curve, point enumerator, and fixed source `genus5_pair_pencil_control.py` from the prior control, at source SHA-256 `7c0965b022b2c5f94aad7570d7dc1c84c15879587a68f74feba0f8fbc9f5875b`. Enumerate **all** unordered pairs of its 48 rational points, in lexicographic order. For each pair inspect the five diagonal discriminant components in index order. Keep only rank-four candidate quadrics with vertex off the pair line and a plane intersection of exactly four distinct rational curve points. The input pair maps to the complementary pair. There is no randomness, seed, target scalar, or adaptive case selection.

## Recorded checks and outputs

Count input pairs, eligible quadrics, four-point candidates, and other rational intersection counts. Verify that every directed complement edge has its reverse with the same quadric label and that no undirected edge has two different labels. Build the undirected graph on unordered pair states. Record active vertices, edges, component sizes, cycle rank, shortest simple cycle, and shortest even simple cycle encountered by the every-root BFS tree search; include pair-state and label witnesses. The every-root BFS result for the shortest cycle is exact, while the even-cycle search reports only a found witness, not a certified global minimum.

Graph cycles are not automatically closed factor-base relations. For an even cycle, alternating its edge relations cancels pair-state divisors but leaves an identity among its quadric pencil classes; those classes and their discrete logs must be costed. The diagonal discriminant has five rational line components, unlike a generic smooth quintic. Report null cycles and failures as recorded.

## Freeze, run, replay, budget

Commit and push this protocol and exact script before execution. Update `.resume/RESUME.md`, push a Git checkpoint, and pass `CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh gate`. Run once, single process with a 120-second wall cap:

`timeout 120s python3 experiments/prime-field-subexponential/genus5_pair_feedback_graph.py > experiments/prime-field-subexponential/genus5_pair_feedback_graph.json`

Retain exit status, Python version, source hashes, raw JSON and replay command. After a successful run, push a postrun checkpoint before one exact-byte deterministic replay. A repeated deterministic run checks plumbing only. No panel changes or reruns for a preferred graph result. An implementation failure is retained and amended before any corrected run. The observation cannot establish a generic short-cycle density or an end-to-end DLP exponent improvement. [pcc:unverified]
