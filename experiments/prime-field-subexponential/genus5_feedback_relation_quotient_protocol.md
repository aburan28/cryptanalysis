# Genus-five feedback relation quotient v1

Status: frozen before execution. This deterministic exact-algebra analysis reuses the previously disclosed special diagonal `F_31` graph. It is not a held-out test, generic density estimate, or DLP benchmark. All claims remain [pcc:unverified].

## Question and frozen inputs

Does any point-free linear combination of the toy feedback edges yield a formal oriented-pencil relation beyond `L_(lambda,0)+L_(lambda,1)=K_C`? Import the frozen graph source `genus5_pair_feedback_graph.py` at SHA-256 `b1dbeb1dfd3a6c5da75767a92e6f6a32f9bf957abef0e447a6fb99250fe83127` and its base source at SHA-256 `7c0965b022b2c5f94aad7570d7dc1c84c15879587a68f74feba0f8fbc9f5875b`. Reconstruct exactly the same 2,000 undirected, oriented-labeled edges from all 1,128 rational point pairs. Assert the known edge, component and label counts before analysis. There is no randomness or adaptive panel change.

## Exact computation and interpretation

In each connected component, form the signless incidence matrix `B` over `Q`: an edge column has `+1` at each endpoint pair state. Compute an exact rational RREF and free-column basis for `ker(B)`, verifying every vector. A vector `c` gives a point-free pencil-label coefficient vector `z`: sum its edge coefficients by oriented label. Reduce `z` modulo the canonical ruling identities using the linear map whose coordinates are `z_(lambda,0)-z_(lambda,1)` for every quadric plus `sum_lambda z_(lambda,0)`. Its kernel is precisely the span of differences of `L_(lambda,0)+L_(lambda,1)=K_C` identities, with total canonical coefficient zero. Compute the exact rational rank of all projected basis vectors, counts by component, and the first nonzero witness if present.

A zero quotient rank means every point-free graph-row combination on this toy graph is formally explained by canonical ruling identities. A positive rank means there are other formal pencil-label relations, not that they are new geometric facts or useful DLP relations. Any end-to-end claim would still require generic curves, a subpolynomial label base, relation collection, linear algebra and target inversion. [pcc:unverified]

## Freeze, run and replay

Commit and push this protocol and exact source, update `.resume/RESUME.md`, push a Git checkpoint and pass `CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh gate` before execution. Run once in one process with a 120-second cap:

`timeout 120s python3 experiments/prime-field-subexponential/genus5_feedback_relation_quotient.py > experiments/prime-field-subexponential/genus5_feedback_relation_quotient.json`

Retain status, Python version, source hashes and raw JSON. Push a postrun checkpoint before one exact-byte replay. Keep failures and null results. Do not change the panel or rerun to select a preferred quotient rank.
