# Genus-five pair-to-pencil finite control v1

Status: frozen before execution. This is a deterministic algebraic control, not a performance or output-density experiment. All claims remain [pcc:unverified].

## Question

Does the explicit rank-four quadric construction in `unique_thinned_longsum_representation.md` yield a verifiable split tetragonal fiber for rational input pairs on one smooth prime-field genus-five curve? A null result within the fixed panel is retained and does not refute the construction.

## Fixed input and enumeration

Use `p=31`, `t=(0,1,2,3,4)`, and the smooth diagonal intersection in `P^4` with `Q_k=sum_i t_i^k X_i^2=0` for `k=0,1,2`. Since the `t_i` are distinct, any three coefficient columns are independent; the Jacobian criterion proves smoothness over the algebraic closure. The complete intersection is a degree-eight canonical genus-five curve. [pcc:unverified] The diagonal net is special, so its rational output frequencies do not estimate a generic net.

`genus5_pair_pencil_control.py` enumerates all rational points by the 2-dimensional kernel of the three square-coordinate equations, takes the first 300 lexicographically ordered unordered pairs (or all pairs if fewer), and examines each of the five diagonal discriminant components in index order. There is no randomness, seed, target scalar, or adaptive input choice.

For each pair and index, solve the line-containment and singularity equations for the unique net parameter. Keep rank-four quadrics whose vertex is outside the pair line. Enumerate the projective plane through pair and vertex and count its points on all three quadrics. Record counts and the first four-point fiber. Four distinct rational points certify a reduced split degree-four intersection: the plane lies on one quadric, and the other two conics have proper intersection, since the smooth irreducible canonical curve contains no plane component. Preserve zero and non-four outcomes in the aggregate counts.

## Run and limits

Freeze this protocol and exact script in a pushed commit, update `.resume/RESUME.md`, push a checkpoint, and pass `CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh gate` before launch. Run once, single process, `timeout 120s python3 experiments/prime-field-subexponential/genus5_pair_pencil_control.py > experiments/prime-field-subexponential/genus5_pair_pencil_control.json`. Record process status, Python version, source hash, raw JSON and replay command. No rerun for a preferred outcome. An exact deterministic replay after the first run checks equality of JSON bytes; it is not independent evidence. Failed or timed out runs remain reported.

This checks supplied-pair algebra only. It supplies neither a generic split-density proof nor a target-aware relation mechanism, and cannot establish subexponential DLP complexity.
