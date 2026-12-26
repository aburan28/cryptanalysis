# Prospective fixed-target S3 circuit reduction

Status: frozen before implementation test outcomes. This is a structural
correctness gate for ECC2K-130, not an ordinary-target relation run.

In both native five-S3 encodings (original projected base and masked
adjacent-Frobenius union), specialize the **last** S3 link because its target
abscissa `z` is a known input. Write `p=x*y` and enforce exactly
`((x+y)*z+p)^2+p*z+1=0` over the published GF(2^131). Multiplication by
fixed `z` and squaring are linear maps, so this last link requires one
general Boolean field multiplier rather than three. Avoid allocating a
variable target register and the five auxiliary 131-bit registers in the
generic S3 link. Do not change source domains, earlier S3 links, solver
branch order, factor-log columns, or the independent witness verifier.

Record exact variables, original CNF clauses, XOR rows and construction
time against the committed baseline: original five-S3
389,700 / 1,105,520 / 8,253; masked two-arm union
425,072 / 1,209,534 / 9,039. Predict fewer variables and CNF clauses;
XOR row count may change with elimination and storage. Use the native Rust
1.88 release test binary. In a fresh process capped at 120 seconds and
4 GiB address space, run the existing constructed five-point positive and
altered-target negative for both encodings. Every positive must replay by
exact group addition, S6 and signed Frobenius row; the same fixed wires
with altered target must return UNSAT. Preserve create-new stdout, stderr
and resource receipts. If a control fails, do not run an ordinary query.

Success here means equivalent arithmetic and smaller recorded circuits,
not faster ordinary-target search. A separately prospective panel with
complete cold setup/query/verification costs is required before any
relation-yield or speed claim. No randomness or target selection is used.
[pcc:unverified]
