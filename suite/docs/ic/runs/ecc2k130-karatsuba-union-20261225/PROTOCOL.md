# Prospective Karatsuba two-arm circuit control

Status: frozen before full-circuit test outcomes. This integrates the
[exact one-product gadget](../ecc2k130-karatsuba-gadget-20261225/RESULT.md)
into the already validated masked two-arm ECC2K-130 five-S3 encoding.
Preserve the original schoolbook path and its behavior. Use the same
normal-weight-at-most-five projected source, adjacent mask
`[false,true,false,true,false]`, exact field, branch priority, S3 links and
separate group/S6/signed-row verifier. Only variable-variable field
product gadgets use recursive Karatsuba. The fixed-target final S3
specialization remains in place.

Measure full candidate variables, original CNF clauses, XOR rows and
construction time against the schoolbook baseline
389,964 / 1,140,759 / 8,384. Predict fewer stored clauses and more XOR
rows; do not predict search speed or ordinary-target yield. Run one native
Rust1.88 release fixed-wire control in a fresh process capped at 120
seconds wall and 4 GiB address space. Its constructed positive must return
SAT and replay by exact five-point group addition, S6 and a signed row on
the original Frobenius log columns. The same source/branch/bridge wires
with altered nonzero target must return UNSAT. Retain create-new logs and
receipt with full wall, child CPU, peak RSS, binary hash and outcomes.
If the control fails or exhausts resources, record it and do not query
ordinary targets with this candidate.

Passing this control is only circuit correctness. Before any ordinary
query, separately freeze a coordinate-only target panel and full cold
build/query/verification/storage budget, keeping failed attempts.
No randomness or target selection is used in this control. [pcc:unverified]
