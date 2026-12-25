# Post-outcome lint correction

The first required whole-suite Clippy invocation reported 168 library diagnostics, including one new unused import in `cofactor_pullback_sat.rs`. The import of `point_neg` was moved into the test module that uses it. This changes neither the arithmetic encoding nor the tested control and census binaries. Their original hashes and measured outcomes remain the evidence for the frozen protocol. The first Clippy log is retained as `first-clippy.stderr.gz`; the final lint invocation and its result are recorded separately. [pcc:unverified]
