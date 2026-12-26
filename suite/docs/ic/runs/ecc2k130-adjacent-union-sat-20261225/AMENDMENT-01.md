# Memory-gated mixed-XOR control

The frozen native-XOR fixed-wire SAT control failed with a memory allocation
error before SAT/UNSAT. Its 478,130-variable circuit had 1,365,555 stored
clauses and 10,218 XOR rows. The process exited `-6` at 9.463 s wall and
1,800,680 KB peak child RSS under the 2-GiB address-space cap. Its stdout,
stderr and receipt are retained locally with SHA-256s in the result report.
The separate exact group/S6 verifier passed. No ordinary target was queried.

Before any retry outcome, add a distinct fixed-wire test that lowers XOR
rows of arity at most four to their exactly equivalent CNF clauses before
solving, as in the prior ECC2K-130 mixed backend screen. Keep the same five
seeds, selected adjacent branches, constructed target, altered target, direct
S6/group/row checks, 120-second wall cap and 2-GiB address-space cap.
Freeze this source and the process wrapper before the new run. Prediction:
lowering may reduce Gauss-Jordan memory enough for both positive and
negative controls to complete; it may still hit the cap or time out. The
original test remains retained but ignored for routine test runs because its
frozen bounded run failed on memory. A passing planted control establishes
encoding consistency only, not natural relation yield. [pcc:unverified]
