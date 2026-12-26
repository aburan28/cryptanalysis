# Held-out relation-structure scaling protocol

Protocol `EXP-PRIME-HILBERT-RELATION-N12-20261220-V1`, frozen before outcomes. This is a fresh-curve
scaling successor to `NON-GENERIC-PROTOCOL.md`, whose N=8 nine-cell screen passed every membership
control and produced zero below-N signals. `[pcc:unverified]`

Use the same native evaluator and exact rank rules with `N=12` and seed 20261221. Fresh public curves
are `(p,a,b)=(509,3,2),(1021,3,64),(4093,3,2)`, each with interval, quadratic and random constructions.
No development curve is repeated. All four signs per ordered pair, matched control row counts and two
byte-identical reports are required. Expected full signed rows before any implementation-specific
omissions are 4*N^2-N=564 at N=12; inspect actual rows and preserve all infinity behavior.

Every cell must pass its degree-12 membership positive control. A mechanism signal requires both rank
differences below degree12 in both reports and an explicit control-separating polynomial before
escalation. No timing comparison or algorithm claim is made. A null is limited to these fresh sizes and
constructions; it informs whether a larger-N or different successor is warranted.

Resource ceiling: nine cells, at most 455 monomial columns and 564 ordered rows per matrix, two runs,
local CPU only. Raw `raw/hilbert-n12/`, source/binary/input hashes, NAS evidence and the combined visual
report are retained. A timeout or partial report stays unresolved and does not count as a null.
