# Separately bounded 4-GiB two-arm control

The native-XOR two-arm fixed-wire control also failed under the originally
frozen 2-GiB address-space cap before a solver verdict: exit `-6`, 7.628 s
wall, 1,782,208 KB peak child RSS. The constructed circuit has 425,072
variables, 1,209,534 stored CNF clauses and 9,039 native XOR rows. Its
stdout/stderr/receipt are retained. Thus reducing five transform gadgets to
two did not make the existing SAT backend fit that cap. No ordinary-target
query has run.

The repository's prior N131 controls used a 4-GiB resource envelope. Run
the **same compiled binary** (SHA-256
`d8f626812d59e98166f9ddc0e08687afcf67f59e04a7ed08feb3d97db250f05b`)
and exact two-arm fixed-wire test once with a separately declared 4-GiB
address-space cap and the unchanged 120-second wall cap. Record its own
create-new logs and receipt. This measures whether the larger cap permits
the planted positive and altered-target controls to complete. It is not a
retry of the 2-GiB cell or an ordinary-target relation-yield measurement.
Success does not establish a viable oracle; failure or timeout remains a
bounded resource/solver result. [pcc:unverified]
