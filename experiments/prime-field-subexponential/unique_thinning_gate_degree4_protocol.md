# Frozen degree-four balanced-gate follow-up

The [degree-two/three control](unique_thinning_gate_degree_limit.md) completed
both public synthetic genus-two arms without a unit or support censor. This
separate follow-up asks whether the first empty certificate appears at degree
four. It does not amend the earlier frozen protocol. Reuse the exact gate
constructor, monomial order, row reducer and two-million-coefficient support
cap from `unique_thinning_gate_degree.py` (SHA-256
`d8a78e4bc8c703c841e549a061908f8fdb221f6f462634863ae71fdba07d2cd1`).
Pin the earlier positive JSON SHA-256
`22e8fcdd74434da3742db6d1225692b9365c5d5affa81958a1579e9cb129a17d`
and empty JSON SHA-256
`e72c6adc03ce3462b3c6923b70a54f1dbf1598633650b11406e50c30834b4495`.
No random seed is used. [pcc:unverified]

Run the same `p=31, K=9, m=4`, direction `(1,1)` positive and empty targets.
Recheck the 930-point regular chart grid and the degree-three receipt
metadata. Form the complete Macaulay row space through total degree four
using the frozen reducer. Record rows processed, rank, basis support, cap
status and unit presence. A completed degree-four unit on the empty arm
with none on the positive arm is an encouraging finite signal. No unit,
support censor, timeout or error is retained without an asymptotic
conclusion. The earlier expanded S-pair counts are not comparable costs.
[pcc:unverified]

Freeze this protocol and wrapper in a pushed commit. Push a complete resume
checkpoint and pass `CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh gate`
before each arm. Each gets one 120-second process cap. Store stdout,
stderr and exit status, including failures; replay successful arms
byte-for-byte and push a post-run checkpoint. The result does not prove
`D=o(m)` at growing parameters. [pcc:unverified]

~~~sh
timeout 120s python3 experiments/prime-field-subexponential/unique_thinning_gate_degree4.py positive > experiments/prime-field-subexponential/unique_thinning_gate_degree4_positive.json 2> experiments/prime-field-subexponential/unique_thinning_gate_degree4_positive.stderr
timeout 120s python3 experiments/prime-field-subexponential/unique_thinning_gate_degree4.py empty > experiments/prime-field-subexponential/unique_thinning_gate_degree4_empty.json 2> experiments/prime-field-subexponential/unique_thinning_gate_degree4_empty.stderr
~~~
