# Frozen balanced-gate degree control

This finite control tests the auxiliary-variable route left open by the
directional Hasse experiment. It reuses the public synthetic genus-two
`p=31, K=9, m=4` panel
`unique_thinning_elimination.json` (SHA-256
`6698551be8101f2546665d7b99d4ceaf4b0c5194a0554f4bc5ef0a64e13ab78f`),
the positive single-direction result
`unique_thinning_directional_single.json` (SHA-256
`229ecdce39994dae9b4bd4d85a3510441ccaa8c29893dd4865cd0a79463277eb`),
and the empty single-direction result
`unique_thinning_directional_empty_single.json` (SHA-256
`f64f36b65a8aab23e1a5dc59da5eaee0e52458ba76de16646eed305940ee994a`).
The direction is `(1,1)` in both arms; the positive chart zero is `(6,10)`,
and the empty chart grid has no zero. There is no random seed.
[pcc:unverified]

For each arm, form the nine affine evaluations `ell_i(b,c)` from its frozen
target and the panel points. Pair adjacent leaves left to right in a
balanced binary tree, carrying the odd last node to the next layer. Truncate
all `t`-polynomials after degree three. Give every coefficient of each
internal node its own gate variable, and impose its coefficient convolution
as a quadratic gate equation. Set all four root coefficients to zero. The
script must verify the gate circuit's root outputs against direct truncated
products at all `30*31` regular chart points and assert the frozen grid
outcomes before measuring a degree. [pcc:unverified]

For `D=2,3`, enumerate every product of a gate or output equation by every
monomial of degree at most `D-degree(equation)`. Reduce the resulting sparse
rows over `F_31` in a deterministic total-degree/lex leading-monomial order.
Record the number of variables, equations, rows processed, row-space rank,
maximum row support, maximum retained basis support, and whether the
constant polynomial `1` enters the span. A unit at degree at most three on
the empty arm, with no unit on the positive arm, would be a finite signal
for a low-degree empty certificate. No unit at degree three or a censored
run rejects only this tiny-degree control. Neither result proves or rules
out `D=o(m)` as `p` grows. The old expanded-equation S-pair counts
`199/197` are contextual, not directly comparable costs. [pcc:unverified]

The basis-support cap is two million nonzero coefficients. A cap hit is
reported as censored, not as a negative result. Each arm has one 120-second
process cap. The script prints stage markers on stderr and one JSON result
on stdout if it completes. Store stdout, stderr and exit status for both
arms, including failures. No arm, threshold, panel or monomial order may be
changed after seeing outcomes. The script and this protocol must be frozen
in a pushed commit, a complete resume checkpoint pushed, and
`CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh gate` passed before either
arm. Run each arm once, replay successful outputs byte-for-byte, and push a
post-run checkpoint. [pcc:unverified]

~~~sh
timeout 120s python3 experiments/prime-field-subexponential/unique_thinning_gate_degree.py positive > experiments/prime-field-subexponential/unique_thinning_gate_degree_positive.json 2> experiments/prime-field-subexponential/unique_thinning_gate_degree_positive.stderr
timeout 120s python3 experiments/prime-field-subexponential/unique_thinning_gate_degree.py empty > experiments/prime-field-subexponential/unique_thinning_gate_degree_empty.json 2> experiments/prime-field-subexponential/unique_thinning_gate_degree_empty.stderr
~~~
