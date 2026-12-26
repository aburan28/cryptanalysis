# Frozen input diagnostic after weighted-elimination timeout

The [weighted-elimination protocol](unique_thinning_weighted_elimination_protocol.md)
registered input term counts, degree, and regular-chart zero sets, but
its one frozen Buchberger run timed out after `equations-built` and
before reporting them. This separate diagnostic computes **only**
those already registered observables from the same committed
`p=31, K=9, m=4` panel and the same sixteen weighted equations.
It never calls `groebner` or changes the censored outcome. There is
no random seed. [pcc:unverified]

Input SHA-256 is
`6698551be8101f2546665d7b99d4ceaf4b0c5194a0554f4bc5ef0a64e13ab78f`.
The diagnostic reports equation count, total terms, maximum total
degree for the four unweighted elementary-symmetric equations and
all sixteen weighted equations. It enumerates only the frozen
`30*31` regular `(b,c)` grid. The predicted weighted and original
unsigned remainder-equation zero sets both equal the four stored
unsigned chart points. A mismatch is a finite correctness failure;
input-size measurements are descriptive. The run limit is 30 seconds.
[pcc:unverified]

Commit this protocol and script, push a complete checkpoint, and pass
the checkpoint gate before the command below. On success replay JSON
byte-for-byte. A timeout is censored without an altered retry.
This diagnostic cannot supply the missing Buchberger basis or its
S-pair count, and it cannot prove an asymptotic speedup.
[pcc:unverified]

~~~sh
timeout 30s python3 experiments/prime-field-subexponential/unique_thinning_weighted_input_diagnostic.py > experiments/prime-field-subexponential/unique_thinning_weighted_input_diagnostic.json 2> experiments/prime-field-subexponential/unique_thinning_weighted_input_diagnostic.stderr
~~~
