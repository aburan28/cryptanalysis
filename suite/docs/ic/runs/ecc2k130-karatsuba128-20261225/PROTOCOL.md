# Prospective one-split Karatsuba ECC2K-130 gate

Status: frozen before threshold-128 implementation or test outcomes.
The threshold-32 circuit built but exhausted the 4-GiB address-space cap
during the constructed five-point solver. This is a separate, fixed
resource tradeoff candidate, not a threshold sweep.

Use Karatsuba on a binary polynomial product only when its operand width
exceeds 128. At widths at most 128, use the existing schoolbook coefficient
AND matrix and XOR reduction. The 131-bit product therefore has exactly
one Karatsuba split: leaves of widths 65, 66, and 66, or 12,937 ANDs
versus 17,161 schoolbook. Reduce with the same published
`x^131+x^13+x²+x+1`. Preserve the default schoolbook, full recursive,
and threshold-32 entry points. Record one-product variables, clauses,
XOR rows and construction time. Do not change the threshold after outcomes.

First build a Rust1.88 release test binary and, in one fresh process capped
at 120 seconds and 4 GiB address space, test four fixed operand pairs:
`(0,0)`, `(1,1)`, `(2^130,2^129)`, and the published generator/target
abscissae. Fix the native field product as output and require SAT; flip
output bit zero and require UNSAT. Retain create-new stdout/stderr/receipt.
If this gate fails, stop this variant before the full circuit.

If it passes, use the unchanged masked two-arm normal-weight-five five-S3
system with adjacent mask `[false,true,false,true,false]`, fixed-target
final S3, normal-seed branch priority, and exact group/S6/signed-row
verification. Run one constructed positive and altered-target negative in
a fresh 120-second/4-GiB process. Record full circuit size, build time,
whole wall/CPU/RSS, binary hash, and verdict. A positive SAT model must
replay exact five-point group addition and signed row. An OOM or timeout
is a bounded resource failure, not evidence of no decomposition.

Do not launch ordinary-target queries unless both constructed controls
pass. A later protocol must freeze blinded coordinate-only targets and
complete cold cost, relation rank, independent replay and matched signed
Frobenius rho accounting before a performance claim. No randomness or
post-outcome target selection is involved here. [pcc:unverified]
