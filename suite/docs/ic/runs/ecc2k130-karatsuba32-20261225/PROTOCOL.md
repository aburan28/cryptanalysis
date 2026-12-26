# Prospective threshold-32 Karatsuba ECC2K-130 gate

Status: frozen before implementation test outcomes. The standalone full
Karatsuba field gadget passed exact checks, but the all-Karatsuba two-arm
circuit exhausted a 4-GiB address-space cap before construction finished.
This tests one fixed hybrid, not a parameter sweep.

At every binary polynomial multiplication of width `n > 32`, use the
existing three-product Karatsuba split and XOR combine. At `n <= 32`,
use a schoolbook coefficient AND matrix and XOR-reduce its local polynomial
coefficients. The resulting 131-bit product has 7,696 AND leaves by the
fixed recurrence, versus 17,161 schoolbook and 2,699 full-recursion
Karatsuba. Reduce modulo the same published `x^131+x^13+x²+x+1`.
The threshold is exactly 32; do not tune it after outcomes. Preserve
schoolbook and full-Karatsuba entry points. Record one-product variables,
stored CNF clauses, XOR rows and construction time.

First, in one fresh Rust1.88 release process capped at 120 seconds and
4 GiB address space, test the four exact operand pairs from the preceding
gadget protocol: `(0,0)`, `(1,1)`, `(2^130,2^129)`, public generator/target
abscissae. Fix the native field product as output and require SAT; flip
output bit zero and require UNSAT. Preserve create-new streams/receipt.
If this fails or exhausts resources, do not run a full-circuit control.

If the field gate passes, build the *same* masked two-arm normal-weight-five
five-S3 circuit with the threshold-32 product backend. Keep the adjacent
mask `[false,true,false,true,false]`, fixed-target final S3, normal-seed
branch priority, exact group/S6/signed-original-column verifier and
constructed positive/altered-target negative inputs unchanged. Run one
fresh 120-second/4-GiB capped process and record full circuit variables,
clauses, XOR rows, construction, whole wall/CPU/RSS, binary hash and
verdict. SAT must replay exact five-point addition and signed row;
the altered fixed target must be UNSAT. A construction failure is a
resource result, not a decomposition result.

Passing these controls is not ordinary-target yield. A later protocol must
freeze coordinate-only blinded targets, complete cold build/query/replay
costs, relation rank and a matched rho baseline before any attack claim.
No randomness or post-outcome target selection is used. [pcc:unverified]
