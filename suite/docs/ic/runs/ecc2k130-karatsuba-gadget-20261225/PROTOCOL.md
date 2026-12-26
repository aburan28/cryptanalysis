# Prospective GF(2^131) Karatsuba SAT multiplier gate

Status: frozen before implementation test outcomes. This is a field-gadget
feasibility and equivalence gate, not a relation query.

The existing Boolean field product uses all `131²=17,161` coefficient ANDs,
three CNF clauses per AND, and exact reduction modulo the published
`x^131+x^13+x²+x+1`. Add an **optional** recursive binary Karatsuba
polynomial product gadget. Split at `floor(n/2)`, compute low, high and
XOR-summed cross products, then combine coefficients linearly before the
same exact field reduction. The existing schoolbook encoding remains the
default. Do not change source domains, S3 equations, branch priority,
factor bases, target coordinates or witness verification in this gate.

In a Rust1.88 release test, measure original and candidate one-product
variable, original CNF and XOR row counts and construction times. The
candidate must use fewer CNF clauses than schoolbook and yield the same
field product for predeclared edge pairs: `(0,0)`, `(1,1)`, the two highest
field basis bits, and the public ECC2K-130 generator/target abscissae.
For each pair, fix both input bit vectors, demand the exact reference
product (SAT), and then flip output bit zero (UNSAT). The reference product
uses the native field arithmetic, outside the SAT model. Preserve a
create-new stdout, stderr and resource receipt for the release test in a
fresh child capped at 120 seconds wall and 4 GiB address space. A failed
control rejects the gadget; resource exhaustion remains censored. Record
release build cost separately. No randomness or target selection is used.

Passing this gate only establishes exact arithmetic and smaller stored CNF
for one product. A later prospective integration and ordinary-target panel
must measure whole-circuit costs, exact group witness replay, relation
yield, rank and matched rho before any attack claim. [pcc:unverified]
