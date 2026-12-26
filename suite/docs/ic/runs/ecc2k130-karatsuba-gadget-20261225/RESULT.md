# Exact Karatsuba GF(2^131) Boolean product control

The [prospective protocol](PROTOCOL.md) and optional Rust gadget were
committed at `3f711e3ae` before outcome. The first release build failed
before any test due to a missing **test-only** register helper; its
[pre-outcome amendment](AMENDMENT-01.md) and corrected source were committed
at `04246b9f8`. The unchanged production gadget then built and ran under
the frozen cap. The original schoolbook product remains the default.

The recursive polynomial Karatsuba product uses 2,699 coefficient ANDs
versus 17,161 schoolbook ANDs at degree 131. Each AND has three stored CNF
clauses; split, combine and exact reduction modulo
`x^131+x^13+x²+x+1` use XOR rows. The measured one-product systems,
including three 131-bit input/output registers, were:

| Encoding | Variables | Original CNF clauses | XOR rows | Construction s |
| --- | ---: | ---: | ---: | ---: |
| Schoolbook | 17,554 | 51,483 | 131 | 0.026916 |
| Karatsuba | 11,515 | 8,097 | 8,554 | 0.062115 |

The candidate saves 6,039 variables and 43,386 clauses, but adds 8,423
XOR rows and more than doubles this isolated construction time. This
tradeoff may worsen full-circuit propagation; no solver speedup follows
from CNF size alone. [pcc:unverified]

The single capped [control receipt](product.receipt.json) records 4.766 s
whole wall, 4.394 s child user, 0.207 s child system and 78,720 KB peak
child RSS under 120 seconds/4 GiB. The Rust1.88 release test binary SHA-256
was `2af0a01e733454f052ad4b5be767e8d0f49b31e836519b0e52238992b11d72c2`.
Each of `(0,0)`, `(1,1)`, `(2^130,2^129)` and the public generator/target
abscissae returned SAT with the native field product fixed as output, and
UNSAT after output bit zero was flipped. This checks four exact operand
pairs, including high coordinates, but is not exhaustive multiplication
verification. The receipt SHA-256 is
`386737db36bdc93d3b180c9af9c22acfecdd054d08b3b8ecabb470ad2cf357b8`;
raw stderr SHA-256 is
`2cc5680b18cf9c21c2b3e0ae8aae3085a180a34ae1cd0c4626a911110750fcc0`.

The failed [first build](failed-build.receipt.json) cost 124.515 s wall,
107.580 s user, 16.541 s system and 3,286,756 KB peak RSS; it generated
six E0425 errors and no test verdict. The corrected [release build](build-02.receipt.json)
cost 456.791 s wall, 1,163.827 s user, 43.470 s system and 5,309,396 KB
peak child RSS, with existing dependencies cached. The three receipt
SHA-256s in order are `5255060899d0bf3ff94019139d05c700175fd7df11851999d52020262a7706b8`,
`a17801bd4d405db68c4ee79c1d36d47da55e32f5553613a534b043d9c43c7267`,
and the control hash above. Raw build/control streams remain locally at
`.resume/karatsuba-gadget/`; artifact-store upload was unavailable.

This validates a standalone field gadget only. It has not yet been used
in the five-point relation collector, nor produced ordinary-target
relations, independent rank, a matched rho comparison, public-target
scalar or `p^{o(1)}` relation oracle. The next gate must compare complete
exact five-point circuits and require constructed group/S6/row replay
before any ordinary-target query. [pcc:unverified]
