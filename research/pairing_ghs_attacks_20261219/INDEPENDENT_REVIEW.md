# Independent review corrections

The first revision was not accepted. Independent review found the following defects, corrected in the current revision:

1. **Arbitrary unconstrained inversion is not easy.** The earlier `([a]G,G)` construction assumed the target exponent `a`. Recovering it from arbitrary `z=e(G,G)^a` is the target-group DLP. The text and exhaustive fixture now label this a planted semantic control, not an inversion algorithm.
2. **Proper-subfield norm obstruction.** The norm lead now starts with the standard `r | Φ_k(q)` annihilation test; the harness tests when `(q^k-1)/(q^d-1)` vanishes modulo `r`.
3. **Cover admission.** Added attestations for equations, resolution, correspondence semantics, and exceptional branches. Common certified rank is required only for shared linear algebra; native-rank single-arm experiments are not rejected on that ground.
4. **Frobenius helper removed.** It computed products/sums without validating an automorphism, orbit, or base-field image, and its integer negation test was not a valid Frobenius example.
5. **Arithmetic/API corrections.** Prime moduli are checked, exponent zero is reduced, zero/bad modulus cases are handled, zero factorization is rejected, and the `F_5^×` test correctly records group order four.
6. **Protocol coverage clarified.** Infinity, subgroup, non-image, degeneracy, independent pairing verification, and operation ledgers remain explicit unimplemented requirements. Cofactor clearing must preserve/track the logarithm relation.

The current 9-test arithmetic/admission harness remains a toy self-check `[pcc:unverified]`, not independent verification or an attack implementation.
