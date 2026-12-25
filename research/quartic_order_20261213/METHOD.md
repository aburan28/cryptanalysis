# Why the section identities test principality

[pcc:unverified] Let H denote a line section on the smooth quartic.
The verifier checks that degree-seven multiples of the three partial
derivatives span all forms of degree seven. A common projective zero
would contradict this. Smoothness also gives geometric integrality
by Bézout. A smooth plane quartic has genus three and canonical class H.
Write R_k for sections of kH, computed as degree-k forms modulo the
equation. The plane restriction sequence identifies these spaces.
The equation is monic in X so exponents of X below four give a basis.

For each rational effective divisor D of degree eight represent
[D − 2H] by W_D = H⁰(6H − D) inside R_6. Its dimension is 14.
Use Z² for the zero representative's defining conic. For Q = (0,q,1)
and P off Y = qZ, initialize

    D = div(Z) + div(Y − qZ) − Q + P.

The line misses the curve at [1:0:0]. After removing Z, the restriction
of a quintic to the line must be divisible by F(X,q,1)/X, including
multiplicity. The fourth constraint is vanishing at P. This produces
[D − 2H] = [P − Q]. Distinct points have nonzero difference because
a degree-one function would make the curve rational.

## Sum and residual

Use the product W_A W_B inside R_12. Its elements vanish on A+B.
The containing space H⁰(12H − A − B) has dimension 30 by
Riemann–Roch. Reaching rank 30 proves equality. Require a sextic
times every element of R_6 to belong to that product space.
This gives U = H⁰(6H − A − B), of dimension six, since R_6 is
base-point-free. For nonzero f in U let div(f) = A+B+C.
Require a sextic h to satisfy hU ⊂ f R_6. This gives W_C since
6H − A − B has degree eight and is base-point-free. Thus the
operation represents minus the sum. Computing the binary prefix with
a sign bit implements the prescribed integer multiple up to sign,
which does not affect the zero test.

All dimensions above follow from degree greater than 2g−2.
Base-point-freeness for degree at least 2g follows by subtracting one
geometric point in Riemann–Roch. Products stop only on attaining the
known upper dimension. Linear constraints stop early only on attaining
the lower dimension already guaranteed by containment of the desired
space. No expected order or trace is used to select a rank.

## Final test

Let B = div(Z²), choose nonzero f in W_A, and solve h W_A ⊂ f W_B
for h in R_6. A nonzero solution exists exactly when A is equivalent
to B. Indeed div(h/f) + A − B is then effective by base-point-freeness
and has degree zero, so is zero. Conversely a function of divisor
B − A multiplied by f gives such an h. At this step the solver takes
all constraints unless the kernel has already become zero.

The implementation follows the large-model section-space method of
Khuri-Makdisi, with the same degree choices as the repository's
p224_jacobian_km.py. It does not call that code or consume its outputs.
The alternate replay interchanges P and Q and uses a different residual
section. It is a robustness control within the same algorithm.
