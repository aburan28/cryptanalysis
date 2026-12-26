# Base-field p+1 weak Solinas and pseudo-Mersenne fields

Status: producer-run exploratory research; all results are [pcc:unverified]. No literature-novelty, independent-verification, isolated-benchmark, or standard-curve attack claim is made.

Implementation: `suite/examples/pplus1_solinas.rs` (relative path from repository root). Protocol: `PROTOCOL.md`. Diagram: `BOUNDS.svg`. PDF rendering: `REPORT.pdf`.

## 1. Question and scope

The question was whether sparse p+1 structure in Solinas and pseudo-Mersenne prime fields yields an ECDLP algorithm over F_p. The work separates two statements that must not be conflated:

1. A deliberately selected trace-zero curve has #E(F_p)=p+1, so Pohlig-Hellman (PH) directly exploits the factorization of p+1.
2. An arbitrary standardized curve has nonzero trace t and a large prime-order subgroup. Its ECDLP does not acquire a p+1 PH reduction merely because the field modulus has sparse structure.

All attack controls use synthetic fields and synthetic scalar witnesses. No production key, third-party system, or standardized nonzero-trace challenge was targeted.

## 2. Exact boundary for arbitrary curves

For E/F_p write

    #E(F_p) = p + 1 - t,   |t| <= 2 sqrt(p).

If a prime subgroup order r > 2 sqrt(p) also divides p+1, then r divides both #E and p+1, hence r | t. Hasse's bound forces t=0. Equivalently, on E(F_p),

    [p+1]P = [t]P.

For nonzero t this is multiplication by a nonzero scalar modulo a large prime subgroup order, not a projection into a smaller group.

Producer control at p=2029 on y^2=x^3+x gave #E=1940 and t=90; [p+1]P=[90]P held for all tested points. Therefore the positive constructions below do not transfer to standardized P-256 or Curve25519 groups.

## 3. Trace-zero constructors

For p = 3 (mod 4), every nonsingular curve

    E_a: y^2 = x^3 + a x, a != 0,

has order p+1. If chi is the quadratic character, f(-x)=-f(x) and chi(-1)=-1, so the x/-x terms in the point-count character sum cancel.

For other congruence classes, inert-CM reduction supplies trace-zero models. The experiment used the nine class-number-one discriminants

    D = -3, -4, -7, -8, -11, -19, -43, -67, -163.

For j not 0 or 1728, the model was

    k = j/(1728-j),   E: y^2 = x^3 + 3k x + 2k,

with y^2=x^3+1 and y^2=x^3+x for j=0 and j=1728. Across primes 5 <= p < 1000, 742 inert-CM models with good nonsingular reductions were point-counted: every one had exactly p+1 points, with zero failures. Every one of the 166 primes had at least one usable model. This finite check is consistent with, but does not replace, the CM theorem used for large fields.

## 4. Algebraic p+1 bounds from a sparse specification

Let X=2^w and construct p=g(X)-1 with

    g(x) = x^s prod_i g_i(x)^e_i.

Whenever p is prime,

    p+1 = X^s prod_i g_i(X)^e_i.

Every odd prime ell dividing p+1 divides some g_i(X), so ell <= |g_i(X)|. Powers of X contribute only the prime 2. Thus, if the largest odd polynomial component has b bits, PH gives a dominant-cost upper bound below 2^(b/2), up to the usual polynomial factors in the order bit length. Actual integer factorization can only improve this bound.

Useful special cases are:

- Shifted Mersenne: p=2^(m+e)-(2^e+1), hence p+1=2^e(2^m-1).
- Perfect power: if m | (n-e), p=2^n-(2^e a^m+1), A=2^((n-e)/m), hence p+1=2^e(A^m-a^m).
- General Solinas factorization: factor f(x)+1 over Z[x], then evaluate every factor at X=2^w.

This is a parameter-generation theorem, not a generic ECDLP speedup.

## 5. Standard-field factor screen

Componentwise factorization and primality checks gave the following producer-run values. "PH log2 work" is 0.5 log2 of the largest prime factor and omits constants and smaller factors.

| Field | log2 largest prime | PH log2 work |
|---|---:|---:|
| P-192 | 45.935 | 22.968 |
| P-224 | 156.682 | 78.341 |
| P-256 | 93.193 | 46.596 |
| P-384 | 187.122 | 93.561 |
| Curve25519 field | 94.838 | 47.419 |
| Ed448 field | 48.349 | 24.174 |
| P-521 | 1 | polynomial in log p |

Examples of the underlying identities are

    p_P256 + 1 = 2^96 (2^64+1) (2^96-2^64+1),
    p_Curve25519 + 1 = 2 (2^127-3) (2^127+3),
    p_P521 + 1 = 2^521.

These rows concern alternate trace-zero curves over the named fields, not the standardized curves themselves.

## 6. Direct base-field recovery controls

The producer implementation used only F_p elliptic arithmetic, supplied complete order factorizations, and checked every recovered scalar by scalar multiplication.

| Synthetic field | Curve | Secrets recovered and checked | Elliptic additions/doublings | Wall time |
|---|---|---:|---:|---:|
| 104-bit p=2^104-17 | y^2=x^3+x | 4/4 | 23,716 | 0.439 s |
| 113-bit p=2^112+2^80-2^64-2^32-1 | y^2=x^3+x | 4/4 | 32,215 | 0.568 s |
| 129-bit p=2^128+2^112-2^80+2^48-1 | y^2=x^3+x | 1/1, 128-bit secret | 918,497 | 25.865 s |

The 129-bit run used about 153 MiB RSS. These are exploratory container timings, not isolated benchmarks or comparisons against a same-target Pollard-rho implementation.

Earlier implementation failures are retained as scope evidence: an incorrect PH digit-generator choice and an incorrect CRT inverse modulus caused failed controls before correction; a composite p=1919 candidate was removed. An unrestricted combined integer-factorization run timed out at 300 seconds and was replaced by componentwise algebraic factorization. These failures are not mathematical results.

## 7. Negative cyclotomic-orbit experiments

For arbitrary nonzero-trace curves, the auxiliary order-(p+1) torus can be represented over F_p by Chebyshev coordinates. The experiment compared N=31=Phi_5(4), with ord_31(4)=5, against generic N=29 at p=5393, where both divide p+1.

The arbitrary-curve aggregate contained 60 curves with nonzero trace, spanning 51 distinct traces. An initial trace-zero smoke-test curve was explicitly excluded from this aggregate.

| Metric | N=31 | N=29 |
|---|---:|---:|
| Cases with usable factor base | 59 | 60 |
| Mean factor-base size | 7.373 | 7.133 |
| Full nontrivial curve orbits | 2 | 0 |
| Evaluation rank 3 | 59/59 | 60/60 |
| Full-degree eliminants | 59/59 | 60/60 |
| Mean target-x coverage | 0.02116 | 0.01961 |
| Mean unique pairs per operation | 0.86256 | 0.86673 |

Normalizing coverage by B^2 gives approximately 3.89e-4 and 3.85e-4, respectively. The observed difference is explained by factor-base size, not improved relation solving. This bounded experiment does not prove a general impossibility.

A subsequent compatibility search found an exact obstruction for the natural j=1728 construction. Implementing x -> -x on primitive N-torsion requires 4 | N, while sigma(z)=z^(2^w) is an automorphism of mu_N only when N is odd. They are incompatible. For j=0, no nondegenerate power-of-two example appeared for p<2000, N<=96. An arbitrary-exponent search for p<500, N<=48 found only the vacuous N=4, u=0 cases. The j=0 search is bounded evidence, not a universal theorem.

## 8. Constructive 256-bit field and full recovery

A 722-candidate product search at X=2^16 and total degree 16 produced five 256-bit primes. The sparsest is

    p = 2^256 - 2^208 - 2^160 + 2^112 - 1.

Its p+1 identity is

    p+1 = X^7 (X-1)^2 (X+1) (X^2-X+1) (X^2+X+1)^2
        = X^16 - X^13 - X^10 + X^7.

The largest odd component has 33 bits, certifying PH work below 2^16.5 directly from the sparse form. Complete factorization gives largest prime 22,253,377 (25 bits), or dominant cost about 2^12.2.

On synthetic trace-zero y^2=x^3+x over this field, the producer run recovered and independently scalar-multiplication-checked four secrets, including 255- and 256-bit values, using 97,014 elliptic additions/doublings in 8.193 seconds. The committed Rust control uses a fixed synthetic 256-bit scalar and the suite's checked PH implementation; its build status is recorded separately in `VALIDATION.json` and `RUN_REPORT.md`.

All five generated 256-bit primes had algebraic bounds of 32 or 33 component bits and actual largest prime 22,253,377.

## 9. Scaling to 512-bit fields

A 696-candidate search at total degree 32 produced five 512-bit primes using only x^s and Phi_3, Phi_4, Phi_6 factors. Every one had a certified bound below 2^16.5 and actual largest prime 22,253,377.

The sparsest example satisfies, at X=2^16,

    p+1 = X^16 (X^2+1) (X^2-X+1)^4 (X^2+X+1)^3.

Increasing degree and multiplicity increases the field size while retaining the same small component values and hence the same certified bound. No 512-bit PH wall-time run is claimed; the 512-bit result is primality, product, and bound validation only.

## 10. Pseudo-Mersenne scan

For p=2^n-c, n<=128, odd c<256, the scan found 659 eligible primes with explicit j=1728 or j=8000 trace-zero models and 609 complete p+1 factorizations. Examples include:

| Prime | Largest p+1 prime | Approximate PH log2 work |
|---|---:|---:|
| 2^69-201 | 28,387 | 7.40 |
| 2^65-163 | 89,209 | 8.22 |
| 2^104-17 | 268,501 | 9.02 |
| 2^115-129 | 279,073 | 9.05 |

A signed sparse Solinas scan of 830 polynomials (w=16, degrees 4..8, up to three signed inner terms) found 21 primes and 20 complete factorizations.

## 11. Decisions and remaining obligations

- Retain the constructive trace-zero weak-field generator and its algebraic bound.
- Do not describe it as an attack on arbitrary or standardized nonzero-trace ECDLP.
- Do not continue the current cyclotomic-orbit quotient without a new compatibility mechanism.
- Do not use the exploratory wall times as benchmark evidence.
- A future novelty review must check standard smooth-order weak-curve literature and Cunningham/Aurifeuillean factor constructions; no "first" claim is made here.

Formalization status: no Lean theorem is reported. The central divisibility bound is elementary but still requires a faithful formal statement of the factorization, prime divisors, and PH cost hypotheses. Lean sources, the pinned crypto-lean dependency, and a toolchain were unavailable through this PR channel. Recording this limitation does not discharge the repository's formalization expectation.

Research-kb/lead-atlas status: those private sibling resources were unavailable through this API session. No novelty or absence claim is based on their non-query.

## 12. Reproduction

From repository root:

```sh
cargo test --release --example pplus1_solinas
cargo run --release --example pplus1_solinas
```

Required suite-wide checks when a full checkout and Rust 1.87+ toolchain are available:

```sh
cargo test --manifest-path suite/Cargo.toml --release --example pplus1_solinas
cargo clippy --manifest-path suite/Cargo.toml --release --lib --bin ca-icx --test icx -- -D warnings
```

The exploratory session had no Rust toolchain and could not clone the private suite through the available authenticated channel. Therefore local Rust build and clippy are not claimed. Independent mathematical mirrors of every pinned product, primality claim, expected bit length, and CM candidate count passed; see `VALIDATION.json`.

## References

- S. Pohlig and M. Hellman, "An improved algorithm for computing logarithms over GF(p) and its cryptographic significance," IEEE Transactions on Information Theory 24 (1978), 106-110. https://doi.org/10.1109/TIT.1978.1055817
- H. Cohen, A Course in Computational Algebraic Number Theory, Springer, 1993 (CM reduction and supersingularity background).
- J. H. Silverman, The Arithmetic of Elliptic Curves, 2nd ed., Springer, 2009 (trace, Hasse bound, CM and supersingular reduction background).
