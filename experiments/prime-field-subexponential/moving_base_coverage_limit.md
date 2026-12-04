# Amortizing moving factor bases still costs a polynomial exponent

Take `p` possible abscissae and split targets supported on `g` distinct
abscissae. One logged factor base of size `B` contains at most `binom(B,g)` of
the `binom(p,g)` targets. A family of `M` bases can cover them all only if

`M binom(B,g) >= binom(p,g)`.

Writing `B=p^alpha` and `M=p^mu` at exponent scale gives

`mu + g alpha >= g`.

Thus `B=p^o(1)` and `M=p^o(1)` cover only a `p^(-g+o(1))` fraction. Choosing a
new constant-size base for each target needs `p^(g-o(1))` bases. Minimizing the
larger of the two resource exponents sets

`alpha=mu=g/(g+1)`,

which remains polynomial for every fixed genus. Minimizing naive total base
entries instead chooses one universal base of size `Theta(p)` and already costs
`Omega(p)` logs. Sharing atoms cannot beat that union bound: full coverage
forces every abscissa to occur in the union because each occurs in some target.

The executable ledger records these exponents for genera two through seven.
The argument counts split divisor supports and ignores constant sign choices;
those do not change the exponent. It is not a lower bound against algorithms
that avoid factor-base logarithms entirely. It closes the proposal to amortize
the target-dependent bases produced by the moving-frame control. [pcc:unverified]
