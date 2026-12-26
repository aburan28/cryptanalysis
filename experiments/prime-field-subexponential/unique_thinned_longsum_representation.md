# A random thinned base has a unique long-sum witness with constant probability

This note concerns the **supply** of representations, not their recovery.
The target is a uniform class in the Jacobian of a smooth fixed-genus curve
over a growing prime field. A second-moment calculation shows that a random
thinning of a subexponential point base leaves exactly one length-`m`
representation with constant probability. It does not implement the
long-sum inversion oracle or improve the discrete-logarithm exponent.
[pcc:unverified]

A later pattern-rank argument bounds every fixed factorial moment
of the representation count by `p^o(1)` on the polylogarithmic
random-base schedule. This makes reduction modulo `p` an exact
membership test on typical bases **if** its group-algebra target
coefficient can be evaluated quickly; that evaluator remains open.
[pcc:unverified]

## Statement

Fix `g >= 2`. Let `C/F_p` be a smooth genus-`g` curve with a rational base
point `P_0`, let `J=Jac(C)(F_p)`, `N=#J`, and `n=#C(F_p)`. Sample
`P_1,...,P_B` independently and uniformly from `C(F_p)`. Keep each index
independently with probability `q`. Draw `T` uniformly from `J`, independently
of the points and the thinning, and set

`X = #{A subset {1,...,B}: |A|=m, all indices in A kept, sum_(i in A)[P_i-P_0]=T}`.

Suppose `B,m,q` vary with `p` so that `B,m=p^{o(1)}`,
`B>=m`,

`eta=(q^(-1)-1)*m^2/(B-m+1) -> 0`,

and

`lambda = binom(B,m) q^m/N -> lambda_0` with `0<lambda_0<1`.

Then

`Pr(X=1) >= lambda_0-lambda_0^2-o(1)`.

The same bound holds uniformly for each **fixed** target `T`
when the randomness is only in the sampled base and thinning;
the pointwise proof appears below. [pcc:unverified]

In particular `lambda_0=1/2` gives `Pr(X=1) >= 1/4-o(1)`. The probability
averages over the sampled base, thinning, and uniform target. Consequently,
for all sufficiently large `p`, at least `1/7-o(1)` of fixed sampled
thinned bases have target success at least `1/8`: a random variable in
`[0,1]` with mean at least `1/4-o(1)` obeys this bound. This does not say
that a particular base
or target has a witness, or that a unique witness can be found efficiently.
[pcc:unverified]

## Pair collision bound

Let `nu` be the distribution of `[P-P_0]` for uniform `P in C(F_p)`.
The unramified curve-character estimate used in
[the fixed-genus coverage argument](prime_field_subexponential.md) gives
`|hat(nu)(chi)| <= delta=O_g(p^(-1/2))` for every nontrivial character of
`J`. For two independent sums of `k` sampled points, character
orthogonality therefore gives

`c_k := Pr(S_k=S'_k) = (1/N) sum_chi |hat(nu)(chi)|^(2k)
     <= 1/N + delta^(2k)`.

For `k>=g+1`, the Weil bounds `N=p^g(1+O_g(p^(-1/2)))` and
`delta=O_g(p^(-1/2))` imply `c_k <= (1+O_g(p^(-1)))/N`, uniformly in
`k`. For `1<=k<=g`, a simpler bound is enough: fix all but the last of
the `2k` sampled points. Equality of the sums specifies the Abel class of
the last point. The map `P -> [P-P_0]` is injective for genus at least one,
so at most one of the `n` rational points works. Thus `c_k<=1/n=O_g(1/p)`.
This argument applies to both hyperelliptic and non-hyperelliptic curves.
[pcc:unverified]

## Factorial moments and overlaps

The uniform target gives the exact first moment `E[X]=lambda`. Two distinct
`m`-subsets with `m-k` common indices have `k` indices unique to each.
Their common point sum cancels. Averaging over the uniform target and the
independently sampled points makes the probability that both have target
sum `T` equal to `c_k/N`. Their joint thinning probability is `q^(m+k)`.
There are

`binom(B,m) binom(m,k) binom(B-m,k)`

ordered pairs of this kind. Hence the exact second factorial moment is

`E[X(X-1)] = lambda * sum_(k=1)^m binom(m,k) binom(B-m,k) q^k c_k`.

The terms `k<=g` are at most

`(lambda/n) sum_(k=1)^g binom(m,k) binom(B-m,k) q^k
 = p^(-1+o(1))`,

because `g` is fixed and `m,qB=p^{o(1)}`. For the other terms, insert
`c_k<=(1+o(1))/N`. Let `H` be the overlap size of two independent uniform
`m`-subsets of `{1,...,B}`. The large-`k` contribution is at most

`(1+o(1)) lambda^2 E[q^(-H)]`.

The factorial moments of this hypergeometric overlap are
`E[(H)_j]=(m)_j^2/(B)_j`. Expanding `q^(-H)` in falling factorials gives

`E[q^(-H)]
 = sum_(j=0)^m ((q^(-1)-1)^j/j!) (m)_j^2/(B)_j
 <= exp(eta) = 1+o(1)`.

The displayed `eta` condition is the one used by the
proof. The earlier sufficient condition `qB/m^2->infinity`
implies it when `B/m->infinity`, but is unnecessarily
strong when `q` tends to one. In particular `q=1`
makes `eta=0` regardless of typical overlap size.

Thus `E[X(X-1)] <= lambda^2+o(1)`. Since the integer-valued `X` obeys
`1_{X=1} >= X-X(X-1)`, the stated lower bound follows. The proof needs
only the first two factorial moments; it does not assert a Poisson law.
[pcc:unverified]

### Uniform fixed-target version

The same lower bound holds when `T` is **any fixed class**,
with probability taken only over the sampled points and
thinning. The assumptions force `m->infinity`: bounded `m`
would make `binom(B,m)q^m<=B^m=p^o(1)`, smaller than
`N=p^(g+o(1))`. For `s>=2g+2`, character orthogonality
also gives the pointwise estimate

`max_Z Pr(sum of s independent sampled classes=Z)
 <=1/N+delta^s=(1+O_g(p^(-1)))/N`.

Thus, uniformly in fixed `T`, the first moment is
`E_B[X_T]=(1+o(1))*lambda`. [pcc:unverified]

For a pair of `m`-subsets with `h=m-k` common indices,
write its sums as `C+U_1` and `C+U_2`, where `C` is the
common `h`-sum and `U_1,U_2` are independent `k`-sums.
If `h>=2g+2`, the pointwise bound on `C` gives

`Pr(C+U_1=C+U_2=T)
 <=(1+o(1))*c_k/N`.

If `h<2g+2`, then `k>=2g+2` for all large `p`;
conditioning on `C` and applying the pointwise bound
to both unique sums gives at most `(1+o(1))/N^2`.
Consequently, pairs with `k<=g` contribute
`p^(-1+o(1))` to the second factorial moment, as before,
and every other pair contributes at most
`(1+o(1))/N^2`. The same hypergeometric overlap bound
therefore gives, uniformly for every fixed `T`,

`E_B[X_T(X_T-1)]<=lambda^2+o(1)`,
`Pr_B(X_T=1)>=lambda_0-lambda_0^2-o(1)`.

At `lambda_0=1/2`, every prescribed target has unique-witness
probability at least `1/4-o(1)` under a fresh random base.
This strengthens the supply statement but supplies no witness
locator or fast coefficient evaluator. [pcc:unverified]

## One explicit subexponential parameter regime

Put `L=log p`, `b=c sqrt(L log L)` for fixed `c>0`, and
`B=ceil(exp(b))`. Choose an integer `D>g/c^2+2`, set
`m=ceil(gL/b)+D`, and define

`q = (p^g/(2 binom(B,m)))^(1/m)`.

Then `q` is in `(0,1)` for large `p`, and
`lambda=p^g/(2N)=1/2+o(1)`. Stirling's formula gives

`log q = -(D_eff*c^2/g-1/2+o(1)) log L`,

where `D_eff=m-gL/b` lies in `[D,D+1)`. Thus `q` is an inverse power of
`log p`, while `qB=exp(b-O(log L))` exceeds `m^2` by a growing factor.
Sampling and storing the base, as well as drawing the thinning, cost
`p^{o(1)}` field operations. One can use `p^g` rather than knowing `N` to
set `q`, since `N/p^g=1+o(1)`. This is an existence/supply calculation,
not an inversion-cost bound or a benchmark. [pcc:unverified]

The independently sampled base can be conditioned to have distinct points:
the probability of a duplicate is `O(B^2/p)=o(1)`. On a hyperelliptic curve,
the same estimate excludes two sampled points with the same abscissa, so the
distinct-root factor encoding loses only `o(1)` probability. The analogous
statement holds for any fixed-degree map to `P^1`. [pcc:unverified]

A smaller **polylogarithmic-base schedule** also meets the same
moment hypotheses. Let `L=log p`, `B=ceil(L^2)`, and let `m` be the
least integer with `binom(B,m)>=p^g`. Define

`q=(p^g/(2*binom(B,m)))^(1/m)`.

Stirling and monotonicity of `binom(B,m)` below `B/2` give
`m=(g+o(1))*L/log L`. The one-step overshoot is at most
`(B-m+1)/m=O_g(L*log L)`, so
`0>=log q>=-O_g((log L)^2/L)` and `q=1-o(1)`. Consequently
`lambda=p^g/(2N)=1/2+o(1)` and
`qB/m^2~(log L)^2/g^2->infinity`. Also `B^2/p=o(1)`, so the
distinct-point and unramified-fiber restrictions remain negligible.
The same second-moment argument gives a unique representation with
probability at least `1/4-o(1)`. The sampled and kept bases both
have only `Theta((log p)^2)` points. This is still a supply result,
not an inverter. [pcc:unverified]

The weaker `eta` condition permits a smaller base while
retaining `m=o(log p)`. Fix `0<epsilon<1`, put
`L=log p`, `B=ceil(L^(1+epsilon))`, choose the least
`m` with `binom(B,m)>=p^g`, and set

`q=(p^g/(2*binom(B,m)))^(1/m)`.

Stirling gives
`m=(g/epsilon+o(1))*L/log L`. The one-step
overshoot is at most `(B-m+1)/m`, so
`-log q=O_g((log L)^2/L)` and
`eta=O_g(L^(-epsilon))=o(1)`. Yet
`qB/m^2=Theta_g(L^(epsilon-1)*(log L)^2)->0`,
so the old sufficient hypothesis would not cover this
schedule. The first/second-moment proof still yields a
unique witness with probability at least `1/4-o(1)`
for every fixed target. The base has
`Theta(L^(1+epsilon))` points, `2^m=p^o(1)`,
and duplicate-point probability `O(B^2/p)=o(1)`.
[pcc:unverified]

The retained subset count is also typical, despite the
large unweighted overlap. If `Y=binom(K,m)` for the
retained index count `K`, then exactly

`E[Y]=binom(B,m)q^m=p^g/2`,
`E[Y^2]/E[Y]^2=E[q^(-H)]<=exp(eta)=1+o(1)`.

Thus `Y=(1+o_p(1))*p^g/2`, supplying the
`M/N=O(1)` condition used by the fixed-r multiplicity
argument on a typical base. An even smaller illustrative
choice `B=ceil(L*log L)` gives
`m=(g+o(1))*L/loglog L` and
`eta=O_g(1/log L)` by the same overshoot calculation;
it too has `m=o(L)` and a `p^o(1)`-size base. These
are supply and parameter improvements, not a subset
locator or an end-to-end exponent improvement.
[pcc:unverified]

More generally, let `f=f(L)->infinity` with
`log f=o(sqrt(L))`, set `B=ceil(L*f)`, and choose
`m,q` by the same least-binomial rule. Then
`m=(g+o(1))*L/log f`, `m/B=o(1)`,
`-log q=O_g((log f)^2/L)=o(1)`, and
`eta=O_g(1/f)=o(1)`. Thus `f` may grow arbitrarily
slowly while `m=o(L)` and the unique-witness supply
bound persists. This does not reduce the unknown
inversion cost. A hypothetical target-conditioned solver
with total cost `K^O(1)*2^O(m)` on positive and empty
calls would still take `p^o(1)` on every such schedule;
no such solver has been constructed. [pcc:unverified]

The base-size order is sharp for the sublinear-length
subset construction: if `B=O(L)` and `m=o(L)`, then
`binom(B,m)<= (e*B/m)^m=exp(o(L))`, whereas
`N=p^(g+o(1))=exp((g+o(1))*L)`. Consequently
`binom(B,m)q^m/N->0` for every `q<=1`, so no
constant-supply regime of this form exists with
`B=O(L)`. The slowly diverging factor `f` is needed
for this method, not proved necessary for arbitrary
index-calculus algorithms. [pcc:unverified]

The smaller base does not rescue ordinary AG-code list
decoding. On the typical retained base `K=(1+o_p(1))*L*f`,
the target-conditioned evaluation code has dimension
`r=m-g+1~m`. A witness codeword has `m` zero positions,
whereas the usual Johnson/Guruswami--Sudan agreement scale
is `sqrt(K*r)`. Here
`m/sqrt(K*r)=Theta_g(1/sqrt(f*log f))->0`.
Thus that standard interpolation radius remains too far
from the sought witness; a target-aware method would be
needed. [pcc:unverified]

### A bounded-digit base below the logarithmic point count

There is a distinct supply variant that replaces subset
indicators by positive bounded coefficients. Put `L=log p`
and choose **any** integer sequence `B->infinity` with
`B=o(L/log L)`. Let `H` be the nearest integer to
`(p^g/2)^(1/B)`. Then `H=p^o(1)`, `B/H=o(1)`, and
`M=H^B=(1/2+o(1))*N`: indeed
`log H~gL/B>>log L`, so the integer-rounding error
in `B*log H` is `O(B/H)=o(1)`. For example,
`B=floor(g*L/(2*log L))` also obeys the needed
`B/H=o(1)` and `B*H*delta=o(1)` bounds, with
`H=L^(2+o(1))`; the general
choice allows `B` to diverge arbitrarily slowly. Sample
independent uniform `Q_i=[P_i-P_0]` and use all digit
vectors `a in {1,...,H}^B`. For uniform independent
`T in J`, let `X` count vectors with `sum_i a_i Q_i=T`.
Then `E[X]=M/N=1/2+o(1)` and
`Pr(X=1)>=1/4-o(1)`. This uses only
`B` distinct curve points with probability `1-o(1)`, but is a
representation-supply statement, not an inversion
algorithm. [pcc:unverified]

Here is the collision proof, including small-order
characters. For a character `chi` of `J`, set

`F_chi=sum_(a,b=1)^H hat(nu)(chi^(a-b))`.

Fourier orthogonality and subtraction of the `M`
diagonal vector pairs give the exact identity

`E[X(X-1)]=(1/N^2)*sum_chi F_chi^B-M/N`.

The trivial character contributes `M^2/N^2`.
For character order `t>H`, only `a=b` gives the
trivial power, so `F_chi=H*(1+O_g(H*delta))` with
`delta=O_g(p^(-1/2))`. Since `B*H*delta=o(1)`,
the sum over these characters contributes
`M/N+o(1)`, cancelling the diagonal subtraction.
For `2<=t<=H`, at most `H^2/t+H` ordered digit
pairs have `a=b mod t`, whence

`0<=F_chi/H^2<=1/t+1/H+delta<=1/2+o(1)`.

The number of characters of exact order `t` is at
most `t^(2g)`, using the `2g`-generator bound for
`J(F_p)`. Their **order-wise** normalized total is
at most

`sum_(t=2)^H t^(2g)*(1/t+1/H+delta)^B=o(1)`.

Indeed the `t=2,3` terms decay as `(1/t+o(1))^B`;
for `4<=t<=H`, `H*delta=o(1)` makes the inner
base at most `3/t` for all large `p`, and
`sum_(t>=4)t^(2g)*(3/t)^B=O_g((3/4)^B)`.
This bound needs only `B->infinity`, not a comparison
between `B` and `log H`. Their total contribution
to the factorial moment is `o(1)`.
Thus `E[X(X-1)]<=(M/N)^2+o(1)`, and the same
integer-valued second-moment inequality yields the
unique-witness bound. [pcc:unverified]

Positive digits also give a fixed-target **first**
moment: for every `T`, `E[X_T]=M/N+o(1)`.
Indeed for `t>H`, each `chi^a` is nontrivial and
`|sum_(a=1)^H hat(nu)(chi^a)|<=H*delta`; for
`2<=t<=H`, the normalized sum has absolute value
at most `1/t+1/H+delta`. The Fourier error is
bounded by
`(M/N)*(N*delta^B+sum_(t=2)^H
t^(2g)*(1/t+1/H+delta)^B)=o(1)`.
We have **not** established a fixed-target second
factorial moment for the unshifted digit count or an
efficient positive/empty digit solver. In particular,
the smaller point base does not bypass the
generic-group inversion barrier or prove a faster
DLP algorithm. [pcc:unverified]

A constant-size **known random shift** nevertheless
transfers unique-witness supply to every prescribed
target. Independently sample `s=2g+2` more curve
points and set `U=sum_(j=1)^s [R_j-P_0]`. Its law is
`nu^(*s)`. The nontrivial character bound gives

`TV(law(U), uniform(J)) <= N*delta^s/2=O_g(p^(-1))`.

For any fixed `T`, independent of the digit base,
count solutions of `U+sum_i a_i Q_i=T`. Conditional
on the base, the effective target `T-U` is within
that total-variation distance of a uniform target;
averaging gives unique-witness probability at least
`1/4-o(1)`. The shift is explicitly known as a sum
of only `O_g(1)` sampled point classes, so it adds
only constant many columns to a possible relation
base. This supplies no locator, relation-rank proof,
or end-to-end DLP algorithm. [pcc:unverified]

The shift can use a **fixed shared point pool** rather
than fresh private columns per relation. Keep the
bounded-digit `B,H` above, fix `epsilon>0`, and sample
`C=ceil((1+epsilon)*B)` independent curve classes
`R_1,...,R_C` once. Conditional on this pool, let
`mu_R` be the law of `U_b=sum_j b_j R_j` for uniform
independent digits `b_j in {1,...,H}`. Character
orthogonality gives the exact averaged squared Fourier
mass

`E_R[sum_(chi != 1)|hat(mu_R)(chi)|^2]
 =sum_(chi != 1)(F_chi/H^2)^C`.

For character order `t>H`, the summand is
`H^(-C)*(1+O_g(C*H*delta))`; summing gives
`N/H^C*(1+o(1))=p^(-epsilon*g+o(1))`.
For orders `2<=t<=H`, the same order-wise estimate
with exponent `C` gives `o(1)`. By Fourier inversion,
Cauchy--Schwarz, and Markov,

`TV(mu_R,uniform(J))
 <= (1/2)*sqrt(sum_(chi != 1)|hat(mu_R)(chi)|^2)
 =o_p(1)`.

Thus with probability `1-o(1)` over one fixed shared
shift pool, its digit choices approximate uniform
targets. For any fixed digit base and target `T`,
the probability over `b` of exactly one `a` solving
`sum_i a_i Q_i+sum_j b_j R_j=T` differs by `o(1)`
from the fraction of uniquely represented targets
of that digit base. Averaging over digit bases gives
at least `1/4-o(1)` success; in particular a constant
fraction of digit bases have constant success over
shift digits. All relation rows use the same `B+C`
point columns, and `B+C` may diverge arbitrarily
slowly. Full row rank, a positive/empty digit inverter,
and the end-to-end DLP bound remain open.
[pcc:unverified]

There is a partial **shift-column rank** conclusion.
Fix a digit base, a shared shift pool, and a target
for which the successful shift set

`S_T={b in {1,...,H}^C: a unique a satisfies
      sum_i a_i Q_i+sum_j b_j R_j=T}`

has density at least a constant `c>0`. Let `ell>H`
be prime. Every proper linear subspace of `F_ell^C`
is contained in a nonzero linear hyperplane. Fixing
all but a coordinate with nonzero coefficient leaves
at most one permitted digit in `{1,...,H}`, so that
hyperplane contains at most `H^(C-1)` digit vectors.
Hence at most `1/(cH)` of the successful shifts lie
in any proper subspace. Independent uniform samples
from `S_T` therefore span all `C` shift coordinates
over `F_ell` after `C` accepted rows with probability
at least `1-O(C/(cH))=1-o(1)`.

This does **not** establish full coefficient-row rank:
the `B` recovered digit coordinates can be correlated
with the shift coordinates. For homogeneous zero-target
relations in a prime-order component with a nonzero
factor-base log vector, rank is in fact
at most `B+C-1`, since the true factor-base log vector
lies in the kernel. Solving its scale needs an anchor;
known-scalar targets give inhomogeneous equations, but
their full rank remains to be proved. The `ell>H`
condition is not automatic for every Jacobian order.
[pcc:unverified]

Both coordinate projections can be controlled by a
slightly larger shared pool. Take instead
`C=ceil((2+epsilon)*B)`. Jensen and the same Fourier
calculation give

`E_R[sum_(chi != 1)|hat(mu_R)(chi)|]
 <=sum_(chi != 1)(F_chi/H^2)^(C/2)=o(1)`.

The high-order part is
`N/H^(C/2)*(1+o(1))=p^(-epsilon*g/2+o(1))`;
the order-wise low-character sum tends to zero
because `C/2->infinity`. Thus, with probability
`1-o(1)` over the pool, Fourier inversion gives the
**pointwise relative** estimate

`sup_(x in J)|N*mu_R(x)-1|=o(1)`.

Fix a digit base whose unique-target fraction is
`rho>=c>0`. Exactly `rho*N` digit vectors map to
unique targets, a constant fraction of its `M~N/2`
digit box. Conditional on an accepted random shift
for any prescribed target, each of those unique
digit vectors occurs with probability
`(1+o(1))/(rho*N)`. A proper subspace of
`F_ell^B`, for prime `ell>H`, intersects the digit
box in at most `H^(B-1)` vectors. Hence `B`
accepted rows span the `B` recovered-digit
coordinates with probability `1-O(B/(cH))=1-o(1)`.
With `O(B+C)` accepted rows, both coordinate
projections span their respective spaces. Their
combined rows may still occupy a proper subspace;
full relation rank and a scale anchor remain open.
[pcc:unverified]

There is a **restricted cyclic-prime rank case**.
Assume `J(F_p)=<G>` has prime order `ell=N>H`,
and suppose a fast `F_p` target-coefficient oracle
supports the interval extractor below.
Fix a digit base with unique-target fraction
`rho>=c>0` and any fixed shared shift pool. Draw
`r` uniformly from `F_ell`, draw `b` uniformly from
the shift digit box, and query for `a` satisfying

`sum_i a_i Q_i+sum_j b_j R_j=r*G`.

Because `r*G` is uniform on all of `J`, conditional
on a unique hit the pair `(a,b)` is distributed
as independent uniforms on `A_unique x {1,...,H}^C`,
where `A_unique` contains exactly `rho*N` digit
vectors and has density `rho*N/M=Theta(1)` in
`{1,...,H}^B`. Any proper subspace of
`F_ell^(B+C)` lies in a nonzero hyperplane. If its
linear equation has a nonzero shift coefficient,
at most `1/H` of the product set lies in it; if
it uses only original-digit coefficients, at most
`M/(rho*N*H)=O(1/H)` lies in it. Thus after
`B+C` unique-hit rows, the full coefficient
matrix has rank `B+C` with probability
`1-O((B+C)/H)=1-o(1)`. The known right sides `r`
then determine all factor-base logs by linear
algebra. A further unique target representation
would determine a requested DLP. [pcc:unverified]

This is only a conditional rank theorem for the
full-group prime cyclic case. The algorithm need not
identify which accepted rows came from unique hits:
those occur with probability `rho>=c`, never cancel
modulo `p`, and their hidden subset has the full-rank
distribution above. Other nonzero-coefficient trials
may yield extra rows, each checked by group addition.
A sufficiently large constant times `B+C` trials
contains `B+C` unique-hit rows with probability
`1-o(1)`; adding verified rows cannot lower rank.
Generic Jacobians need not be cyclic or prime order,
and the coefficient evaluator is still missing.
No end-to-end `p^o(1)` algorithm follows.
[pcc:unverified]

In that restricted prime-cyclic case the shift pool
may be omitted entirely. Uniform known-scalar
`r*G` already ranges over the whole Jacobian.
Here certified `N` and generator `G` are part of the
stated DLP input; deriving or certifying them if
absent is an additional setup cost.
For a random digit base, let `rho` be its fraction
of uniquely represented targets. The supply bound
gives `E[rho]>=1/4-o(1)`, so at least
`1/7-o(1)` of bases have `rho>=1/8`. On any such
base, the hidden unique-hit relations
`sum_i a_i Q_i=r*G` have `a` uniform on the
constant-density set `A_unique`. The same
hyperplane count shows `B` such rows span
`F_N^B` with probability `1-O(B/H)=1-o(1)`.
Their known `r` right sides determine all `B`
factor-base logs. [pcc:unverified]

For clarity, a **hypothetical** `F_p` coefficient
oracle for every restricted digit box and target,
with `p^o(1)` uniform setup-plus-query cost,
suffices: a unique count is one modulo `p`, and
binary interval queries extract a verified witness
from any nonzero coefficient. No uniqueness
certificate is required for relation collection.
With a capped
`O(B)`-trial relation batch, a constant fraction
of fresh bases yield a full-rank system with
constant probability. Resampling failed batches
gives expected `p^o(1)` setup, relation collection,
and linear algebra. For a requested `Q=xG`, draw
known uniform `s` and query `Q+sG`; a unique
digit representation occurs with probability
`rho>=1/8` on a good base and gives
`x=sum_i a_i log_G(Q_i)-s mod N` after direct
verification. Cap failed target trials and restart
the base batch, so every emitted logarithm is
verified and expected total work remains `p^o(1)`
**conditional on that modular oracle**. This is not
an algorithm for generic Jacobians or an oracle
construction. [pcc:unverified]

The same supply and rank proof applies if the
`Q_i` are independent uniform elements of an
opaque prime-order group, where the nontrivial
Fourier bound is `delta=0`. Therefore a modular
coefficient oracle with the stated `p^o(1)` cost
using only generic-group operations would combine
with this reduction to contradict the standard
`Omega(sqrt(N))` generic DLP lower bound already
used above. Any viable fast oracle must exploit
curve coordinates or other non-generic information.
This is a black-box-model barrier, not a lower
bound on coordinate-aware algorithms.
[pcc:unverified]

The **genus-one control** makes the distinction
plain. On an elliptic curve with `C=J` and uniform
sampled points, every nontrivial curve-character
coefficient is exactly zero. The bounded-digit
supply, known-scalar relation rank, and conditional
coefficient-oracle reduction above therefore hold
with `delta=0` as well. Hence the small-base supply
argument itself is not a higher-genus DLP method;
it repackages a generic dense knapsack. Any claimed
speedup must come from an implemented coordinate
method for the coefficient or confluent-jet search,
with all setup and empty calls charged.
[pcc:unverified]

The exact missing digit oracle has a short expression.
In the group algebra over `F_p`, write `e_Q` for the
group basis element of `Q`, and for each digit interval
`I_i subset {1,...,H}` put

`F_I=prod_(i=1)^B (sum_(a in I_i)e_(aQ_i))`.

The coefficient `[e_(T-U)]F_I` is the representation
count modulo `p` for the restricted digit box.
If a target-coefficient evaluator handles arbitrary
intervals and positive/empty calls in `p^o(1)`
total work per call, including setup, one full-box
query followed by at most `B*ceil(log_2 H)` binary
interval queries locates a witness whenever the
initial coefficient is nonzero. At each split, the
parent coefficient is the sum of its two child
coefficients, so one nonzero child exists; the final
singleton is checked directly in `J`. A unique
representation has coefficient one, ensuring that
fresh shifted trials succeed with constant probability
for every fixed target. The number of calls is
`O(B*log H)=O_g(log p)`, and each output is verified.
This is a conditional Las Vegas inversion reduction,
not a coefficient evaluator or a shared-base relation
rank proof. [pcc:unverified]

Each factor is a geometric series in `e_(Q_i)`, but
the tempting quotient
`e_(Q_i)*(1-e_(H*Q_i))/(1-e_(Q_i))` is not a
group-algebra evaluation algorithm: `1-e_(Q_i)`
is a zero divisor because `Q_i` has finite order.
Explicit coefficient arrays still have `N=p^(g+o(1))`
positions. A useful compact evaluator must exploit
curve coordinates while avoiding that full array.
[pcc:unverified]

An auxiliary-characteristic power trick also stops
short of evaluation. If the common digit alphabet
has prime size `ell` and coefficients are taken in
`F_ell`, then the exact polynomial identity

`sum_(a=0)^(ell-1)e_(aQ)=(e_Q-1)^(ell-1)`

follows from the binomial coefficients modulo `ell`.
Positive digits `1,...,ell` multiply this factor
by `e_Q`. Thus the target count is a coefficient of
a short product of powers of augmentation elements.
When `ell` does not divide `N=#J(F_p)`, however, the
augmentation ideal `I=ker(epsilon)` of `F_ell[J]`
is idempotent: with
`u=N^(-1)*sum_(x in J)e_x`, one has
`u^2=u`, `I=(1-u)*F_ell[J]`, and `I^k=I` for every
`k>=1`. Its dimension is still `N-1`. High powers
of `e_Q-1` therefore do not create a shrinking
augmentation filtration or a `p^o(1)` coefficient
space. If `ell` divides `N`, nilpotent components
may occur, but their target coefficient still needs
an explicit evaluator. This screens filtration-only
compression, not all auxiliary-characteristic
algorithms. [pcc:unverified]

The `ell|N` case has an explicit **direct-state
tradeoff**. Write the finite abelian group as
`J(F_p)=G_ell x G_prime_to_ell`, put
`L_ell=#G_ell`, `M_ell=#G_prime_to_ell`, and let
`h` be the largest cyclic `ell`-power factor of
`G_ell` (take `h=1` if it is trivial). The group
has at most `2g` cyclic factors, so

`N=M_ell*L_ell<=M_ell*h^(2g)`,
`max(M_ell,h)>=N^(1/(2g+1))
 =p^(g/(2g+1)+o(1))`.

Over an algebraic closure, direct Fourier
localization of the prime-to-`ell` factor has
`M_ell` character components. On a cyclic factor
of order `h=ell^e`, its group algebra is
`F_ell[t]/(t^h)` with `t=e_Q-1`, and the identity
coefficient is a local residue involving the
`t^(h-1)` coefficient; a direct truncated Taylor
array has `h` entries. Thus a method that
materializes all semisimple characters and the
needed local jets has at least
`p^(g/(2g+1)+o(1))` states in one of those two
directions, whatever auxiliary characteristic
is chosen. This does not lower-bound a compressed
target-specific circuit that avoids such arrays.
[pcc:unverified]

The bounded digits do not automatically supply a
standard balanced Wagner tree. Split the `B` digit
positions into `t=2^a` disjoint blocks. Across all
blocks there are only `M=H^B=Theta(N)` tuple
choices; balanced blocks each have at most
`N^(1/t+o(1))` choices. An ideal `t`-list Wagner
tree at group size `N` requires leaf lists of scale
`N^(1/(a+1))`. For `a>=2`, `t=2^a>a+1`, so
even the product of the required leaf supplies,
`N^(t/(a+1))`, exceeds the entire `Theta(N)`
digit representation budget. The `t=2` boundary
is ordinary `N^(1/2)` meet-in-the-middle. This
screens that standard filtering schedule only;
coordinate-aware filters or a different merge
invariant remain possible. [pcc:unverified]

Enlarging the digit box does restore **ideal Wagner leaf-list
cardinality**, but does not supply its filter. For a concrete
schedule put `L=log p`, choose a power of two `t=2^a=Theta(sqrt(L))`,
set `B=t^2`, and take `D` nearest to
`exp(g*L/(t*(a+1)))`. Partition the `B` independent curve-point
digits into `t` equal blocks. Each explicit leaf list has

`D^(B/t)=N^(1/(a+1)+o(1))=p^o(1)`

entries, so all leaf lists cost `p^o(1)` to construct. The full
digit box has `M=D^B=N^(t/(a+1)+o(1))` tuples and mean target
occupancy `mu=M/N->infinity`. The same character calculation as
above, now with digit bound `D`, gives
`E_(Q,T)[X]=mu` and `Var_(Q,T)(X)<=mu+o(mu^2)`: high-order
characters contribute only the diagonal up to `o(mu)`, while
the order-wise low-character sum is `o(1)` relative to `mu^2`.
Consequently `Pr_(Q,T)(X=0)<=1/mu+o(1)`, and the expected empty
fraction of a random base tends to zero. This is ample
representation supply, including at the desired leaf scale.
It is not a search procedure: independent buckets leave final
lists of size about `N^(1/(a+1))` in an ambient group of size `N`,
with expected final matches `N^(2/(a+1)-1)->0` under the
uniform-list model. A useful coordinate filter must retain a
nested additive constraint and charge every merge, carry state,
and empty-target call. The same supply calculation has a
genus-one generic-group control, so it does not use a
genus-`>=2` inversion advantage. [pcc:unverified]

A one-shot bounded-degree **rational digit locator**
also has a sharp limitation. Fix the sampled base and
suppose one target-dependent digit coordinate is a
nonconstant rational function `f:J --> P^1` of theta
degree at most `d=p^o(1)`, defined on the queried
targets. Let `A={1,...,H} subset F_p`, where
`H=p^o(1)<p`. The numerator of
`prod_(a in A)(f-a)` is a nonzero rational-function
numerator of degree `O_g(H*d)`. The point-degree
bound on the fixed-dimensional Jacobian, used again
in the rational-locator screen below, gives

`Pr_(T uniform J)(f(T) in A)=O_g(H*d/p)`

apart from poles. Thus a fixed rational formula
whose `B` output digits all lie in `A` on a
constant fraction of targets must have every digit
coordinate constant; that single fixed digit vector
represents only one target class. Even a menu of
`q=p^o(1)` such formulas covers at most
`O_g(q*B*H*d/p+q/N)=p^(-1+o(1))` of uniform
targets, assuming the same degree bound for each
chart. This excludes only one-shot rational formulas
and small fixed menus. Auxiliary-root branching,
field-value tests, high-degree formulas, and
adaptive coefficient extraction remain outside the
screen. [pcc:unverified]

The **target coefficient function itself** has a
branch-free degree floor on a good digit base.
For that fixed base let `X_T` be its integer
representation count, so `sum_(T in J) X_T=M`.
Since `M/N=1/2+o(1)`, at least
`(1/2-o(1))*N` targets are empty for **every**
base. On a good base as above, at least `N/8`
targets have `X_T=1`. Thus the modular target
coefficient `c(T)=X_T mod p` equals zero on a
constant fraction and one on another constant
fraction. [pcc:unverified]

Suppose a single rational function `f` of theta
degree `d` is defined on those targets and equals
`c(T)` there (or merely outputs zero on every
empty target and nonzero on every unique target).
It cannot be identically zero because of the
unique targets. The Jacobian point-degree bound
therefore gives at most `O_g(d*p^(g-1))` rational
zeros, while the empty set supplies
`Theta(p^g)` zeros. Consequently `d=Omega_g(p)`.
This rules out a **low-degree branch-free rational
formula** for the exact coefficient on a good base.
It does not lower-bound circuit work: a short
arithmetic circuit can have degree at least `p`,
and branching or target-specific preprocessing
can avoid a single rational formula.
[pcc:unverified]

The same argument gives a restricted **equality-tree
tradeoff**. Consider a deterministic algebraic
decision tree for `c(T)` on one good fixed base.
Suppose every branch tests equality to zero of a
rational function whose numerator and denominator
have theta degree at most `d_test`, every path has
at most `q` tests, and every leaf outputs a rational
function of degree at most `d_out`. On the path
that always takes the generic outcome of each
nonidentically-zero test, the union of test-zero
and pole loci contains at most
`O_g(q*d_test/p)` of `J(F_p)`. Identically zero
tests have a fixed outcome and can be skipped.
If `q*d_test=o(p)`, this one generic path contains
all but `o(1)` of both the empty and unique target
fractions. Its leaf output must therefore have
`Theta(N)` zeros while being nonzero on
`Theta(N)` other targets, forcing
`d_out=Omega_g(p)`. Hence any such exact tree has

`q*d_test+d_out=Omega_g(p)`.

This is an algebraic-degree budget, not an operation
lower bound. A short arithmetic circuit can create
degree `Omega(p)`, while bit comparisons, root
branching, and target-specific high-degree tests
are outside the stated model. [pcc:unverified]

The digit target condition has an exact **confluent
AG-code** form when the sampled points are distinct.
For a supplied digit vector `a`, put
`D_a=sum_i a_i P_i` and `d=sum_i a_i`, and let
`L_(T,d)=O_C(dP_0) tensor L_T`, where `L_T` is the
degree-zero line bundle representing the effective
target `T` after any known shift. For `d>=2g-1`,
Riemann--Roch gives

`r=h^0(C,L_(T,d))=d-g+1`.

Evaluate sections into the length-`d` jet space
`oplus_i L_(T,d)|_(a_i P_i)`, obtaining a `d x r`
matrix `E_a`. Its kernel is
`H^0(C,L_(T,d)(-D_a))`. This line bundle has degree
zero, so its space of sections is one-dimensional
exactly when `L_(T,d)~=O_C(D_a)`, and zero otherwise.
Consequently

`rank(E_a)=r-1 iff sum_i a_i[P_i-P_0]=T`,
`rank(E_a)=r otherwise`.

Every supplied-vector matrix has `d,r<=BH=p^o(1)`;
the representation search still ranges over
`H^B=Theta(N)=p^(g+o(1))` vectors. The matrix also
changes its line bundle as `d` varies. This is a
precise jet-rank oracle interface, not a way to
find the exceptional vector or certify emptiness
in `p^o(1)` total work. [pcc:unverified]

The ordinary rank of a **partial** jet choice has
no early witness signal. Keep `d` and `L_(T,d)`
fixed and let `E` be any effective prefix divisor
on the sampled points of degree `s<=d-2g+1`.
The residual bundle `L_(T,d)(-E)` has degree at
least `2g-1`, so Riemann--Roch gives

`h^0(L_(T,d)(-E))=d-s-g+1`,
`rank(jet_E)=h^0(L_(T,d))-h^0(L_(T,d)(-E))=s`.

Thus **every** such partial jet matrix has full
row rank, regardless of its digit prefix or target.
Ordinary rank can first vary only when at most
`2g-2` jet conditions remain to reach total degree
`d`. A rank-only greedy walk gets no signal through
the long prefix; entries, higher invariants, or an
aggregate search might still help. [pcc:unverified]

A **logarithmic-differential locator** has a precise
prime-to-`p` blindness. Let `D_T` be a rational
degree-zero divisor representing the target class,
and for any candidate digit vector put
`E=D_a-dP_0-D_T`. If `E` is principal, a rational
function with divisor `E` has logarithmic
differential `df/f` with residues equal to the
coefficients of `E` modulo `p` at its support.
It is tempting to search the small space of
third-kind differentials with those poles and use
the Cartier-fixed condition for logarithmic forms.
[pcc:unverified]

But suppose `p` does not divide `N=#J(F_p)`.
For **every** degree-zero rational divisor `E`,
including nonprincipal ones, `N[E]=0` in `J(F_p)`.
Hence `N*E=div(f)` for some rational function
`f/F_p`. Choose integer `k` with `k*N=1 mod p`.
Then `div(f^k)=k*N*E`, and

`res_P(dlog(f^k))=k*N*ord_P(E)=ord_P(E) mod p`

at every point. Thus every candidate digit vector
has a logarithmic differential with exactly the
same prescribed residue pattern as a genuine
principal relation. Existence of such a differential,
or Cartier fixedness plus those residues alone,
cannot decide the target relation when `p` is
coprime to `N`. More generally the test loses the
prime-to-`p` part of a divisor class. Bounding the
actual divisor of `f` to the small candidate `E`
would restore the missing information, but that is
the original inversion constraint. This is a
restricted screen of residue-only methods, not a
lower bound on all differential algorithms.
[pcc:unverified]

Five bounded-digit inversion leads now have concrete
acceptance tests:

1. **Fixed-degree multi-jet locator.** Partition digit
   vectors by `d=sum_i a_i`, with only `O(BH)=p^o(1)`
   possible degrees. For each `d`, search for a section
   of the target-conditioned degree-`d` line bundle
   whose zero orders at the sampled points lie in
   `{1,...,H}` and sum to `d`. A useful solver must
   handle empty degree classes and all degrees in
   `poly(B,H)*2^O(B)` total work, including setup.
2. **Multiplicity-factor norm.** On a hyperelliptic
   chart, encode the selected divisor by
   `U(x)=prod_i(x-x_i)^(a_i)` and test whether the
   target norm can reveal `U` without enumerating
   `H^B=p^(g+o(1))` digit vectors. The repeated-root
   Hasse conditions and the signs of the points must
   both be retained.
3. **Digit-transfer circuit.** Process one sampled
   point at a time, merging digit states that give
   the same target-conditioned algebraic residue.
   Establish a `poly(B,H)*2^O(B)` bound on every
   intermediate state space, including empty inputs;
   exact group-label DP has `p^(g+o(1))` states.
4. **Unshifted fixed-target pairs.** The known random
   shift already gives fixed-target supply. Extend the
   two-character collision calculation to each
   prescribed target without that shift, separating
   diagonal pairs `a=b` from other short character
   relations. This would remove the extra sampled
   point columns and test how uniform digit sums
   really are at the second-moment level.
5. **Relation-rank audit.** If digit witnesses can be
   extracted, test whether their coefficient rows
   have rank `B+C` with known-scalar right sides,
   or rank `B+C-1` plus a scale anchor for
   homogeneous relations, in `p^o(1)` work.
   Even full rank of both separate coordinate
   projections leaves the combined row rank and
   the large-prime-factor assumption open.
   [pcc:unverified]

These are proposed routes, not faster algorithms.
Direct meet-in-the-middle over `H^B` digits costs
`p^(g/2+o(1))` storage or work and is the baseline
that a coordinate-aware locator must beat.
[pcc:unverified]

There is a separate **fresh-section relation screen**, now with a
uniform split count rather than a split-acceptance hypothesis.
Let `M=#C(F_p)=p+O_g(sqrt(p))` and take the square-log schedule
`m=(g+o(1))*log(p)/loglog(p)`, so `m=o(sqrt(p))`. For any
nontrivial character `chi` of `J(F_p)`, the curve-character bound
above gives `|S_chi|=|sum_(P in C(F_p)) chi([P-P_0])|
 <= C_g*sqrt(p)`. Set

`F_chi(z)=prod_(P in C(F_p)) (1+z*chi([P-P_0]))`.

For `|z|=rho<=1/2`, expanding `log(1+z*chi(P))` after its
linear term gives
`log|F_chi(z)|<=rho*|S_chi|+O(M*rho^2)`.
Choose `rho=sqrt(m/M)`. Cauchy's coefficient bound and
`binom(M,m)>=(M/m)^m` yield

`|[z^m]F_chi(z)|/binom(M,m)
 <= exp(O_g(m+sqrt(m)))*(m/M)^(m/2)`.

The right side times `N=#J(F_p)=p^(g+o(1))` tends to zero.
Character orthogonality therefore shows, **uniformly in every
degree-`m` target class** `T`, that the number `D_m(T)` of
distinct rational `m`-point zero divisors in that class is

`D_m(T)=(1+o(1))*binom(M,m)/N`.

Every such divisor determines exactly one projective section of
its target-conditioned line bundle. Riemann--Roch gives
`h^0(L_T)=m-g+1`, while
`binom(M,m)=(1+o(1))*p^m/m!`. Hence a uniform projective
section has a completely split, reduced rational zero divisor
with probability

`q_T=(1+o(1))/m!=p^(-g+o(1))`, uniformly in `T`.

More generally, within the uniform-count range above and assuming
`p^o(1)` work per uniform-section draw, fresh split rejection takes
`p^o(1)` expected work exactly when
`log(m!)=o(log p)`, equivalently `m*log m=o(log p)` as `m` grows.
The square-log schedule has `log(m!)=(g+o(1))*log p`;
the alternate schedule `m~g*(log p)^(2/3)` has
`log(m!)=O((log p)^(2/3)*loglog p)=o(log p)`.
The class-uniform bound also covers adaptive **target masking**:
if each of `Q` attempts chooses its target class from the previous
transcript and then draws a fresh uniform projective section,
its conditional split probability is at most `(1+o(1))/m!`.
The probability of any split is at most `Q*(1+o(1))/m!`, hence
`p^(-g+o(1))` for `Q=p^o(1)` in the square-log schedule.
This statement requires a fresh uniform draw at each attempt.
[pcc:unverified]

There is a corresponding **density requirement** for any biased
section selector. Let `V_T` be the set of projective sections and
let `mu_T` be a distribution on it with
`max_(s in V_T) mu_T(s)<=A/|V_T|`. Summing over the split
sections gives `Pr_(mu_T)(split)<=A*q_T`. This remains valid
conditional on an adaptive transcript if the same density cap
holds for that conditional draw. For `Q=p^o(1)` attempts to have
constant split probability in the square-log schedule, some
conditional draw must therefore have `A>=p^(g-o(1))`.
Equivalently, its maximum-point mass must exceed that of the
uniform distribution by `g*log p-o(log p)` nats of min-entropy
deficit. The bound says how concentrated a successful selector
must be; it does not rule out an explicit target-aware sampler.
[pcc:unverified]

Direct rejection sampling of fresh split sections thus already
costs `p^(g-o(1))` trials in this schedule; it cannot be a
`p^o(1)` replacement for target-conditioned long-sum inversion.
The alternate low-degree circuit schedule analyzed below has
`m~g*(log p)^(2/3)`, for which the same coefficient argument
gives `q_T=(1+o(1))/m!=p^-o(1)`. Fresh split divisors **are**
cheap to sample there. The accepted-divisor overlap calculation
below applies in both schedules and is the remaining relation
obstruction for that alternate route.
[pcc:unverified]

The accepted divisors also retain a **private-point** obstruction.
For any fixed rational `P`, apply the same uniform count to
`(m-1)`-subsets of `C(F_p)\{P}` in the shifted class. Its
character sum changes by at most one, so

`Pr(P in a uniform accepted divisor of class T)
 = (1+o(1))*binom(M-1,m-1)/binom(M,m)
 = (1+o(1))*m/M`, uniformly in `P,T`.

Two independently accepted divisors, even for different target
classes, share a point with probability at most
`(1+o(1))*m^2/M=p^(-1+o(1))`. Among `R=p^o(1)`
independently accepted divisors, all point labels are therefore
disjoint with probability `1-o(1)`. Their relation rows have
private point variables, so no linear combination of those rows
alone eliminates to an equation among target logarithms. This
does not constrain methods that force point reuse, provide known
point logs, or eliminate fresh points symbolically. [pcc:unverified]

The uniform split-count argument also screens an **adaptive
forced-reuse relation graph** when the *unforced* residual degree
stays at least `2g+1`. The Cauchy bound above is uniform for
every residual degree `h` in `2g+2<=h<=m=o(sqrt(p))`: its
relative character error is at most
`N*exp(O_g(h+sqrt(h)))*(h/M)^(h/2)=o(1)` uniformly in
this interval. Hence, for every residual line bundle of such a
degree and every rational `P`, a uniformly selected completely
split residual divisor contains `P` with probability
`(1+o(1))*h/M`, uniformly in its class. At the boundary
`h=2g+1`, the same coefficient bound still makes the total
split count uniform: its relative error is `O_g(p^(-1/2))`.
Every degree-`h` line bundle is basepoint free, so a uniform
projective section vanishes at any specified `P` with probability
`(p^(h-g)-1)/(p^(h-g+1)-1)=O_g(1/p)`. Since its split
acceptance is `(1+o(1))/h!`, and `h=2g+1` is fixed, an accepted
split divisor contains `P` with probability `O_g(1/p)`.
This weaker boundary estimate suffices for the collision screen.
[pcc:unverified]

An **average-class Fourier bound** reaches below the pointwise
threshold. Fix a residual degree `h>g` independent of `p`,
let `C_h=binom(M,h)`, and let `D_h(T)` count distinct rational
`h`-point divisors in class `T`. For the probability law
`nu_h(T)=D_h(T)/C_h`, the coefficient estimate above gives
each nontrivial Fourier coefficient

`|hat(nu_h)(chi)|=O_(g,h)(p^(-h/2))`.

Parseval, with the uniform target average over `N` classes,
therefore gives

`E_T[|N*nu_h(T)-1|^2]
 = sum_(chi nontrivial) |hat(nu_h)(chi)|^2
 = O_(g,h)(p^(g-h))`.

By Chebyshev, at most
`O_(g,h)(epsilon^(-2)*p^(2g-h))` classes have
relative split-count error above `epsilon`. In particular
for `h=2g` there are only `O_g(epsilon^(-2))` such classes,
and for `h=2g-1` at most `O_g(p*epsilon^(-2))`.
This identifies an exceptional-set size, not its classes.
[pcc:unverified]

The same estimate applies to degree-`h-1` divisors on
`C(F_p)\{P}`: removing one point changes each curve-character
sum by at most one. If `g+2<=h<=2g` and an old-label set
`O` of `U=p^o(1)` points is fixed independently of a
uniform residual class `T`, apply Chebyshev to `D_h(T)` and
to every shifted excluded-point count
`D_(h-1)^(C\{P})(T-[P])`, `P in O`. Choosing
`epsilon=p^(-delta)` with
`0<delta<(h-g-1)/2` gives an exceptional fraction at most

`O_(g,h)(epsilon^(-2)*p^(g-h)
 + U*epsilon^(-2)*p^(g-h+1))=o(1)`.

If `h<=2g-2`, also remove the special line bundles with
`h^0(K_C tensor L^(-1))>0`. They form at most
`O_g(p^(2g-2-h))` classes, since their Serre-dual bundles
lie in `W_(2g-2-h)`; their density is `o(1)`. For
`h>=2g-1` there are none. Outside these exceptional sets,
`h^0(L)=h-g+1`, so a uniform projective section splits with
probability `(1+o(1))/h!`, and a uniform accepted split
divisor contains each `P in O` with probability
`(1+o(1))*h/M`. For genus two this covers residual degree
four; for every fixed genus it covers degrees `g+2` through
`2g`. It does not cover residual classes or old-label sets
chosen from the target or an adaptive transcript, nor the
degree-`g+1` point marginals. [pcc:unverified]

The hyperelliptic degree-`2g` class `gH`, where `H` is the
degree-two pencil of `C -> P^1`, is an **explicit exceptional
class** in the preceding variance bound. Work in odd
characteristic and let `S` be the number of unramified rational
base fibers with two rational curve points. If `b=O_g(1)` is
the number of rational branch fibers, then
`M=2S+b=p+1+O_g(sqrt(p))`, so
`S=(p+1)/2+O_g(sqrt(p))`. The pullback of
`H^0(P^1,O(g))` fills `H^0(C,gH)`: both spaces have dimension
`g+1` by Riemann--Roch. A projective section has a reduced,
completely rational zero divisor exactly when its base
divisor selects `g` distinct fibers among those `S`. Hence

`D_(2g)(gH)=binom(S,g)=p^g/(2^g*g!)*(1+O_g(p^(-1/2)))`,

while the uniform-class mean is
`binom(M,2g)/N=p^g/(2g)!*(1+O_g(p^(-1/2)))`.
The exceptional class has a constant relative excess
`(2g)!/(2^g*g!)=(2g-1)!!`; a uniform projective section
of `gH` splits with probability
`1/(2^g*g!)+O_g(p^(-1/2))`, instead of `1/(2g)!`.
For `g=2` the count is `p^2/8+O(p^(3/2))`, three times
the uniform-class leading term `p^2/24`. [pcc:unverified]

This excess does not itself target old points. Conditional on
acceptance, the `g` split fibers form a uniform `g`-subset
of the `S` fibers. A fixed unramified rational point occurs
with probability `g/S=(1+O_g(p^(-1/2)))*2g/M`; a rational
ramification point occurs with probability zero because its
fiber is nonreduced. Any `U=p^o(1)` old-label set therefore
meets the accepted divisor with probability `O_g(U/p)`.
This computes one exceptional class exactly, while the
identity and marginals of other possible degree-`2g`
exceptions remain open. [pcc:unverified]

At degree `2g-1`, the canonical basepoint classes `K_C(P)`
give a full-size explicit family of exceptions. Since
`K_C=(g-1)H`, every section of `K_C(P)` consists of `P`
plus `g-1` base fibers. Let `delta_P=1` if the rational
fiber through `P` is unramified and split, and `0` if `P`
is ramified. A reduced, rational zero divisor cannot select
the fiber containing `P`, so

`D_(2g-1)(K_C(P))=binom(S-delta_P,g-1)
 = p^(g-1)/(2^(g-1)*(g-1)!)*(1+O_g(p^(-1/2)))`.

The uniform-class mean is
`binom(M,2g-1)/N=p^(g-1)/(2g-1)!*(1+O_g(p^(-1/2)))`.
The ratio again tends to `(2g-1)!!`, and all accepted
divisors contain `P`. The `M=Theta(p)` distinct classes
`K_C(P)` therefore show that the `O_g(p)`
constant-error exceptional-set bound at `h=2g-1` is sharp
in order. They also show why a typical-class point-marginal
estimate cannot be used for adaptively selected residual
classes. [pcc:unverified]

There is a sharper **adaptive screen outside the lower-tail
classes** at `h in {2g-1,2g}`. Define

`E_h={T : D_h(T)<binom(M,h)/(2N)}`.

The Parseval bound with `epsilon=1/2` gives
`#E_h=O_g(p^(2g-h))`: at most `O_g(1)` classes for
`h=2g` and `O_g(p)` for `h=2g-1`. Every degree-`2g`
line bundle is basepoint free. At degree `2g-1`, the only
basepoint classes are the `M` classes `K_C(P)` classified
below. For a class outside `E_h` and, when `h=2g-1`,
outside that basepoint locus, Riemann--Roch gives
`d=h^0(L)=h-g+1`. A uniform projective section vanishes
at any specified rational `P` with probability

`(p^(d-1)-1)/(p^d-1)=(1+o(1))/p`,

while its split acceptance is at least
`(1+o(1))/(2*h!)`. Conditioning on acceptance thus gives

`Pr(P in split divisor)<= (2*h!+o(1))/p`

**for every** rational `P`, even if the class and old-label
set were chosen adaptively. Consequently, an adaptive sequence
of `R=p^o(1)` uniform split residual calls with degrees in
`{2g-1,2g}` and classes outside these excluded sets has
unforced old-point collision probability `p^(-1+o(1))`;
the triangular fresh-pivot rank argument below applies.
The explicit rich class `gH` lies outside `E_(2g)` and also
has the computed point marginal above. Under an ideal
accepted-split oracle, this reduces an exceptional-class
reuse route at these degrees to the small
lower-tail sets or, at `2g-1`, the canonical basepoint locus.
Membership testing in `E_h` is not supplied here.
[pcc:unverified]

Charging **raw section draws** removes even the lower-tail
exception from this particular sampling route. Let `L` be
any residual line bundle of degree `h>=1` with
`d=h^0(L)>=1`, and let `O`
be a set of `U` old rational points not forced into it.
Assume none of these points is a basepoint of `L`.
In particular this holds for every degree-`h>=2g`
bundle and every degree-`2g-1` bundle outside `K_C(P)`.
A fresh uniform projective section obeys

`Pr(section vanishes at some P in O)
 <= U*(p^(d-1)-1)/(p^d-1) < U/p`.

The event that this section both splits and meets `O` is a
subset of that event. This inequality needs no split-count
lower bound and holds for every residual class, including
`E_h`. Suppose an adaptive procedure makes at most
`Q=p^o(1)` such **raw** draws, each time choosing its
target class, forced anchors, and unforced old-label set
from the previous transcript, with every old-label set of
size at most `U=p^o(1)`. A conditional union bound gives

`Pr(any split-and-unforced-old-point hit)
 <= Q*U/p=p^(-1+o(1))`.

For a procedure that begins with `U_0` labels and acquires at
most `m` new rational zeros per draw, one may take
`U<=U_0+Q*m`.

Thus rejection sampling raw uniform sections cannot use a
rare-split lower-tail class to close a relation cycle in
`p^o(1)` total draws. If the conditional raw-section law has
pointwise density at most `A` times uniform, the right side
increases by at most `A`; constant hit probability requires
`A=p^(1-o(1))` for the stated resource bounds. The result
does not cover a nonuniform selector with that much bias,
residual bundles having an old label as a basepoint, or
methods using non-split sections symbolically. At degree
`2g-1`, the basepoint exception is precisely `K_C(P)`
with `P` old, whose anchor-selection condition is the
shorter-sum inversion below. [pcc:unverified]

The remaining **old-basepoint exception** is rare for
target-blind anchors throughout `g<=h<=2g-1`. For a
degree-`h` residual bundle `L`, Riemann--Roch gives

`h^0(L)=h-g+1+h^0(K_C tensor L^(-1))`,
`h^0(L(-P))=h-g+h^0(K_C tensor L^(-1)(P))`.

If an old rational point `P` is a basepoint, these dimensions
are equal, so `K_C tensor L^(-1)(P)` has a nonzero section.
Its degree is `d=2g-1-h`, between `0` and `g-1` in this
range. For a uniform residual class independent of `P`,
the map `L -> K_C tensor L^(-1)(P)` is a bijection of
Picard torsors. The basepoint probability is therefore at
most

`#W_d(F_p)/N <= O_g(p^d/N)
 = O_g(p^(g-1-h)) <= O_g(1/p)`.

The first inequality counts effective degree-`d` divisor
classes by the `O_g(p^d)` rational points of `Sym^d(C)`.
For `Q,U=p^o(1)` precommitted target-blind anchors and old
labels, a union bound makes the chance of **any** old-label
basepoint `p^(-1+o(1))`, even if the residual degrees vary
over `g<=h<=2g-1`. At `h=2g-1` the condition reduces
exactly to `L ~= K_C(P)` as below. Target-conditioned
anchor selection and old labels correlated with the target
remain outside this screen. [pcc:unverified]

Suppose a procedure keeps an initial set of `U_0=p^o(1)` known
point labels and makes `R=p^o(1)` relation calls. At each call
it may choose the target class, old points to force, and residual
degree `h_t in [2g+1,m]` from the entire previous transcript;
then it samples a **fresh uniform split section** of that
residual line bundle. Conditional on the transcript, the chance
that its residual divisor meets any earlier point label is at
most `O_g((U_0+R*m)*m/M)` (using the boundary estimate when
`h_t=2g+1`). A union bound over all calls
gives total collision probability
`O((U_0+R*m)*R*m/M)=p^(-1+o(1))`. With high probability
each relation introduces a point absent from every earlier row.
Choose one such point per row in time order. The resulting
row--point submatrix is triangular with nonzero diagonal, even
if later rows deliberately force earlier fresh points. Hence
the point-column matrix has full row rank and these rows alone
cannot eliminate all unknown point logs. Adaptively
choosing the *forced* old points is insufficient in this
uniform-residual model. The bound does not cover a nonuniform
section selector that targets old residual points, residual
degrees `g<=h<=2g-2`, the excluded classes at
`h in {2g-1,2g}`, or nonlinear elimination. [pcc:unverified]

The **closed-row rank budget** makes the needed collision
pattern precise without any sampling assumption. Order `R`
relation rows by creation time and let `c` of them introduce
no new *unknown* point column. From every other row choose
one point column absent from all earlier rows and having a
nonzero coefficient. On those `R-c` rows and selected columns,
the point-coefficient matrix is triangular with nonzero
diagonal. Its rank is at least `R-c`; hence the space of row
combinations that eliminate every unknown point log has
dimension at most `c`. In particular, if `c=0`, no linear
combination of these relations yields a target-only equation.
The statement is over the prime-order subgroup coefficient
field and treats any point with a known log as already
eliminated. It concerns elimination using **these rows alone**
with formal point-label columns. Known principal-divisor
identities between different points, such as a hyperelliptic
conjugate pair, must be added as further rows or built into
the column representation; they can change the rank budget.
It does not constrain nonlinear identities either.
[pcc:unverified]

The finite kernel argument can be phrased without calculating a
matrix rank. Mark the `c` rows without fresh pivots as closed.
If two all-point-zero row combinations agree on the closed-row
weights, subtract them. In the difference, every closed-row
weight is zero; induction from newest row to oldest uses each
fresh pivot to force that row's weight to zero. Thus the
projection from the point-column kernel to its `c` closed-row
coordinates is injective. Over a field, ordinary linear algebra
then gives kernel dimension at most `c`. The new Lean
`CryptoLean.FreshPivot.Generic.zero_combination_determined_by_closed_weights`
checks this finite injectivity under explicit no-zero-divisor
and zero-operation laws. It does not construct the geometric
point-column matrix or instantiate the actual subgroup field.
[pcc:unverified]

One possible escape is that hyperelliptic conjugate points are not
independent columns: with a rational Weierstrass origin `O`, the
principal fiber identity gives `[iota(P)-O]=-[P-O]` in the Jacobian.
This suggests an **orbit-aware fresh-pivot test** before applying the
rank budget. Replace the two columns of each unramified involution
orbit by one oriented column, with coefficient equal to the
difference of the two original coefficients. If a row contains just
one point from an orbit unused by older rows, that column is a
nonzero pivot over every odd prime-order subgroup field. The finite
fresh-pivot implication is the same as for ordinary point labels;
the Lean lemma below checks its integer arithmetic version.

Those marginal bounds can be derived for **uniform accepted split
sampling** at residual degrees `2g+1<=h<=m`, uniformly in the
residual class. The character/Cauchy count above gives
`D_h(T)=(1+o(1))*binom(M,h)/N` for every class. For a fixed
point `P` and `h>=2g+2`, the same estimate on the curve with
`P` removed gives
`Pr(P in D | split)=(1+o(1))*h/M`. For distinct fixed
`P,Q` and `h>=2g+3`, remove both points and apply it to the
degree-`h-2` residual class to get
`Pr(P,Q in D | split)=(1+o(1))*h*(h-1)/(M*(M-1))`.
The estimates are uniform through `m=p^o(1)` because the
nontrivial-character error is already `o(1)` at degree
`2g+1` and decreases as the degree grows in this range.

At the two omitted fixed boundary degrees, count projective
sections instead. Riemann--Roch makes `L(-P)` nonspecial
for `h=2g+1`, with `h^0(L(-P))=h-g`, so at most
`O_g(p^(h-g-1))` split sections can contain `P`.
For `h=2g+1` or `2g+2`, `L(-P-Q)` is nonspecial with
`h^0(L(-P-Q))=h-g-1`, so at most
`O_g(p^(h-g-2))` split sections contain both points.
Since `D_h(T)=Theta_g(p^(h-g))` at these fixed degrees,
the conditional probabilities are `O_g(1/p)` and
`O_g(1/p^2)`, respectively. Thus throughout the range,
uniformly after adaptive choice of the class,

`Pr(P in D | split)=O_g(h/M)`, and
`Pr(P,Q in D | split)=O_g(h^2/M^2)`.

For a hyperelliptic involution, union over at most `M/2`
unramified rational conjugate pairs gives probability
`O_g(h^2/M)` of any internal pair in a fresh row. An old
set of `U` rational labels occupies at most `2U` points
after orbit closure, so the old-orbit hit probability is
`O_g(h*U/M)`. The `O_g(1)` ramification points obey the
same one-point bound. Across `R` adaptive uniform accepted
split calls, each with residual degree at most `m`, and
`U_0` initial labels, the chance of any of these events is
`O_g((U_0+R*m)*R*m/M)=p^(-1+o(1))` when
`U_0,R,m=p^o(1)`. Outside this event every residual row
has a fresh noncancelled orbit pivot, so hyperelliptic
conjugate-pair identities alone do not close these rows.
This does not cover residual degrees below `2g+1`, a
nonuniform accepted-section selector, or additional
principal-divisor identities. [pcc:unverified]

**Forcing whole hyperelliptic fibers** gives a distinct exact
screen. Let `H` be the degree-two fiber class and choose `k`
distinct rational split fibers `F_1,...,F_k`, each consisting
of a conjugate pair. Every `F_i` is linearly equivalent to
`H`. If `L_T` has degree `2k+h`, sections of `L_T` vanishing
on these fibers correspond, after dividing by their defining
factors, to sections of `L_T(-kH)`. The residual bundle and
its class depend on `k`, not on **which** split fibers were
forced. With a rational Weierstrass origin `O`, `H~2O`, so
the forced pairs contribute zero to the Jacobian relation
and the residual degree-`h` divisor represents the original
target class. Choosing many different complete fibers does
not search different residual target classes.

At `h=g`, for a uniform target class independent of a fixed
old point set of size `U`, the chance that *any* residual
divisor is reduced, rational, and supported entirely on that
set is at most `binom(U,g)/N=p^(-g+o(1))` for
`U=p^o(1)`. Each such divisor determines just one class;
the bound does not need a uniqueness assumption. Generic
degree-`g` classes in fact have a single projective section,
so changing the forced complete fibers cannot change their
residual divisor either. This screens complete-fiber choices
alone as a target-aware old-support locator. It leaves open
non-pair anchors, residual section selection at `h>g`, and
nonlinear uses of the forced fibers. [pcc:unverified]

For **raw uniform-section sampling**, a closed row is rare
uniformly in the residual class whenever `h>=g+1`. Let its
degree-`h` residual divisor have to be reduced, split, and
supported on an old set `O` of size `U<p`. Each such divisor
determines at most one projective section, so there are at
most `binom(U,h)` successful sections. Riemann--Roch gives
`h^0(L)>=h-g+1`, hence at least `p^(h-g)` projective
sections. Therefore, for every residual class,

`Pr(raw draw gives a closed row)
 <= binom(U,h)/p^(h-g)
 <= p^g*(U/p)^h
 <= U^(g+1)/p`, for `h>=g+1` and `U<p`.

Allowing multiplicities among old rational points replaces
`binom(U,h)` by `binom(U+h-1,h)`. If `h<=m=p^o(1)` and
`U+m<p`, the same argument gives

`Pr(raw draw has all zeros in the old set)
 <= binom(U+h-1,h)/p^(h-g)
 <= p^g*((U+m)/p)^h
 <= (U+m)^(g+1)/p=p^(-1+o(1))`.

Both final inequalities use that `U+m<p`. If `U,Q=p^o(1)`,
even `Q` adaptive raw draws, with their residual classes,
degrees, forced anchors and old sets chosen from the
transcript, produce a closed row with probability at most
`Q*U^(g+1)/p=p^(-1+o(1))` in the reduced case, or
`Q*(U+m)^(g+1)/p=p^(-1+o(1))` with multiplicities.
These bounds allow old-point basepoints, rare split acceptance
and partial collisions. They charge all raw draws and require
no character estimate.
Combined with the rank budget, it excludes a target-only
linear equation from these sampled rows alone when every
residual degree is at least `g+1`. Residual degree `h=g` is the first
unscreened boundary: its projective section space may be a
single line, and locating a class whose unique divisor lies
in the old set is the remaining target-conditioned inversion
problem. For a uniform residual class independent of a fixed
old set, even this boundary is covered by at most
`binom(U+g-1,g)` old-supported divisor classes, a fraction
`p^(-g+o(1))` of `N` when `U=p^o(1)`; the unscreened choice
is target-conditioned. Degrees below `g` are subject to the
separate effectivity cost for target-blind anchors above.
[pcc:unverified]

The same conclusion holds for a **bounded-density adaptive
selector**. Conditional on its transcript, suppose the law
`mu_t` of the next completely split residual divisor has
pointwise density at most `A_t` times the uniform law on split
divisors of its residual class, with `2g+1<=h_t<=m` or
an admissible class at `h_t in {2g-1,2g}` as above. The
per-call old-point hit bound above increases by at most `A_t`.
Assume a deterministic cap `A_t<=A` for every transcript.
Then the probability of any unforced collision
is at most

`O_g(A*(U_0+R*m)*R*m/M)`.

If `U_0,R,m,A=p^o(1)`, this remains `p^(-1+o(1))`, and the
triangular full-rank argument still applies. Conversely, for
`U_0,R,m=p^o(1)`, a constant chance of even one unforced
old-point collision in this model requires

`A=Omega_g(M/((U_0+R*m)*R*m))=p^(1-o(1))`.

This is a min-entropy requirement on the *accepted split-divisor*
law. It is distinct from the `p^(g-o(1))` bias needed to make
square-log sections split in the first place. The bound covers
no selector whose conditional density can be larger, and says
nothing about nonlinear elimination. [pcc:unverified]

For clarity, **one forced reuse is easy** in the alternate
`m~g*(log p)^(2/3)` schedule. Given an old rational point `P`,
draw uniform sections of `L_T(-P)` until their degree-`m-1`
residual divisor splits. The uniform count above makes the
acceptance `(1+o(1))/(m-1)!=p^-o(1)`, so this relation can be
generated in `p^o(1)` expected work. It contains `P`, but its
residual points are fresh relative to `p^o(1)` old labels with
probability `1-p^(-1+o(1))`. A sequence of these relations
still has the triangular fresh-pivot matrix. Forced sharing
therefore does not by itself close a relation cycle.
[pcc:unverified]

There is a **Riemann--Roch threshold for a forced-reuse descent**.
Let `L_T` be any target-conditioned line bundle of degree `d`,
choose `k` sampled factor-base points `A`, and ask for a nonzero
section vanishing at them. Its residual bundle `L_T(-A)` has
degree `h=d-k`. Riemann--Roch guarantees
`h^0(L_T(-A))>=h-g+1`, so a section is automatic when
`h>=g`; the resulting divisor still has at least `g`
unforced zeros. To leave fewer than `g` unknown points, set
`0<=h<g`. For a uniform target class independent of a
target-blind choice of `A`, the residual class is uniform in
`Pic^h(C)(F_p)`, and it is effective with probability exactly
`#W_h(F_p)/#J(F_p)=p^(h-g+o(1))`. Even `Q=p^o(1)`
target-blind anchor choices therefore succeed with probability
at most `p^(h-g+o(1))`. In particular a one-new-point
relation (`h=1`) retains a positive `p^(g-1-o(1))` trial
cost for `g>=2`. This sharpens the fresh-pivot rank screen for
descent that forces old points by linear conditions. It does
not rule out selecting anchors from the target, exploiting
special curve families, or eliminating the residual points
symbolically. [pcc:unverified]

The first lower residual degree also has an exact **canonical
basepoint classification**. Let `L` have degree `2g-1` and let
`P` be a rational point. Riemann--Roch gives
`h^0(L)=g`, while

`h^0(L(-P))=g-1+h^0(K_C tensor L^(-1)(P))`.

The final bundle has degree zero and has a nonzero section
exactly when it is trivial. Thus `P` is a basepoint of `L`
if and only if `L ~= K_C(P)`. In that case the natural map
`H^0(K_C)->H^0(K_C(P))` is an isomorphism, so every residual
section contains `P`. The map `P -> K_C(P)` is injective for
`g>=1`; hence the rational basepoint locus in `Pic^(2g-1)`
has exactly `M=#C(F_p)=p^(1+o(1))` classes among
`N=#J(F_p)=p^(g+o(1))`. [pcc:unverified]

For any target-blind anchor divisor `A` of degree
`m-(2g-1)`, a uniform independent target makes `L_T(-A)`
uniform in `Pic^(2g-1)`. Its chance of having *some* rational
basepoint is `M/N=p^(1-g+o(1))`. If the useful basepoint
must lie in an old-label set `O` of size `U=p^o(1)` fixed
independently of the target and disjoint from `A`,
the chance is exactly `U/N=p^(-g+o(1))`. Even `Q=p^o(1)`
precommitted target-blind choices have negligible chance by a
union bound.
For genus two these two probabilities have orders `p^-1`
and `U/p^2`, respectively. On an expanded old-point reservoir,
a target-conditioned anchor selector remains open: forcing
`L_T(-A) ~= K_C(P)` asks for
an `m-2g+1`-point subset sum in the target class shifted by
`K_C(P)`, which is a near-full-length inversion problem.
This classifies deterministic basepoint reuse at this degree;
it does not bound accidental split-divisor overlap in
non-basepoint bundles. [pcc:unverified]

The canonical-basepoint condition itself is exactly a
**shorter mixed-base long-sum inversion**. For an anchor `A`
of size `m-2g+1` and an old point `P`,

`L_T(-A) ~= K_C(P)
 iff L_T tensor K_C^(-1) ~= O(A+P)`.

Thus an oracle returning `(A,P)` for this condition has already
expressed the shifted target as a sum of `m-2g+2` old point
classes. Conversely, such a mixed-base representation gives
the canonical residual class. Choosing a section of `K_C(P)`
afterward changes its canonical zero divisor but not its
Jacobian class, so that step adds no new relation among point
logarithms. This equivalence holds in every genus; it leaves
open a fast inverter for the shifted shorter sum.
[pcc:unverified]

There is a stronger **fixed-base coverage screen** for this
canonical route in the square-log schedule. Write
`L_0=log p`, `B=ceil(L_0^2)`, let `m` be the least integer
with `binom(B,m)>=p^g`, and set `s=2g-1`. On any fixed base
of at most `B` rational points, a target class with a
canonical-basepoint relation using an anchor of `m-s` base
points and an additional base point `P` must equal the class
of `A+K_C+P`. Thus the number of covered target classes is
at most `B*binom(B,m-s)`, irrespective of the search method.
Minimality of `m` gives

`binom(B,m)/N < (1+o(1))*B/m`,

and for fixed `s`,

`binom(B,m-s)/binom(B,m)
 = (m)_s/((B-m+1)*...*(B-m+s))
 = O_g((m/B)^s)`.

The covered fraction is therefore at most

`O_g(m^(s-1)/B^(s-2))
 = O_g(L_0^(4-2g)/(log L_0)^(2g-2))=o(1)`.

For `g=2` this is `O(1/(loglog p)^2)`. This bound holds
even for a perfect target-aware anchor locator on the same
base. With a separate fixed old-point reservoir of size `U`,
the corresponding upper bound is
`O_g(U*(m/B)^(s-1))`; constant coverage requires at least
`U=Omega_g((B/m)^(s-1))`. Target-dependent reservoirs and
larger factor bases lie outside this supply screen.
[pcc:unverified]

For a genus-two hyperelliptic curve in odd characteristic, this
exceptional class makes **geometric completion** cheap once its
anchor is supplied. Every section of `K_C(P)` has divisor
`P+Q+iota(Q)`, a fixed `P` plus a canonical degree-two fiber.
Among the `p+1` rational fibers of the degree-two map, the
number of unramified split fibers is
`(p+1)/2+O_g(sqrt(p))` by the curve point-count bound; the
finitely many branch fibers and the fibers meeting the
`m-3=p^o(1)` forced anchors or `P` do not change the
limiting fraction. Thus a uniform section
of `K_C(P)` gives a reduced rational triple with probability
`1/2+O_g(p^(-1/2))`. The unresolved step on an expanded
reservoir is finding the target-conditioned `m-3` old-point
anchor with `p^o(1)` work. Here `Q+iota(Q) ~ K_C`, so the
completed relation is precisely the shifted `(m-2)`-point
long-sum equation already supplied by `(A,P)`. This is the
same conjugate-fiber limit analyzed in the pencil screen below.
[pcc:unverified]

### Local algebra of a regular hyperelliptic witness

There is a further geometric consequence when `C` is hyperelliptic in odd
characteristic. Form `G_split` from distinct unramified abscissae whose two
curve points are rational, and work on a normalized projective-section chart
where the section's degree-`m` zero divisor has distinct abscissae. Write
`U(s)` for its monic abscissa polynomial. A solution of `U(s)|G_split` is
a simple point of this target-conditioned section scheme.

Indeed, `G_split` is squarefree, so its monic degree-`m` factor scheme is
finite etale. To see its tangent space directly, write `G_split=UV` and
deform the factorization as
`G_split=(U+epsilon U_1)(V+epsilon V_1)` modulo `epsilon^2`.
Reduction modulo `U` gives `V U_1=0 mod U`; since `U` and `V` are coprime
and `deg U_1<m`, this forces `U_1=0`. Thus any first-order deformation of
the section satisfying `U(s)|G_split` holds all its abscissae fixed.
The hyperelliptic projection is unramified at these zeros, so the zero
points themselves are fixed. If a section deformation `s+epsilon t` has
the same zero divisor, `t/s` has no poles and is constant; the projective
chart removes that scalar direction. The solution therefore has zero
Zariski tangent space and is reduced. [pcc:unverified]

Every geometric zero above these split abscissae is rational. Hence every
regular geometric solution in this chart is a rational **signing** of its
selected roots. The abscissa predicate `U|G_split` by itself also admits
the opposite sign at a sampled abscissa. Impose the exact signed-fiber
condition that the section vanish at the sampled point above each selected
root, for example by reducing its evaluation at the interpolated sampled
ordinate polynomial modulo `U`. Then a unique base representation makes
this **signed, regular chart** a one-point reduced scheme. This does not
bound the work to construct its equations or recover the point: the factor
polynomial still has degree `B=p^{o(1)}`, and
ordinary elimination may pass through much larger intermediate algebras.
The statement does not include ramified roots, repeated abscissae, or
other chart boundaries. [pcc:unverified]

Thinning does not make direct subset testing cheap. If `K` is the number
of kept indices, then `K` is binomial with mean `qB`. The condition
`m^2/(qB)->0` makes `m` times its relative fluctuation tend to zero in
probability. Stirling's formula and `m^2/(qB)->0` consequently give

`binom(K,m) = (1+o_p(1)) (qB)^m/m!
            = (1+o_p(1)) q^m binom(B,m)
            = (lambda_0+o_p(1)) N`.

At `lambda_0=1/2`, a typical thinned base still presents
`(1/2+o_p(1))#J=p^{g+o(1)}` possible `m`-subsets. Uniqueness reduces
the number of *valid* answers; it does not lower the cost of an exhaustive
candidate scan. This is a bound on that scan, not on structured solvers.
[pcc:unverified]

### A unique decision oracle would suffice

The extraction problem can be reduced to a zero-versus-one decision
problem without changing the exponent. Suppose a decision procedure
correctly determines whether the fixed target has an `m`-subset
representation for **every subset of a supplied base having at most one
representation**, in `p^{o(1)}` work per call. Start with a base known to
have exactly one representation. For each base index `i`, query the
procedure on the current base with `i` removed. If the answer is yes,
discard `i`; otherwise retain it. Every queried base still has zero or
one representation, and after at most `B=p^{o(1)}` calls the retained
indices are exactly the witness. Direct group addition checks the answer.
[pcc:unverified]

This is a promise-preserving search-to-decision reduction. It does not
turn a decision method that succeeds only on random full bases into a
search algorithm: the deletion queries are correlated and may be outside
that method's success distribution. No `p^{o(1)}` decision procedure is
known for the target-conditioned rank-drop or factor equations.
[pcc:unverified]

There is also a nonadaptive reduction using only `O(m log B)` decisions.
For `m>=2`, retain each index of the unique-witness base independently
with probability `theta=1-1/m`, and query whether the resulting subbase
has a witness. Repeat this independently
`R=ceil(8m log B)` times. Mark an index as absent from the witness if
some **yes** query omitted it. A witness index can never be marked. For
each non-witness index, a query is yes and omits that index with
probability `theta^m(1-theta)>=1/(4m)`. Its probability of remaining
unmarked after `R` queries is at most `B^(-2)`, so all non-witness indices
are marked with probability at least `1-1/B`. Direct group addition
verifies the remaining `m` indices. In the explicit parameter regime
above, `m log B=O(log p)`. [pcc:unverified]

The random tests also give a precise average-case version. Let `a` be
the probability that the first `q`-thinned base has exactly one witness,
so `a>=1/4-o(1)` here. Before conditioning on this event, each further
thinned query has exactly the random-base distribution with retention
probability `q theta`. Suppose a zero-versus-positive decision procedure
has unconditional probability at most `epsilon` of an incorrect answer
**on inputs with at most one witness** drawn from that distribution.
Conditioned on the first base having a unique witness, every query keeps
the promise. A union bound then makes the chance of any incorrect answer
at most `R epsilon/a`; the witness recovery probability is at least
`1-1/B-R epsilon/a`. Thus average-case error `epsilon=o(1/(m log B))`
would suffice. A constant-error average-case oracle, or one analyzed only
at retention density `q`, does not meet this statement. This reduction
still assumes the missing decision algorithm. [pcc:unverified]

### A group-only oracle cannot supply the missing decision step

Here is a restricted-model screen for the explicit parameters above.
Assume `J` has prime order `N` and give an algorithm only opaque generic
group encodings of the sampled point classes, the target, and the thinning
mask, together with group operations and equality. It may know `N`, `m`,
and the mask, but cannot inspect point or Jacobian coordinates. In a
planted experiment, choose an `m`-subset `A` uniformly, force its indices
to be kept, thin the others with probability `q`, and set the target to
the sum indexed by `A`. Write `K` for the resulting number of kept
indices. Conditional on the mask, `A` is uniform among its `binom(K,m)`
subsets. In the explicit regime, binomial concentration and
`m^2/(qB)->0` give `binom(K,m)=(1/2+o(1))N` except with probability
smaller than any inverse power of `p`. [pcc:unverified]

Every group element computed in this model is a linear form in the base
point classes and the target over `F_N`. After substituting the planted
target, an equality between two distinct formal forms is either an
identity for one possible `A`, with probability at most
`1/binom(K,m)`, or a nonzero linear relation among the independently
sampled curve points. In the latter case, fix all but a point with a
nonzero coefficient. Multiplication by that coefficient is invertible
on prime-order `J`; injectivity of the Abel map then makes the equality
probability at most `1/n`. Standard lazy generic encodings keep the
transcript independent of `A` until such an equality occurs. An
algorithm using `Q` group operations therefore guesses `A` with
probability at most

`1/binom(K,m) + O((B+Q)^2(1/n+1/binom(K,m)))`

on typical masks. The planted law has density `X/lambda` relative to
the uniform-target law, so the bound above on `Pr(X=1)` implies planted
unique-witness probability at least `1/2-o(1)`. Conditioning on this
event changes the success bound by only a constant factor. For
`Q=p^{o(1)}`, the success probability on random planted **unique**
instances is thus at most `p^(-1+o(1))`. This applies only to the stated
prime-order, group-only model; it gives no lower bound for algorithms
using curve coordinates, section equations, or special Jacobian
arithmetic. Combined with the pooling reduction, it also excludes a
group-only decision procedure with `p^{o(1)}` work and promised-input
error `o(1/(m log B))` at the matched `q theta` density. [pcc:unverified]

### Weighted counting and a Fourier-sampling limit

For a fixed kept base, let `f(Z)` count its `m`-subsets summing to `Z`.
The multivariate count

`F_T(w_1,...,w_K) = sum_(A: |A|=m, sum A=T) prod_(i in A) w_i`

would extract a unique witness directly: if `f(T)=1`, then
`partial F_T/partial w_i` at the all-one vector is `1` exactly for its
indices. A straight-line circuit of size `s` for this full weighted
polynomial would give all these derivatives with `O(s)` reverse-mode
arithmetic. The existence of a `p^{o(1)}` circuit is the missing step;
the identity alone is not a counting algorithm. [pcc:unverified]

A direct character estimator does not provide such a circuit. For a
character `chi` of `J`, the Fourier coefficient of `f` is the degree-`m`
coefficient of `prod_i(1+u chi(P_i-P_0))`. If `chi` is uniform in the
character group, `Y=conj(chi(T)) hat(f)(chi)` has mean `f(T)`, but
orthogonality gives the exact variance

`E|Y-f(T)|^2 = sum_Z f(Z)^2 - f(T)^2`.

At the thinning scale above, `sum_Z f(Z)=binom(K,m)=(1/2+o(1))N`
on typical bases. On a unique target, `f(T)=1`, and `f(Z)^2>=f(Z)`;
the variance is therefore at least `(1/2+o(1))N-1`. Even if the
trivial-character contribution is computed separately, sampling a
uniform nontrivial character leaves variance of order `N`: Parseval
gives `N sum_Z f(Z)^2-(sum_Z f(Z))^2 >= (1/4+o(1))N^2` for its total
nontrivial squared Fourier mass. Thus ordinary independent-character
averaging needs order `N` samples for bounded variance. Evaluating a
nontrivial character on a prime-order `J` is itself a discrete-logarithm
task when its root-of-unity value is represented explicitly. These are
limits of this estimator, not circuit or coordinate-aware lower bounds.
[pcc:unverified]

An exact linear theta-transfer space invariant under translations
and containing `1_0` has dimension `N`, since its `N` translates
`1_Z` are independent. A `p^o(1)` transfer needs a different state
model. [pcc:unverified]

### A single-sign rational-interpolation target in genus two

On an odd-degree genus-two model `y^2=f(x)`, let the negative target have
degree-two Mumford pair `(u,v)`, and write `f=v^2+uw`. Assume the sampled
abscissae are distinct and disjoint from the roots of `u`. At each sampled
point `(x_i,y_i)` define `t_i=(y_i-v(x_i))/u(x_i)`. These marked data lie
on the target-dependent quadratic curve

`u(x)*t^2+2*v(x)*t-w(x)=0`.

A degree-`m` representation is equivalent on this regular chart to a
nonzero pair of polynomials `(H,C)` satisfying the homogeneous
interpolation equations `C(x_i)=t_i H(x_i)` at `m` marked indices.
For `m=2d`, take `deg H<=d-2` and `C` monic of degree `d-1`;
for `m=2d+1`, take `H` monic of degree `d-1` and `deg C<=d-1`.
Both charts have `m-2` free coefficients. The section
`F=H(y-v)-uC` has pole order `m+2` at infinity and vanishes on the
target divisor of degree two. Its other zero divisor has degree `m`.
The monic abscissa polynomial of that divisor is, respectively,

`U=u*C^2+2*v*H*C-w*H^2` for even `m`, and
`U=w*H^2-2*v*H*C-u*C^2` for odd `m`.

Thus `m` distinct marked matches give exactly the requested divisor
class, subject to the stated chart conditions. Conversely, a
representation with disjoint target support gives such a section by
Riemann--Roch and its highest-pole coefficient permits the displayed
normalization. The homogeneous equations still make sense where
`H(x_i)=0`; treating `C/H` as an ordinary fraction there would lose
solutions. [pcc:unverified]

At the thinning parameters, `K=p^{o(1)}` but
`binom(K,m)=p^{g+o(1)}` and `m=o(log p)`. An algorithm that finds a
unique maximal-agreement `(H,C)` in `K^{O(1)}2^{O(m)}` work would
therefore be a `p^{o(1)}` inverter for these regular genus-two
instances. No such algorithm is supplied. The corresponding
evaluation-code dimension is `m-1`, while only `m` of `K` positions
must agree; ordinary agreement-based decoding has no useful high
agreement premise when `K` is much larger than `m`. The quadratic
relation among the marked `(x_i,t_i)` is the geometric structure a
faster decoder would need to exploit. [pcc:unverified]

There is also an exact limit for the ordinary all-point bivariate
interpolation step, on regular targets with `gcd(u,v)=1`. Let
`Q(X,Y)=sum_(j=0)^L q_j(X)Y^j` vanish at every marked `(x_i,t_i)`.
Write `h=d-2`, `c=d-1` for even `m=2d`, and `h=c=d-1` for odd
`m=2d+1`. The standard termwise root-forcing certificate is
`max_(q_j != 0) (deg q_j+j*c+(L-j)*h)<m`: it guarantees
`deg_X(H^L Q(X,C/H))<m` for every allowed `(H,C)`. For `m>=9`,
the leading `Y` term forces `L<=2`, and every nonzero `q_j` has
degree at most `m-1`. Put
`Q_0(X,Y)=u(X)Y^2+2v(X)Y-w(X)`. The resultant
`Res_Y(Q,Q_0)` has `X`-degree at most `2m+4`, since
`deg_X Q_0<=3`. Every sampled abscissa is a root. If
`K>2m+4`, the resultant is zero. The curve equation `Q_0` is
irreducible over `F_p(X)` because its discriminant is `4f`, so `Q`
is a multiple of `Q_0` over that rational-function field. The stated
coprimality makes `Q_0` primitive over `F_p[X]`, so Gauss's lemma
makes this a polynomial multiple. Since `L<=2`, it has the form
`R(X)Q_0`. But `H^2 Q_0(X,C/H)` is, up to sign, the norm-root
polynomial of degree exactly `m`; multiplying by nonzero `R` cannot
satisfy the strict termwise bound. Thus this **all-point,
below-`m` interpolation template** produces no nonzero decoder
polynomial in the regular chart at long-sum scale. The argument does
not exclude partial-point or other structured decoders. [pcc:unverified]

The same obstruction covers the standard all-point multiplicity variant.
Assume in addition that each marked point is unramified (`y_i!=0`).
Require ambient vanishing order at least `s>=1` at every marked
`(x_i,t_i)` and the termwise certificate
`W(Q)=max_(q_j != 0)(deg q_j+j*c+(L-j)*h)<s*m`.
Since `L*c<=W(Q)` and `m/c<=3` for `m>=9`, we have `L<3s`;
also `deg q_j<=s*m-1`. Consequently
`deg_X Res_Y(Q,Q_0)<s*(2m+9)` unless the resultant is zero.
At an unramified marked point, ambient order `s` gives at least order
`s` in `X-x_i` after restriction to the local branch of `Q_0`.
Thus `K>=2m+9` forces the resultant to vanish identically and
`Q=Q_0 R` for a polynomial `R`. The weighted degree is additive:
`W(Q_0 R)=m+W(R)` in both parity charts. Since `Q_0` is a local
parameter at each smooth marked point, `R` retains ambient vanishing
order at least `s-1`, while `W(R)<(s-1)*m`. Iterating ends at an
impossible nonzero polynomial of negative weighted degree. Hence no
nonzero `Q` meets these all-point multiplicity and termwise degree
conditions. This still leaves subset-selective interpolation and
nonstandard certificates open. [pcc:unverified]

The multiplicity argument extends to every fixed genus `g>=2` on an
odd-degree hyperelliptic model `y^2=f(x)`, `deg f=2g+1`. Use a regular
degree-`g` target Mumford pair `(u,v)` with `gcd(u,v)=1`, put
`w=(f-v^2)/u`, and use the same `Q_0=uY^2+2vY-w`. The section
`H(y-v)-uC` has pole order `m+g`. When `m+g` is even, its normalized
chart has `c=deg C=(m-g)/2` and `h=deg H<=c-1`; when `m+g` is odd,
it has `h=deg H=(m-g-1)/2` and `c=deg C<=h`. In either case it has
`m-g` free coefficients and its monic norm-root polynomial has degree
`m`. For `m>=3(g+1)`, `m/c<=3`, while `deg_X Q_0<=g+1` and the
termwise weight of `Q_0` is exactly `m`. Thus a multiplicity-`s`
all-point interpolant with weight below `s*m` has `L<3s` and

`deg_X Res_Y(Q,Q_0)<s*(2m+3(g+1))`.

At distinct unramified marked abscissae, `K>=2m+3(g+1)` again forces
`Q_0|Q`; stripping the factor reduces both multiplicity and weight
by one unit of `s` and `m`, respectively, until a contradiction.
This rules out the same **standard all-point, strict termwise-degree
certificate** in every fixed odd-degree hyperelliptic genus at
long-sum scale. It is not an inversion lower bound and says nothing
about non-hyperelliptic models or subset-selective algorithms.
[pcc:unverified]

An intrinsic, weaker screen does apply to non-hyperelliptic curves as
well. For any smooth fixed-genus curve with rational `P_0`, effective
target divisor `D` of degree `g`, and `m>=2g+1`, put
`L=O_C((m+g)P_0-D)`, of degree `m`. Its complete linear system embeds
`C` into the projective space of evaluation rows; each candidate
section defines a hyperplane whose curve intersection is its degree-`m`
zero divisor. A homogeneous polynomial `Q` of degree `e` on that
projective space pulls back to a section of `L^e`, of degree `e*m`.
If it has ambient vanishing order at least `s` at each of `K`
distinct marked evaluation points and `s*K>e*m`, its pullback must
vanish identically. Such an all-point low-degree equation therefore
contains the whole evaluation curve and does not distinguish the
sampled subset. This does not rule out equations involving candidate
parameters, selective interpolation, or higher-degree circuits;
the stronger resultant contradiction above uses the hyperelliptic
chart. [pcc:unverified]

A different shortcut, solving many small random subbases, also loses the
witness. In the explicit regime above, a typical thinned base has
`K=qB=exp(b-O(log L))` points, while `m*b=gL+o(L)`. Conditional on a
fixed unique witness, a uniformly chosen subbase of size
`r<=K^(1-delta)` for fixed `delta>0` contains it with probability
`(r)_m/(K)_m<= (r/K)^m <= p^(-g*delta+o(1))`.
Even `p^o(1)` independent restrictions therefore have vanishing
success. This screens random size reduction by a fixed exponent;
the near-full pooling decision reduction above uses a different
retention regime. [pcc:unverified]

### Ten coordinate-aware oracle leads

Each lead below targets a random masked, unique genus-two instance in
`K^(O(1))*2^(O(m))=p^o(1)` total work, including its setup. A
successful existence test must meet the near-full-pool error requirement
above, or a witness extractor must directly return and verify `(H,C)`.
These are proposed proof obligations, not established algorithms.

1. **Sparse locator in the curve quotient.** Introduce an unknown
   polynomial `E` whose roots are the nonwitness abscissae, and work
   modulo `Q_0` so the quadratic curve equation is removed before
   interpolating. Check whether the norm constraint reduces the large
   locator kernel to a searchable family without enumerating supports.
2. **Norm-factor subresultants.** Write the full sampled product as
   `A=E*U`, with `deg U=m`, and use the chart's explicit norm polynomial
   to eliminate `(H,C)` by subresultants. The gate is a compressed
   algorithm for the degree-`m` factor `U`, rather than listing the
   `binom(K,m)` factors of `A`.
3. **Conjugate-branch syndrome.** Couple the marked `t_i` with its
   hyperelliptic conjugate on `Q_0` in a single parity-check system.
   A useful syndrome must isolate sampled signs and indices together;
   the existing Cornacchia reconstruction only becomes easy after
   those signs are supplied.
4. **Target-conditioned rank circuit.** Encode the homogeneous
   equations `C(x_i)=t_i H(x_i)` as a determinant or exterior-algebra
   circuit, then evaluate whether any `m`-row subsystem has a kernel
   with the required normalization. The circuit and extraction must
   avoid a `binom(K,m)`-size expansion.
5. **Curve-adapted displacement operator.** Search for a low-rank
   update law for the target-conditioned evaluation matrix, using both
   branches of `Q_0`. Previously tested generic shift operators did
   not compress the signed residual tables; a new operator needs an
   explicit rank bound growing only polynomially in `m`.
6. **Coefficient-first norm recursion.** Solve the highest norm
   coefficients before introducing sampled indices, then update a
   small state as roots are admitted. The finite `m=6` elimination
   timeouts leave this open, but the state count must be
   `K^(O(1))*2^(O(m))`, not the number of candidate subsets.
7. **Sparse algebraic counting circuit.** Build a circuit for the
   weighted representation count on the quotient curve, then use
   derivatives to reveal a unique support. Uniform-character Monte
   Carlo has variance of order `#J`; this lead needs a different,
   explicitly bounded circuit construction.
8. **Shared elimination across masked targets.** Precompute a module
   for the fixed sampled base and specialize it to many masked
   targets. Charge the module construction and every specialization;
   exhibit a bound that survives the random-target distribution, not
   only a chosen easy target.
9. **Near-full-pool algebraic decisions.** Exploit the pooling reduction
   by deciding existence on subbases that retain each witness with
   constant probability. The exact task is error
   `o(1/(m log B))` on the promised random pool distribution; small
   random subbases fail by the calculation above.
10. **Theta-translate aggregation.** Express one-step partial sums as
    theta-divisor membership across many target translates and seek a
    batched evaluation circuit. Individual random theta hits cost
    about `p`, so the proof must compress the whole batch without
    materializing that many tests.

The first two are the closest algebraic successors to the interpolation
limit. None currently has a proved end-to-end work bound. Even a
genus-two oracle would not by itself settle every fixed genus or the
elliptic-quotient obstruction for a universal hyperelliptic claim.
[pcc:unverified]

There is a direct screen for a naive version of lead 8. For a fixed
finite paired base, every exact length-`m` decomposition chooses `m`
abscissae and one of two signs at each, so its target lies in a set
of at most `2^m*binom(K,m)` Jacobian classes. This set is finite even
over the algebraic closure. A nonconstant algebraic path of targets
therefore has no positive-dimensional family of solutions satisfying
the same exact norm-factor condition `U|A`; its generic target has no
solution. Homotopy that tracks an exact section while varying only
the target cannot connect two solutions through generic intermediate
targets on this fixed base. Shared preprocessing or a deformation
that temporarily relaxes the factor condition remains open.
[pcc:unverified]

The first lead has an immediate linearization screen. Setting
`A=E*C` and `B_1=E*H` makes the all-point conditions
`A(x_i)=t_i*B_1(x_i)` linear. In either parity chart, the two
degree-bounded polynomials together have `2K-m-1` coefficients,
before normalization, but there are only `K` evaluation equations.
Their kernel therefore has dimension at least `K-m-1`. A
Berlekamp--Welch-style linear solve alone cannot isolate the witness;
the shared factor `E`, norm equation, or a further curve-specific
constraint must cut down that kernel. This is a dimension screen for
the linearization, not a lower bound for the nonlinear lead.
[pcc:unverified]

### Paired fibers turn signed inversion into norm-factor inversion

For any fixed odd-degree hyperelliptic genus `g>=2`, sample distinct
unramified split abscissae `x_i`, away from the target divisor, and
put **both** curve points above each abscissa into the indexed base.
Let `A(X)=prod_i (X-x_i)`. Given the target pair `(u,v)`, an unsigned
norm-factor oracle may return a normalized chart pair `(H,C)` with
the degree bounds above. Its monic norm-root polynomial is
`U_(H,C)=u*C^2+2v*H*C-w*H^2` when `m+g` is even, or
`U_(H,C)=w*H^2-2v*H*C-u*C^2` when `m+g` is odd. Require this
polynomial to be squarefree of degree `m` and to divide `A`.
At every root `x_i` of `U_(H,C)`, `H(x_i)` cannot vanish: otherwise
the norm equation forces `C(x_i)=0`, making `x_i` a double root of
`U_(H,C)`. Hence

`y_i = v(x_i)+u(x_i)*C(x_i)/H(x_i)`

is a defined ordinate, satisfies `y_i^2=f(x_i)`, and chooses exactly
one of the two stored points. The section `H(y-v)-uC` then gives the
target decomposition; verify it by Jacobian addition before accepting.
Testing a supplied candidate by polynomial divisibility and group
addition costs polynomial work in `K,m,log p`. Finding one remains the
oracle problem. [pcc:unverified]

The **fiber-completion reduction** has a non-hyperelliptic analogue.
Let any smooth genus-`g` curve have a rational `P_0` and a separable
degree-`d=O_g(1)` function `x` with its unique pole at `P_0`.
Assume `K` available finite fibers of `x` split completely into `d`
distinct rational points; include every point of each fiber in the
indexed base. For a regular target divisor `D` of degree `g` disjoint
from `P_0` and the sampled fibers, a
normalized section `s` with divisor `D+E-(m+g)P_0` has field norm
`Norm_(F_p(C)/F_p(x))(s)` of pole order `m+g` at infinity. Divide its
monic zero polynomial by the known degree-`g` factor contributed by
`D`, leaving a monic degree-`m` polynomial `U_s`. If `U_s` is squarefree
and divides `A(X)=prod_i(X-x_i)`, each of its roots identifies exactly
one zero of `s` among the `d` stored points in that fiber. Evaluating
`s` there recovers the signed divisor and permits Jacobian replay.
Conversely, a regular representation on distinct completed fibers
gives such a section and factor. For fixed `d`, a multiplication-matrix
norm and monic remainder form a circuit of size polynomial in
`K,m,log p`. This is an exact **conditional inversion formulation**
for non-hyperelliptic curves as well. It does not supply a fast factor
solver. If an oriented
base choosing one independent uniform point per completed fiber has
constant unique-representation supply, the exact coupling identity
becomes `E_orientation[X | fibers,T]=d^(-m)*Y`. Hence `d^m=p^o(1)`
is also the conditional unsigned output scale for fixed `d`, but the
mixing premise must be proved for that fiber source. [pcc:unverified]

The split-fiber premise is a genuine restriction for a **chosen** map.
Take the smooth model of `y^3=x^4+x+1` over a prime field with
`p>3`, `p=2 mod 3`, excluding the finitely many primes at which the
quartic on the right has a repeated root. Its projective plane quartic
is a non-hyperelliptic genus-three curve, and `x` is a degree-three
function with one pole at infinity. Since cubing is a bijection on
`F_p`, every finite rational `x`-fiber has exactly one rational point
(or one ramified point where the right side vanishes), never three
distinct rational points. Thus this natural map has **no** completely
split finite rational fiber on these primes. Another bounded-degree
map could still work; the example rules out silently assuming that
any fixed projection supplies completed fibers. [pcc:unverified]

Randomizing the projection **does** supply completed fibers for every
fixed genus, assuming effective arithmetic in the Riemann--Roch space.
Choose any fixed `d>2g`, starting with `d=2g+1`, and a uniform function from
`V=L(d*P_0)`, of dimension `r=d+1-g`. Let `M=#C(F_p)` and
`N=#J(F_p)`. The curve-character bound
`|sum_(P in C(F_p)) chi([P-P_0])|<=O_g(sqrt(p))` for nontrivial
`chi` gives, by Fourier inversion, the number of ordered `d`-tuples
whose divisor class equals `d*P_0`:

`T_d=M^d/N+O_g(p^(d/2))=(1+o(1))*p^(d-g)`.

Tuples with any repeated point contribute only
`O_g(M^(d-1)/N+p^(d/2))=o(p^(d-g))`: for one equality pair,
bound its doubled-point character sum trivially by `M` and the
remaining `d-2` sums by the curve-character estimate. Hence there
are `(1+o(1))*p^(d-g)/d!` distinct rational effective divisors
`E` linearly equivalent to `d*P_0` and disjoint from `P_0`.
Indeed, tuples containing `P_0` contribute at most
`O_g(M^(d-1)/N+p^((d-1)/2))=o(p^(d-g))` by the same Fourier bound
on the other `d-1` points. Each retained `E` determines one projective
line of nonzero functions in `V` with divisor `E-d*P_0`, containing
`p-1` functions. Since `#V=p^r`, a uniform `h in V` has a completely
split, unramified zero fiber with probability `1/d!+o(1)`.
[pcc:unverified]

For uniform `x in V` and each `a in F_p`, `x-a` is again uniform in
`V`. Thus the expected number `S(x)` of completely split finite
fibers is `(1/d!+o(1))*p`. Since `0<=S(x)<=p`, a fixed positive
fraction of functions have `S(x)>=p/(2d!)`; functions of pole order
less than `d` have probability only `1/p`. On a good map, uniform
independent values `a` hit a split fiber with probability at least
`1/(2d!)`. Sampling `O_g(K)` values and factoring the fixed-degree
fibers therefore supplies `K=p^o(1)` distinct completed fibers with
high probability; resampling the map after a fixed trial budget has
constant success probability and expected `p^o(1)` total work.
This closes the **fiber-sourcing** part for fixed genus and growing
prime fields, given effective fixed-genus curve arithmetic. It does
not establish character mixing for the resulting oriented point
distribution or solve the norm-factor oracle. [pcc:unverified]

### Independently completed fibers on an arbitrary curve

The single-map mixing premise can be avoided by drawing a fresh
function for **each** slot. For `p>d`, set `d=2g+2` and sample a uniform
`h in L(d*P_0)`, rejecting unless its degree-`d` zero divisor is
`d` distinct rational points away from `P_0`. The argument above
gives acceptance probability `1/d!+o(1)`. Keep all `d` zero points
as one completed slot, and independently choose one of them uniformly
as its orientation. Repeat independently for
`K=ceil(qB)=p^o(1)` slots at the explicit occupancy scale above;
then `binom(K,m)/N=1/2+o(1)` and `K/m^2` grows.
The pair-overlap second-moment calculation above applies unchanged
to this deterministic `K`-point orientation base.
[pcc:unverified]

For a fixed rational `P!=P_0`, accepted divisors containing `P`
correspond to distinct `(d-1)`-point divisors in the class
`d*P_0-P`. Fourier inversion now uses `d-1=2g+1>2g` points, so their
count is `(1+O_g(p^(-1/2)))*M^(d-1)/(N*(d-1)!)`, uniformly in
`P`; repeated points or a further `P_0` contribute lower-order
terms. Each divisor contributes `p-1` functions. Since orientation
is uniform among its `d` points, the oriented point distribution is
within `O_g(p^(-1/2))` total variation of uniform on `C(F_p)`.
The `K` independent orientations are therefore jointly within
`O_g(K/sqrt(p))=o(1)` of independent uniform curve points. Also,
each fixed point belongs to a sampled completed slot with probability
`O_g(1/p)`, so two independent slots overlap with probability
`O_g(1/p)`; all `K` slots are disjoint with probability `1-o(1)`.
The signed unique-representation supply theorem above consequently
transfers to the oriented base, and hence the completed base, for
every smooth fixed-genus curve with effective point and Riemann--Roch
arithmetic over the growing prime field. [pcc:unverified]

**Growing-degree completed fibers** are also sourceable within the
subexponential budget. Put `ell_p=log p` and
`d=ceil(ell_p^beta)` for fixed `0<beta<1`, with a rational
origin `P_0`. The character/Cauchy coefficient bound above is
uniform for degrees from `2g+1` through `d` and has vanishing
relative error, since `d=p^o(1)` and `d^2/p=o(1)`.
At degrees `d` and `d-1`, multiplying that bound by
`N=p^(g+o(1))` gives relative error
`exp(-Omega_g(d*log p))`, which also survives a union over
the stated number of slots.
Consequently a uniform projective member of
`L(d*P_0)` has a reduced completely rational zero divisor
with probability `(1+o(1))/d!`. Its expected rejection cost
is `d!=exp(O(ell_p^beta*log ell_p))=p^o(1)`. Fixing one point and
repeating the degree-`d-1` count makes a uniformly oriented
point of an accepted divisor `(1+o(1))/M`-uniform, with an
error small enough for `K=exp(ell_p^alpha+O(log ell_p))` independent
slots for any fixed `0<alpha<1`. Slot intersections are
`p^(-1+o(1))` by the corresponding one-point bound.
Thus the same signed unique-representation supply transfers
to these growing completed fibers, under effective
Riemann--Roch and fiber factoring. [pcc:unverified]

This creates a new **branch-versus-subset tradeoff**, not a
solver. Use the retuned base schedule with
`K=exp(ell_p^alpha+O(log ell_p))` and
`m=(g+o(1))*ell_p^(1-alpha)`. Then both the total fiber
source cost `K*d!` and the unsigned multiplicity
`d^m=exp(O_g(ell_p^(1-alpha)*log ell_p))` are `p^o(1)`.
Evaluating the `d` branch forms per completed slot and
building the truncated-product circuit below also use
`poly(K,m,d,log p)=p^o(1)` operations.
For a *fixed* choice of `m` slots, a semi-regular model for
`m` degree-`d` branch equations in `r=m-g` variables has
witness degree about `d*r/2`. Its dense Macaulay column count
obeys

`log binom(r+Theta(d*r),r)=O(r*log d)=o(ell_p)`.

But there are `(K/m)^m=p^(g+o(1))` balanced slot
choices. Solving every fixed choice still costs a positive
exponent. At the opposite end, choosing only `m` slots and
letting `d^m~p^g` removes subset selection but gives
`r*log d~g*ell_p`, again a positive dense-Macaulay exponent
in that model. A joint solver for the compact heterogeneous
Hasse or color-product circuit must share work across slot
choices; it cannot be replaced by the per-choice degree
estimate. Semi-regularity is only a prediction for the
branch equations, and no joint solver or end-to-end speedup
is established. [pcc:unverified]

In the unique-thinning regime, larger `d` does not improve any
**currently costed** phase: `binom(K,m)/N` already supplies the
signed witness, while `d!` increases fiber sourcing, `d^m`
increases the unsigned output bound, and each branch product
has higher degree. The costed default remains `d=2` on
hyperelliptic curves, or the fixed `d=2g+2` used for the
independent completed-fiber mixing proof. Growing `d`
becomes useful only if a new joint solver exploits its
branch structure enough to offset these costs; the
semi-regular per-choice estimate does not do so.
[pcc:unverified]

There is a compact heterogeneous-fiber oracle target even though no
single norm polynomial `A` now exists. In the target-conditioned
projective section space of dimension `n=m-g`, fix a normalized
chart and put `b_i(s)=prod_(P in F_i) s(P)` for the `d` points of
slot `F_i`, using fixed nonzero local trivializations. Then
`b_i(s)=0` exactly when the section vanishes at a point of that slot.
Compute the truncated product

`G_s(T)=prod_(i=1)^K (T+b_i(s)) mod T^m`.

Its `m` coefficients vanish exactly when at least `m` of the `b_i(s)`
are zero, since the `T`-adic order of the full product equals the
number of zero factors. A nonzero section has only `m` residual
zeros away from the degree-`g` target divisor, so on disjoint regular
slots this condition gives exactly one zero point in each of `m`
slots and a verifiable target decomposition. Truncated multiplication
builds this equation circuit in `O(K*m^2)` coefficient-ring operations
for fixed `d`. Conditional on the completed slots, a uniform
orientation retains each regular solution with probability `d^(-m)`;
averaging over a uniform target gives signed first moment
`binom(K,m)/N=lambda`. Thus the unsigned output count has expectation
at most `d^m*lambda=p^o(1)`, with a positive-density supply inherited from
the signed unique event. Markov gives
`Pr(Y>d^(2m))<=d^(-m)*(1/2+o(1))`, so a fraction at least
`1/4-o(1)` has `1<=Y<=d^(2m)=p^o(1)`. The elementary-symmetric coefficient
equations can be nonreduced at a solution: for two zero factors,
`b_1+b_2=b_1*b_2=0` leaves `b_1^2=0` after eliminating `b_2`.
Thus this is an output-count
bound, not a bound on their scheme degree or solving cost. The open
oracle target is to solve these exact coefficient equations in
`K^(O(1))*2^(O(m))` total work, including any radical or saturation.
No such solver is supplied. [pcc:unverified]

The local nilpotence has an exact low-cost remedy. Choose distinct
nonzero `a_1,...,a_K in F_p` (`K<p` for large `p`). For each
`r=0,...,m-1`, impose the `m` coefficient equations of

`G_(r,s)(T)=prod_(i=1)^K (T+a_i^r*b_i(s)) mod T^m`.

Every weighting has the same set of solutions: multiplying a `b_i`
by a nonzero scalar leaves its zero status unchanged. At a regular
solution, exactly the slots in some `S` of size `m` have `b_i=0`,
and each contains one simple zero point of `s`. The differential of
the coefficient of `T^(m-1)` in weighting `r` is a nonzero common
scalar times `sum_(i in S) a_i^r*d b_i`. The `m` such differentials
form a Vandermonde system on the unknown selected indices and force
every `d b_i=0` for `i in S`. Because `b_i` is locally a nonzero
multiple of the evaluation of `s` at its selected point, an
infinitesimal section deformation then vanishes at all `m` selected
points and at the target divisor `D`. Its zero divisor has degree
`m+g`, equal to its allowed pole order, so it is a scalar multiple
of `s`; normalization removes that direction. Thus every regular
geometric solution has zero tangent space and is reduced in the
**reweighted** scheme. All its geometric points are rational, since
their zero divisors use stored rational points and the normalized
section is unique. The `m` truncated products cost
`O(K*m^3)` coefficient-ring operations. This gives a compact reduced
regular quotient of final degree `Y<=d^(2m)=p^o(1)` on the
positive-density instances, but still no bound on constructing or
solving that quotient. The trace-moment extraction reduction below
also applies to this regular reweighted quotient, with slot
evaluations replacing norm-factor verification. [pcc:unverified]

A **color-coded product system** gives a smaller regular-chart input.
Randomly permute the `K` completed slots and assign colors
`1,...,m` cyclically. Each color class then has size `k_j` equal to
`floor(K/m)` or `ceil(K/m)`. For color `j`, form the single product
equation

`F_j(s)=prod_(i:color(i)=j) b_i(s)=0`.

All `m` equations hold exactly when at least one zero slot occurs in
each color. A nonzero target-conditioned section has only `m`
residual zeros, and the slots are disjoint, so every regular solution
has exactly one simple zero in one slot of each color and gives a
verified decomposition. Conditional on such a solution, the
differential of `F_j` is a nonzero scalar times the evaluation
differential at its selected point. The same divisor-degree argument
therefore gives zero projective tangent space: the regular colored
solution scheme is reduced and its geometric points are rational.
The product circuit has `O_g(K)` gates and only `m` equations, though
each equation can have expanded degree as large as `d*ceil(K/m)`.
[pcc:unverified]

For any fixed unique signed witness of size `m`, its selected slots
receive distinct colors with probability
`q_col=m!*(prod_j k_j)/(K)_m=(m!/m^m)*(1+O(m^2/K))`, where
`(K)_m=K*(K-1)*...*(K-m+1)`. Since `K/m^2` tends to infinity,
`q_col=exp(-m+O(log m))`. Repeating `ceil(4/q_col)=p^o(1)`
independent colorings makes the chance that none preserves that
witness at most `exp(-4)`.
Thus a solver that handles one colorful system in
`K^(O(1))*2^(O(m))` total work, with its setup charged, would still
give a `p^o(1)` inverter after color repetitions and direct
verification. The condition is **algorithmic**: merely writing
these compact products does not find their common zero. Expanded
degrees and component selection may restore the `p^g` search cost:
the direct Bezout bound is at most `(d*ceil(K/m))^m=p^(g+o(1))`
under the explicit schedule above.
[pcc:unverified]

The **oriented-point specialization** is sharper. In the original
thinned signed base, or after orienting each fresh split fiber, store
only one rational point `P_i` per slot and replace `b_i(s)` by the
affine linear evaluation `ell_i(s)=s(P_i)`. The same balanced coloring
then gives `m` products of linear forms, with at most
`ceil(K/m)` factors in each and `O(K)` arithmetic-circuit gates.
On the signed unique event, a colorful system has exactly one regular
chart solution: the chosen witness. Equivalently, the oracle must find
one affine hyperplane from each color class whose intersection contains
the normalized section, or certify that no such colorful intersection
exists; a proposed tuple is checked by ordinary linear algebra. The
tangent argument above still
applies, and the direct Bezout bound is
`ceil(K/m)^m=p^(g+o(1))`. This is a precise small-input oracle
problem for every fixed genus; it does not give an algorithm for
finding the common zero or certifying the many empty colorings.
[pcc:unverified]

There is an exact **partial-intersection degree screen** for a
straightforward solver. Let `n=m-g` be the affine section-chart
dimension, and suppose that for some `r<=n`, every choice of one
evaluation hyperplane from each of the first `r` colors intersects in
a codimension-`r` affine flat, with different choices giving different
flats. Then

`V(F_1,...,F_r) = union_(i_j in C_j, j<=r)
                  V(ell_(i_1),...,ell_(i_r))`

has exactly `prod_(j<=r) k_j` distinct components of degree one.
For `r=n` under the explicit balanced schedule, this number is
`(K/m)^(m-g)*exp(o(m))=p^(g-o(1))`. An algorithm that explicitly
constructs or checks every partial component at this stage therefore
cannot meet a `p^o(1)` work bound under the stated distinctness
condition. This is **not** a general algebraic lower bound: the
curve-derived hyperplanes need not meet that condition, and a solver
may represent the union as the original compact product circuit.
On the signed unique event with a coloring that retains its witness,
a uniform one-form-per-color trial hits the witness with probability
exactly `1/prod_j k_j`, which is
`p^(-g+o(1))` in this regime; independent tuple trials cannot supply
the requested bound.
The next solver target is an output-sensitive operation on that
compact circuit that also certifies empty final intersections,
without materializing the partial flats. [pcc:unverified]

The oriented linear system also has a **designed-distance AG-code
formulation**. Let `E` be the degree-`m` residual divisor class after
fixing the target degree-`g` divisor, and evaluate the
`h^0(E)=m-g+1` dimensional section space at the `K` oriented points.
For `m>2g-2` and `K>m`, this evaluation map is injective: a nonzero
section has at most `m` zeros among distinct points. Its image is a
length-`K`, dimension-`m-g+1` linear code with designed distance
`K-m`; the Singleton upper bound is `K-m+g`, leaving a fixed defect
of `g`. A regular target representation corresponds exactly to a
projective codeword of weight `K-m`, with its `m` zero positions the
witness. Under the unique signed event this projective minimum-weight
word is unique. Thus a `K^(O(1))*2^(O(m))` algorithm that finds a
designed-distance word in **these target-conditioned AG evaluation
codes**, or certifies none exists, would furnish the missing inverter.
This is a search-for-a-codeword problem; ordinary decoding from a
supplied nearby received word does not solve it. The fixed Singleton
defect is a structural lead, not a work bound. [pcc:unverified]

There is an exact **extension-field determinant compression** of
all these rank tests. Write `d=m-g+1` and let
`e_i in F_p^d` be the evaluation row at `P_i`. Construct the
fixed-degree extension `F_Q` with `Q=p^(g+1)` and draw
independent uniform weights `omega_i in F_Q`, one per sampled
point. For an indexed `m`-subset `S`, form the additive
rank-one matrix sum

`G(S)=sum_(i in S) omega_i*e_i*e_i^T in Sym_d(F_Q)`.

Cauchy--Binet gives the polynomial identity

`det G(S)=sum_(I subset S, |I|=d)
             det(E_I)^2 * prod_(i in I) omega_i`,

where `E_I` is the square evaluation submatrix. The monomials
are distinct, so this polynomial is identically zero precisely
when `rank E_S<d`, equivalently when `S` is a target
representation. If `rank E_S=d`, Schwartz--Zippel bounds the
chance that the one sampled weighting makes `det G(S)=0` by
`d/Q`. At the unique-thinning scale
`binom(K,m)=p^(g+o(1))`, a union bound over **all** `m`-subsets
gives failure probability at most

`binom(K,m)*d/p^(g+1)=p^(-1+o(1))`.

Thus one random weight panel makes `det G(S)=0` equivalent
to the true witness rank drop simultaneously for every
candidate `S`, with probability `1-p^(-1+o(1))`.
The extension has constant degree, setup of all rank-one
summands **after computing the target-conditioned section
basis and evaluation matrix** costs
`K*d^(O(1))=p^o(1)` field operations, and
testing a supplied `S` costs `O(m*d^2+d^3)=p^o(1)`.
The Riemann--Roch basis and evaluations remain charged setup
in any implementation. [pcc:unverified]
Using `g+1` independent `F_p` weight panels and requiring
all determinants to vanish gives the same union bound.
The weights may be fixed once for a reusable sampled base:
the bound is uniform in the target line bundle, so averaging
over target classes shows that one panel is simultaneously
correct for a `1-o(1)` fraction of targets with high
probability. If correctness for **all** `N=p^(g+o(1))`
target classes is required, using the fixed-degree extension
`F_(p^(2g+1))` and union-bounding over at most
`N*binom(K,m)=p^(2g+o(1))` target/subset pairs gives
failure probability `p^(-1+o(1))`. Neither statement
constructs the target's section basis or searches the subsets.
[pcc:unverified]

There is also a **prime-field-only signed-panel classifier**.
Assume `p` is odd. For one panel choose independent signs
`sigma_i in {-1,+1} subset F_p` and put

`G_sigma(S)=sum_(i in S) sigma_i*e_i*e_i^T`.

If `rank E_S<d`, its determinant is zero for every sign
assignment. If `rank E_S=d`, Cauchy--Binet makes
`f_S(sigma)=det G_sigma(S)` a nonzero multilinear polynomial
of degree `d` in the `m` signs. The previous
`2^(-d)` bound is valid but very loose. On the sign cube,
`sigma_i^2=1`, so multiplication by the never-zero
`prod_(i in S) sigma_i` rewrites it as

`(prod_(i in S) sigma_i)*f_S(sigma)
 =sum_(J subset S, |J|=m-d=g-1)
    det(E_(S\J))^2 * prod_(j in J) sigma_j`.

The right side is a **nonzero multilinear polynomial of
degree `g-1`**, independent of the growing `m` in its
degree. A nonzero multilinear polynomial of degree at
most `h` is nonzero on at least a `2^(-h)` fraction of
the sign cube over any field of odd characteristic.
Induct on the number of variables: if the coefficient of
the last variable is nonzero, it has degree at most
`h-1`, and at least one of the two sign evaluations is
nonzero wherever that coefficient is; if it is zero,
both evaluations copy the lower-dimensional polynomial.
Therefore, for every full-rank `S`, without an extension
field,

`Pr_sigma(det G_sigma(S) != 0) >= 2^(-(g-1))`.

Draw `t=ceil((g+2)*2^(g-1)*log p)` independent sign panels and
declare `S` singular only if **all** `t` determinants
vanish. A union bound over `binom(K,m)=p^(g+o(1))`
subsets makes the probability of any false singular
declaration at most `p^(-2+o(1))`. Taking
`t=ceil((2g+2)*2^(g-1)*log p)` gives the same bound
simultaneously over all `N=p^(g+o(1))` target classes.
The number of panels is `O_g(log p)`, and
`t*K*d^(O(1))` setup and supplied-subset test work are
polylogarithmic in `p` under the explicit schedule, with
every panel charged.
[pcc:unverified]

The same fixed panel family classifies every subset size
`d<=s<=m` simultaneously: complementing the determinant
on an `s`-subset gives degree `s-d<=g-1`, and the total
number of subsets across these fixed `g` layers is still
`p^(g+o(1))`. At size `d` the determinant is already a
single nonzero monomial for a full-rank subset. This makes
the panels compatible with the rank-drop ladder below, but
does not reduce its number of false survivors.
[pcc:unverified]

The low-degree complement also gives a **deterministic
prime-field panel family**. For every `J subset [K]` with
`|J|<=g-1`, use the sign panel that is `-1` at indices in
`J` and `+1` elsewhere. There are

`t_det=sum_(j=0)^(g-1) binom(K,j)=O_g(K^(g-1))`

panels, polylogarithmic in `p` for fixed genus. For a
candidate `S`, set `x_i=(1-sigma_i)/2` for `i in S`.
The complemented polynomial above has degree at most
`g-1` in the Boolean `x_i`. Its coefficient at a monomial
`x_U`, `|U|<=g-1`, is a finite difference of its values
at `x=1_J` for `J subset U`. Thus if all panels with
`|J|<=g-1` vanished, every coefficient would vanish,
contradicting `rank E_S=d`. Rank-deficient subsets vanish
in every panel. The joint test therefore classifies **all**
subsets and target classes exactly, without random weights
or an extension field, using `p^o(1)` charged setup and
supplied-subset work. [pcc:unverified]

This deterministic family is a poor compressed search state:
it includes the all-plus panel and every singleton flip.
For an implicit sum `S`, subtracting the all-plus matrix
from singleton panel `i` gives
`-2*1_(i in S)*e_i*e_i^T`. The evaluation row is nonzero
because `L` is basepoint-free, so the collection explicitly
reveals every support bit. The `O_g(log p)` random dense
panel family above avoids this particular singleton
readout, but neither family supplies a subset search or
empty-case certificate. [pcc:unverified]

This trades one constant-degree extension-field panel for
polylogarithmically many binary panels over the prime field. Their states
remain additive, but the combined state has `t*D`
prime-field coordinates. Small signs do not make the
evaluation coordinates small integers, and a literal
full-state Wagner match is even larger. A useful follow-on
would need a signed-panel filter that retains the planted
singular subset while discarding enough partial sums, with
all panel preparation and empty-case work charged. The
classifier alone does not supply such a filter.
[pcc:unverified]

The **effective additive matrix space is only linear in `m`**.
For `m>=2g+1`, normal generation makes the section-product map
`Sym^2 H^0(L) -> H^0(L^2)` surjective. Its dual sends evaluation
at `P_i` for `L^2` to `e_i*e_i^T`. Since `K>2m` distinct
evaluation points make `H^0(L^2) -> F_p^K` injective, these
rank-one matrices span a space of dimension exactly

`D=h^0(L^2)=2m-g+1=2d+g-1`.

Choose an `F_p` basis `B_1,...,B_D` of that span and express
`e_i*e_i^T=sum_a v_(i,a)*B_a`. The candidate state becomes the
literal additive vector

`z(S)=sum_(i in S) omega_i*v_i in F_Q^D`,

and the target condition is the degree-`d` hypersurface
`Delta(z)=det(sum_a z_a*B_a)=0`. Basis construction by ordinary
linear algebra in the supplied `K` matrices costs `p^o(1)`;
the curve's Schur-square compression is **exact** for this
diagonal rank-one lift. The earlier `Theta(d^2)` ambient-matrix
count was incorrect for this curve-evaluation family.
[pcc:unverified]

This is a randomized reduction to **singular rank-one matrix
subset sum**, not a search algorithm. A literal Wagner match
on all `D` additive coordinates would treat a group of size
`Q^D=p^((g+1)D)`. With `m=2^a` leaf lists, its ideal direct
leaf length would be `H=(Q^D)^(1/(a+1))`, so
`log_p H=Theta_g(m/log m)->infinity`: full-vector matching
fails the `p^o(1)` budget. Every nontrivial exact `F_p`-linear
quotient has index at least `p`; at `H=p^o(1)` entries per
leaf, even `H^2` candidate pair sums have expected
`H^2/p=p^(-1+o(1))` hits in a precommitted uniform
one-coordinate bucket. More precisely, for a fixed
`F_p`-linear coordinate `phi:F_Q^D -> F_p` chosen before
the random weights, `phi(z(S))` is uniform in `F_p` whenever
at least one coefficient map
`omega_i |-> phi(omega_i*v_i)` for `i in S` is nonzero.
The same holds for sums of disjoint candidate subsets; then
linearity of expectation gives `H^2/p` bucket hits even
when the pair events are dependent. Coordinates that
annihilate every summand give a vacuous bucket. This
screen concerns precommitted exact linear buckets and
lists, not adaptive predicates using the observed weights.
Bit-level or determinant-aware filtrations are outside it.
The compact zero test still does not identify one of
`binom(K,m)=p^(g+o(1))` subsets or certify an empty target
in `p^o(1)` total work. The remaining
lead is an algorithm for the Boolean weight-`m` equation

`det(sum_i xi_i*omega_i*e_i*e_i^T)=0,
 xi_i in {0,1}, sum_i xi_i=m`,

on this promised curve-evaluation family, including no-solution
certification. A `K^(O(1))*2^(O(m))` positive-and-empty solver
would cost `p^o(1)` at the stated schedule. Constructing the
determinant circuit or evaluating one Boolean assignment does
not provide that solver. [pcc:unverified]

An **implicit singular-sum output** still permits cheap witness
extraction. For a regular witness `S`, suppose
`rank E_S=d-1`. Factor `E_S=A*B` with `A` of full column
rank `d-1` and `B` of full row rank `d-1`. Then

`G(S)=B^T*(A^T diag(omega_i) A)*B`.

The middle `(d-1) x (d-1)` determinant is a nonzero
degree-`d-1` polynomial in the weights by Cauchy--Binet.
With probability at least `1-(d-1)/Q`, it is invertible;
then `rank G(S)=d-1` and `ker G(S)=ker E_S`. From the
matrix sum `z(S)` alone, reconstruct `G`, compute its one-line
kernel section `s`, and scan the `K` evaluation rows for
zeros. Since `s` has divisor degree `m` and already vanishes
at the `m` distinct points of `S`, the scan returns exactly
`S`. This takes `d^(O(1))+O(Kd)=p^o(1)` operations, followed
by direct Jacobian verification. A false singular matrix is
rejected if the scan and class check fail. Thus a future
implicit list-merger need not retain a subset decomposition
for its **successful output**, provided it really reaches an
`m`-subset sum on `Delta=0`. It still must find such a sum
and certify empty targets within the total budget.
[pcc:unverified]

The compressed determinant has an exact **kernel-incidence
resolution**. Put `V=H^0(L)`, `W=H^0(L^2)`, and identify the
`D`-dimensional additive state with `W^*` through the dual of
section multiplication. For `z in W^*`, its matrix is the
bilinear form `G_z(u,v)=z(u*v)` on `V`. For nonzero `s in V`,
multiplication `s*:V -> W` is injective because the curve is
integral. Hence

`A_s={z in W^*: G_z(s,-)=0}=(s*V)^perp`

is linear of codimension `d` and dimension `D-d=m`. Over an
algebraic closure, the incidence variety

`I={([s],[z]) in P(V) x P(W^*): z in A_s}`

is a projective bundle with fiber `P^(m-1)` over `P^(d-1)`.
It has dimension `D-2`, and its image is exactly the
projective hypersurface `Delta(z)=0`. The image is
irreducible. It contains a corank-one point: take `d-1`
independent evaluation rows and sum their outer products
with unit coefficients. At any corank-one point with kernel
`[s]`, the determinant derivative is a nonzero scalar times

`d Delta_z(delta z)=delta z(s^2)`.

Since `s^2` is nonzero, `Delta` is geometrically irreducible
and reduced. The map from `I` is one-to-one over the
corank-one open set, and the Gauss normal there is `[s^2]`
in `P(W)`. This argument works in every characteristic.
[pcc:unverified]

For a true witness `S`, its weighted state lies in `A_s`
for the vanishing section `s`. The global random-panel
guarantee above makes the union of fibers an exact classifier
on all size-`m` subsets with high probability. Directly
enumerating the `(p^d-1)/(p-1)=p^(d-1+o(1))` rational
kernel lines exceeds the `p^o(1)` budget. Irreducibility
also prevents factoring this determinant into lower-degree
hypersurface tests. These facts do not rule out a circuit
that searches the union implicitly. [pcc:unverified]

Ten **new-to-this-investigation solver leads** follow from
this resolution. These are proposals, not speedup or
literature-priority claims. [pcc:unverified]

1. **Implicit fiber join.** Split `m` choices into two
   colored halves and encode partial sums by circuits. Meet
   their sumset with the union of `A_s` without enumerating
   the `p^(g/2+o(1))` half-supports; bound positive and empty
   costs. [pcc:unverified]
2. **Gauss-normal locator.** Extract an approximate `[s^2]`
   from partial sums and filter merges. The exact gradient
   vanishes below size `d-1` and reproduces the high-derivative
   locator at size `d-1`, as screened below. A useful variant
   needs a collective or perturbed normal computable earlier,
   with proven witness retention at every level.
3. **Shared contraction transform.** Batch the maps
   `z |-> z(s*V)` over kernel sections via the multiplication
   tensor. Cover relevant kernel lines in `p^o(1)` total
   work, rather than speeding up one known-fiber test.
4. **Kernel-family elimination.** Parametrize pencils or
   other low-degree families of `[s]`, eliminate their
   parameters from `z(s*V)=0`, and prove `p^o(1)` such
   families retain a constant fraction of witnesses.
5. **Critical-support equations.** At a regular witness,
   differentiation with respect to Boolean coefficient
   `xi_i` gives a scalar multiple of
   `omega_i*s(P_i)^2`, zero on selected indices. Solve these
   equations jointly with weight `m`, accounting for
   elimination degree and empty certification.
6. **Determinant-aware additive sieve.** Apply a product tree
   and a compressed character transform to the weight-`m`
   sum distribution. Bound all transform states by `p^o(1)`;
   the full transform over `F_Q^D` is too large.
7. **Restricted-weight panel.** The signed-panel construction
   above gives a simultaneous classifier with `O_g(log p)`
   random binary panels, or a deterministic polylogarithmic
   family that exposes the support. Find a merge rule that
   uses the binary alphabet without materializing the full
   `t*D`-coordinate state; small signs alone do not control
   field carries.
8. **Secant-geometry search.** Intersect the join of partial
   sums of evaluation functionals with `Delta=0` using an
   output-sensitive algorithm. Include empty intersections
   and every intermediate representation cost.
9. **Low-corank avoidance certificate.** Derive a compact
   algebraic certificate that all Boolean weight-`m` sums
   avoid `Delta=0` on an empty target. Bound its degree and
   verification size by `p^o(1)`.
10. **Target-family reuse.** Transport the multiplication
    tensor and an incidence solver across target bundles.
    Charge reusable setup once; a table per Jacobian class
    costs `p^(g+o(1))`.

Lead 1 has the first decisive obligation: represent partial
sumsets compactly while supporting intersection with the
*union* of kernel fibers, including an empty-case certificate.
The incidence theorem gives the union, not that algorithm.
[pcc:unverified]

There is a sharper **first nontrivial search frontier**. A
weighted sum of fewer than `d` rank-one evaluation matrices
is always singular, so determinant tests below size `d`
cannot select a witness prefix. Suppose a size-`m` witness
has `rank E_S=d-1`. Choose `d-1` independent rows from it
and one further row in `S`. Their `d`-subset `A` has
`rank E_A=d-1` and the same one-line kernel as `E_S`.
Conversely, from *any* such `d`-subset `A`, compute its
kernel section and scan all `K` points. If it vanishes at
exactly `m` sampled points, those points form a target
representation; otherwise discard the seed. The scan and
Jacobian check are `p^o(1)` for each supplied seed.
The determinant panel also classifies all size-`d`
subsets simultaneously with high probability: at this
schedule `binom(K,d)=p^(g+o(1))`, so the same
`binom(K,d)*d/Q=p^(-1+o(1))` union bound applies.
Directly finding a useful seed among the
`binom(K,d)=p^(g+o(1))` possibilities still fails the
target exponent. The precise new task is to find one
dependent `d`-subset with an `m`-zero kernel, or certify
none, without scanning that frontier. [pcc:unverified]

The Gauss-normal lead has a precise **early-gradient limit**.
For any subset `A` of fewer than `d-1` points,
`rank G(z(A))<=|A|<=d-2`, so its adjugate and every first
derivative of `Delta` vanish. At `|A|=d-1`, if the evaluation
rows are independent and their weights are nonzero, then
`rank G(z(A))=d-1`; the Gauss normal is `[s_A^2]` for the
unique section vanishing at `A`. The rank-one update formula
then reads, up to a nonzero scalar,

`Delta(z(A)+omega_j*v_j)=omega_j*s_A(P_j)^2`.

Thus scanning the normal over the other base points is
exactly the sparse high-derivative locator developed below:
it must find `g` further zeros to make a full witness. The
normal is informative only after a near-full prefix has
already been selected, and there are
`binom(K,d-1)=p^(g+o(1))` such prefixes. An exact first
derivative of the unperturbed partial matrix does not
implement an earlier Wagner filter. This leaves collective
normals, structured perturbations and nonlinear filters
outside the screen. [pcc:unverified]

More generally the **first nonzero local Hasse jet is a
residual determinant**. Take `r<d` independent evaluation
rows in `A`, with all their weights nonzero, and put
`U=ker E_A=H^0(L(-A))`, of dimension `d-r`. Choose a
complement of `U` on which `G(z(A))` is nondegenerate.
In the resulting block basis, for any perturbation
`eta in W^*`, determinant expansion gives

`Delta(z(A)+t*eta)
 =t^(d-r)*c_A*det(G_eta|U)+O(t^(d-r+1))`,

with `c_A != 0`. The projected evaluation rows outside
`A` span `U^*`, so some `eta` makes this leading
determinant nonzero. Hence the multiplicity of `Delta`
at `z(A)` is **exactly** `d-r`; every lower Hasse jet
vanishes. For an additional subset `B`,

`rank E_(A union B)<d
  iff rank((E_j|U)_(j in B))<d-r`.

The suffix rank test is again an AG evaluation problem,
now for `L(-A)` of degree `m-r` and dimension `d-r`.
Its gap `(m-r)-(d-r)=g-1` has not changed. Thus merely
computing the first available Hasse jet replaces the
original determinant by a smaller one with the same
genus defect; it does not solve the search or empty case.
In the planted unique model, a precommitted `r`-prefix
lies in the witness with probability
`binom(m,r)/binom(K,r)`. For `r=c*m` with fixed
`0<c<1`, this is `p^(-c*g+o(1))`; shrinking the jet
degree by a fixed fraction through target-blind prefix
trials therefore costs a positive exponent. A
target-conditioned prefix selector or collective jet
calculation is not covered. [pcc:unverified]

The existing Brill--Noether rank-band count below shows why
finding an *arbitrary* dependent seed is too weak. For a
uniform target class and a fixed distinct base, let `X_d`
count dependent `d`-subsets, `X_m` count full witnesses, and
`Y_d` count rank-`d-1` seeds whose kernel scan returns a full
witness. Since `L(-A)` has degree `g-1` for `|A|=d`,

`E[X_d]=binom(K,d)*#W_(g-1)(F_p)/N
        =p^(g-1+o(1))`,
`E[X_m]=binom(K,m)/N=p^o(1)`.

Every full witness has `d-1` independent rows. Extending
one such row basis by any of its remaining `g` rows gives
`g` distinct good seeds. Conversely, a good seed has a
unique kernel section and therefore belongs to only one
full witness. Consequently, target by target,

`g*X_m <= Y_d <= binom(m,d)*X_m`.

If a seed is chosen uniformly from all dependent-seed
incidences across uniform targets, its chance of being good
is the ratio `E[Y_d]/E[X_d]`. The bounds above put it between
`g*binom(K,m)/(binom(K,d)*#W_(g-1))` and

`binom(m,d)*binom(K,m)/(binom(K,d)*#W_(g-1))
 =binom(K-d,g-1)/#W_(g-1)
 =p^(-(g-1)+o(1))`.

The lower bound has the same `p` exponent because
`binom(m,d)=p^o(1)`. Thus an incidence-uniform dependent-seed
oracle still needs `p^(g-1-o(1))` outputs for a constant
chance of a useful seed, even if each output is free. This
generalizes the exact genus-two adjacent-layer calculation
below. It does **not** screen a target-conditioned oracle
biased toward the exceptionally extendable seeds.
[pcc:unverified]

The false-seed burden also holds **on random positive unique
instances**, not only in the incidence average. Work in the
independent-point version of the thinned model, conditional on
a typical kept size `K` with `K/m^2 -> infinity` and
`binom(K,m)/N=1/2+o(1)`. Plant a witness `S` of size `m`, set
`T=sum_(i in S)[P_i-P_0]`, and condition on its point values.
The other `M=K-m` point values remain independent uniform
curve points. Let `Z` count dependent `d`-subsets drawn
**entirely outside** `S`. Put

`b=binom(M,d)=p^(g+o(1))`,
`theta=#W_(g-1)(F_p)/N=p^(-1+o(1))`.

For a sum of `k>=2g+2` independent curve points, the
character bound at the start of this note gives pointwise
relative error `O_g(N*delta^k)=O_g(1/p)` from uniform on
`J`. Hence every outside `d`-subset is dependent with
probability `theta*(1+O_g(1/p))`, uniformly in the planted
witness and its target, and

`E[Z | S,P_S]=b*theta*(1+O_g(1/p))
             =p^(g-1+o(1))`.

For two outside `d`-subsets with `k` points unique to each,
condition on their common point sum. If `k>=2g+2`, their
remaining sums are independent and each hits a translate of
`W_(g-1)` with probability `theta*(1+O_g(1/p))`. Their joint
hit probability is `theta^2*(1+O_g(1/p))`. For
`1<=k<=2g+1`, the joint probability is at most
`theta*(1+O_g(1/p))`; there are at most

`b*sum_(k=1)^(2g+1) binom(d,k)*binom(M-d,k)
 =b*p^o(1)`

such ordered pairs. Including the diagonal gives

`E[Z^2 | S,P_S]
 <=b^2*theta^2*(1+O_g(1/p))+b*theta*p^o(1)`.

Because `b*theta=p^(g-1+o(1)) -> infinity` for every
fixed `g>=2`, the relative variance tends to zero.
Therefore `Z=(1+o_p(1))*b*theta` conditional on any planted
witness values. In particular, with probability `1-o(1)` a
planted positive target has at least `p^(g-1-o(1))`
dependent seeds disjoint from its witness. On the event of
a unique full witness, at most `binom(m,d)=p^o(1)` dependent
seeds can be good, so a uniform dependent-seed draw has
success probability at most `p^(-(g-1)+o(1))` on that
instance. [pcc:unverified]

The same second-moment argument covers the entire **proper
rank-drop ladder**. For each fixed `0<=a<=g-2`, let
`s_a=d+a=m-(g-1-a)` and let `Z_a` count dependent
`s_a`-subsets entirely outside the planted witness. Their
residual line bundles have degree `g-1-a`, so put

`b_a=binom(M,s_a)=p^(g+o(1))`,
`theta_a=#W_(g-1-a)(F_p)/N=p^(-(a+1)+o(1))`.

Pointwise mixing gives
`E[Z_a | S,P_S]=b_a*theta_a*(1+O_g(1/p))
 =p^(g-1-a+o(1))`.
For pairs with at least `2g+2` indices unique to each,
the joint probability is
`theta_a^2*(1+O_g(1/p))`; all closer pairs and the
diagonal contribute at most `b_a*theta_a*p^o(1)` to
the second moment, by the same overlap count above.
Since `b_a*theta_a -> infinity`, Chebyshev and a union
bound over the fixed `g-1` levels give, simultaneously,

`Z_a=(1+o_p(1))*b_a*theta_a
    =p^(g-1-a+o_p(1)) for 0<=a<=g-2`

on planted instances, and, by the planted-law transfer
below, likewise after conditioning on a unique
uniform-target witness. In particular the
penultimate size `m-1` still has `p^(1+o_p(1))`
rank-deficient subsets disjoint from the witness. At the
final size `m`, the corresponding mean is only `Theta(1)`,
so this concentration argument stops exactly at the
witness layer. Explicitly processing every survivor of
any proper rank-drop layer cannot be a `p^o(1)` solver.
A collective jump to the final layer remains open.
[pcc:unverified]

Finally, the planted law has density `X_m/E[X_m]` relative
to the independent-base/uniform-target law, as used in the
group-only oracle screen above. On `X_m=1` this density is
constant, so the two laws **conditioned on uniqueness** are
identical. The earlier second-moment bound gives uniqueness
probability bounded below under both laws. Conditioning the
`o(1)` failure probability above on uniqueness therefore
preserves `o(1)`. The false-seed statement holds with high
probability for a uniform target conditioned to have one
witness on a random kept base. It still does not rule out a
target-conditioned algorithm that selects the rare good
seeds by their coordinate structure. [pcc:unverified]

The penultimate residual-point map does **not** collapse
these survivors into a small explicit list. Set `s=m-1`,
`b=binom(M,s)`, and `theta=#C(F_p)/N=n/N`. Every dependent
outside `s`-subset `A` has a unique rational residual point
`R_A` with `L(-A)~=O(R_A)`. The ladder estimate gives

`Z_(g-2)=(1+o_p(1))*b*n/N`,
`b/N=(1/2+o(1))*m/(K-m+1)=o(1)`,

so `Z_(g-2)=Theta(p*m/K)=p^(1-o(1))` in the planted
model. To bound repeated residual points, count ordered
distinct pairs `A,B` with `R_A=R_B`. If their unique
parts each have length `k>=2g+2`, condition on their
common point sum. The two remaining sums are independent
and pointwise `1+O_g(1/p)` uniform, so the pair probability
is at most `n*(1+O_g(1/p))/N^2`. If
`1<=k<=2g+1`, condition first on the two unique sums.
Equality of the residual points forces those sums to be
equal, with probability `c_k=O_g(1/p)` by the collision
bound above. The much longer common sum is then
pointwise near uniform, so the pair probability is at
most `O_g(n/(N*p))`. There are `b^2` pairs in the first
bound and only `b*p^o(1)` in the second. Thus the expected
number of ordered collisions, conditional on the planted
witness values, is at most

`b^2*n/N^2*(1+O_g(1/p))
 + b*p^o(1)*n/(N*p)
 =o(b*n/N)`,

because `b/N=o(1)`. Markov together with the concentration
of `Z_(g-2)` shows that `(1+o_p(1))*b*n/N` **distinct**
residual points occur. Conditioning on a unique witness
preserves this statement by the planted-law transfer above.
Consequently explicitly listing the penultimate residual
points costs `p^(1-o(1))` output work, even though their
classes arise from one compact target-conditioned code.
A circuit for their aggregate cycle or a shared membership
test against the sampled base could still be short; its
construction, evaluation at all base points, and empty-case
certificate are the concrete symbolic-elimination gates.
[pcc:unverified]

The output-size screen leaves a precise **leave-one-out
residual norm oracle**. Fix a computable injection
`tau:C(F_p) -> F_(p^c)` for constant `c=O_g(1)`, for
example by encoding normalized projective coordinates in a
fixed-degree extension; this field is only a point-label
container. For a subset `H` of the sampled base, define
the formal product

`F_(T,H)(Z)=prod_(A subset H, |A|=m-1,
                     L_T(-A) effective of degree 1)
                 (Z-tau(R_A))`,

where `R_A` is the unique rational residual point and an
empty product is one. Its degree may be `p^(1-o(1))` even
on a unique positive input, so constructing its expanded
coefficients fails the work bound. Suppose instead that an
algorithm returns **only**
`F_(T,H)(tau(P))`, equivalently its residue modulo
`Z-tau(P)`, in `p^o(1)` total work for every queried
`H` and rational `P` outside `H`. Then its answer is zero
exactly when some `(m-1)`-subset of `H` completes with
`P` to a valid distinct `m`-point representation. The
injection makes this equivalence exact, including empty
instances. [pcc:unverified]

For any current base `B`, test each `P_i in B` with
`H=B\{P_i}`. The OR of those `|B|` scalar norm tests is
an exact membership decision for `B`. Starting from a
positive base, delete points one at a time whenever the
decision remains positive; a minimal remaining base is a
single size-`m` witness, which can be checked by Jacobian
arithmetic. The initial decision handles empty targets.
At most `O(K^2)` norm calls and polylogarithmic auxiliary
work preserve a `p^o(1)` bound. This is a **conditional
reduction**, not an implemented inverter: computing the
large product by listing its degree-`p^(1-o(1))`
residual factors, or by constructing a quotient algebra of
that dimension, fails the oracle's own work gate. The
missing operation is a compact, target-conditioned norm
evaluation with a positive-and-empty correctness proof.
[pcc:unverified]

### Ten compact residual-norm leads

These are proposed interfaces for the missing scalar evaluation,
not algorithm or priority claims. Each needs `p^o(1)` total setup,
positive and empty decision, and queries for every restricted base
encountered by deletion. The separate Lean draft PR #58 proves the
finite Boolean support bound for signed panels; it does not build a
norm evaluator or formalize the curve reduction. [pcc:unverified]

1. **Query-divisor norm.** Compute the residual cycle only modulo
   `Z-tau(P)` using small resultants. Bound every intermediate degree;
   constructing the full degree-`p^(1-o(1))` cycle fails the gate.
   [pcc:unverified]
2. **Transposed curve evaluation.** Build a circuit for
   `P |-> F_(T,H)(tau(P))` and answer all deletion queries by
   transposed multipoint evaluation. Its expanded coefficients are
   too numerous; a short arithmetic circuit is the missing theorem.
   [pcc:unverified]
3. **Target-twisted group-algebra coefficient.** In the integral
   group algebra, form
   `prod_(i in H)(1+u[P_i-P_0])`, extract the degree-`m-1`
   coefficient at `T-[P-P_0]`. It counts completions through `P`.
   The full group algebra has `#J(F_p)=p^(g+o(1))` entries;
   a fast single-coefficient query remains open. [pcc:unverified]
4. **Small-prime counts.** Compute that integer completion count
   modulo primes whose product exceeds `binom(K,m-1)`. CRT then
   certifies zero exactly with `O_g(log p)` modulus bits, but each
   modular coefficient computation needs its own subpolynomial
   algorithm. One residue can vanish through cancellation.
   [pcc:unverified]
5. **Constrained high derivative.** Impose `P` in the Hasse or
   Cauchy--Binet circuit before differentiating the other `m-1`
   choices. Seek a bounded-rank operator that finds a completed
   support; testing one derivative still leaves
   `binom(K-1,m-1)=p^(g+o(1))` candidates. [pcc:unverified]
6. **Brill--Noether pushforward.** Push the incidence of
   penultimate subsets and residual points to `C`, and evaluate
   its divisor at `P` through a determinant-of-cohomology circuit.
   Its presentation must stay short although its actual support
   has `p^(1-o(1))` distinct points on typical positive inputs.
   [pcc:unverified]
7. **Fiber transfer matrix.** Sample points in fibers of a
   low-degree map `C -> P^1` and update the residual cycle one
   fiber at a time. Prove subpolynomial transfer width, target
   coverage, and relation rank after forced fiber symmetries.
   [pcc:unverified]
8. **Joint deletion circuit.** Keep all exclusions `B\{P_i}` as
   formal variables and obtain the `K` leave-one-out values by
   automatic differentiation. Saving a polynomial factor in `K`
   helps only if the underlying circuit skips the exponential
   subset expansion. [pcc:unverified]
9. **Character-projected coefficient.** Use a small family of
   Jacobian characters to filter the target coefficient, then
   certify survivors. A `p^o(1)`-size hash of near-uniform subset
   sums still has `p^(g-o(1))` candidates per bucket; a gain
   needs proved curve-specific correlation or a compressed bucket
   decision. [pcc:unverified]
10. **Selected algebraic branch.** Express a residual point as a
    branch of a bounded-degree correspondence and select the
    target-relevant branch at subpolynomial cost. Tracing all
    branches gives only an affine class map by the Albanese screen
    below; branch selection remains unproved. [pcc:unverified]

Lead 3 gives a check on any claimed norm circuit. If
`W_(T,H)(P)` is the number of size-`m-1` subsets of `H`
whose point-class sum is `T-[P-P_0]`, then
`W_(T,H)(P)>0` exactly when `F_(T,H)(tau(P))=0`.
Repeated residual points change the count, not this equivalence.
This is a reformulation, not an evaluator. [pcc:unverified]

### A prime-characteristic coefficient reduction

There is a weaker scalar primitive than the integer count in
lead 3, directly over the prime field. For any indexed subbase
`H` and target `T`, let

`C_m(H,T)=[u^m e_T] prod_(i in H)(1+u e_[P_i-P_0])`

in the group algebra `F_p[J(F_p)]`. This one field element is
the number of size-`m` representations of `T` in `H`, reduced
modulo `p`. An explicit group-algebra array has
`N=p^(g+o(1))` positions, so the product's short factor
list does not by itself compute this coefficient in `p^o(1)`
work. Assume, conditionally, an oracle that does compute it
for every supplied `H,T` with `p^o(1)` total work, including
all preprocessing. No such oracle is known. The same argument
works over any coefficient field `F_ell`; `ell=2` gives the
one-bit parity variant. Choosing `ell=p` keeps arithmetic in
the curve's prime field. [pcc:unverified]

There is also a clean exact-certificate variant: set
`M=binom(K,m)` and use coefficients modulo the integer
`M+1`, or choose an auxiliary prime `ell>M` and work in
`F_ell[J(F_p)]`. Every representation count lies in
`[0,M]`, so one coefficient on the full subbase is zero
exactly on an empty instance; greedy deletion needs at most
`K+1` exact coefficient calls. The modulus has
`O_g(log p)` bits, and an `ell` in `(M,2M)` exists by
Bertrand's bound. This removes masking error **conditional on
a coefficient evaluator**; it does not construct that
evaluator. Passing to an extension of `F_p` would not help
with integer counts divisible by `p`, because its
characteristic is still `p`. [pcc:unverified]

A possible way to make the **prime-characteristic** coefficient
an exact decision test on typical random bases is a uniform
multiplicity cap. Write `X_B(T)` for the number of size-`m`
representations of `T` on base `B`. If, for one fixed integer
`r>g`, the random-base/uniform-target factorial moment obeyed

`E_(B,T)[(X_B(T))_r]=p^o(1)`,

then Markov and `N=p^(g+o(1))` would give

`Pr_B(max_T X_B(T)>=p)
 <= N*p^o(1)/(p)_r=p^(g-r+o(1))=o(1)`.

On such a base every subbase also has fewer than `p`
witnesses at every target, so one `F_p` coefficient per
deletion would decide membership exactly. The existing
pair-collision calculation controls only `r=2`, too weak
for this union bound when `g>=2`. The pattern-rank argument
below reaches every fixed `r` under the polylogarithmic-base
schedule, including `r=g+1`. [pcc:unverified]

### All fixed witness-count moments from pattern rank

The high-moment cap above in fact has a fixed-genus route for
**every fixed** `r`, both hyperelliptic and non-hyperelliptic.
Work with `K` independent uniform curve points, with
`m=o(log p)`, `K=p^o(1)`, and `M=binom(K,m)=O(N)`.
A `k`-fold sum of independent sampled point classes is
pointwise `(1+O_g(p^(-1)))/N`-uniform whenever
`k>=h=2g+2`: the curve-character bound gives
`1/N+O_g(p^(-k/2))`. This is a pointwise threshold,
stronger than the pair-collision threshold. [pcc:unverified]

Fix an ordered `r`-tuple of distinct size-`m` subsets
`S_1,...,S_r`. Partition the sampled indices by their
nonzero membership patterns `v in {0,1}^r`, and let `n_v`
be each cell size. Call a pattern large when `n_v>=h`.
The small cells contain together at most
`H=(2^r-1)*(h-1)=O_(g,r)(1)` indices. Let `q` be the rank
over `Q` of the large pattern vectors, and select `q`
independent large vectors `v_1,...,v_q`. Their cell sums
`Y_1,...,Y_q` are independent and each pointwise at most
`(1+O_g(p^(-1)))/N`. Conditional on all other cells, the
`r` subset sums are an affine image of these `q` variables
under the integer `r x q` matrix with columns `v_j`.
[pcc:unverified]

Some `q x q` minor of that matrix has nonzero integer
determinant `D`, with `|D|<=r!`. Its kernel on
`J(F_p)^q` is contained in `J(F_p)[D]^q` by the adjugate
identity and hence has at most `|D|^(2gq)=O_(g,r)(1)`
elements. Thus for any fixed target `T`, the probability
that all `r` subset sums equal `T` is at most
`O_(g,r)(N^(-q))`. This remains true when `T` is uniform.
If `q=0`, all subset indices lie in the `H` small cells,
impossible for `m>H`; hence only `1<=q<=r` occurs
asymptotically. [pcc:unverified]

For example, the three pair-only patterns
`(1,1,0),(1,0,1),(0,1,1)` have full rank three and
determinant `-2`. Their map can have a two-torsion kernel,
but its size is at most `2^(2g)`, independent of `p`.
[pcc:unverified]

There are at most `M^q*p^o(1)` such `r`-tuples of rank
`q`. Indeed choose `q` subset rows whose coordinate
projection is injective on the span of the large patterns;
there are at most `binom(r,q)*M^q` choices. Every large
pattern has a one in at least one chosen row, so all its
indices lie in the union of those `q` subsets, of size at
most `q*m`. Each of the remaining `r-q` subsets may use
at most `H` indices outside that union; it has at most
`2^(q*m)*sum_(j=0)^H binom(K,j)=p^o(1)` possible
completions because `r,g` are fixed, `m=o(log p)`, and
`K=p^o(1)`. Summing over the finitely many choices of
selected rows preserves this bound. [pcc:unverified]

More explicitly, put
`A_(q)=2^(q*m)*sum_(j=0)^H binom(K,j)` and
`beta=1+N*delta^h=1+O_g(p^(-1))`. For `p>r!`,
the same count and the torsion bound give the finite
upper estimate

`E_(B,T)[(X_B(T))_r]
 <=sum_(q=1)^r binom(r,q)*M^q*A_(q)^(r-q)
                  *(r!)^(2gq)*(beta/N)^q`.

The bound deliberately overcounts tuples with several valid
choices of row basis. For every fixed `r,g`, each `A_(q)`
is `p^o(1)` under the stated schedule. This formula makes
the dependence on the membership-pattern threshold and the
finite torsion kernel explicit. [pcc:unverified]

Summing the probability bound over these tuples gives the
fixed-`r` factorial-moment estimate

`E_(B,T)[(X_B(T))_r]
 <= sum_(q=1)^r O_(g,r)(M^q/N^q)*p^o(1)
 =p^o(1)`

whenever `M/N=O(1)`. The per-tuple probability bound is
uniform in the prescribed target, so the same estimate
holds for `sup_T E_B[(X_B(T))_r]`. Take `r=g+1` in the
earlier Markov bound to obtain, conditional on a typical
retained `K`,

`Pr_B(exists T: X_B(T)>=p)=p^(-1+o(1))`.

For any fixed `A>0`, choosing a fixed integer `r>g+A`
in the same estimate strengthens this to
`p^(-A+o(1))` conditional on an observed `K` with
`M/N=O(1)`. The Weil bound lets setup check this by a
fixed cap `M<=C*p^g`, without computing `N` exactly.
A setup can reject and resample atypical
retained counts or repeated sampled points, both directly
checkable, with expected `p^o(1)` work under the schedule.
The remaining high-multiplicity event is not directly
certified, but its probability can be made smaller than any
chosen inverse power of `p` before `p^o(1)` later calls.
[pcc:unverified]

More generally, for any fixed `epsilon>0`, choose a fixed
integer `r>g/epsilon`. The same Markov argument gives

`Pr_B(max_T X_B(T)>=p^epsilon)
 <=p^(g-epsilon*r+o(1))=o(1)`.

Thus the maximum target multiplicity is `p^o_p(1)` on a
random base, in the sense of every fixed positive exponent.
This does not provide an explicit uniform subpolynomial cap
with a specified failure rate while `r` grows with `p`.
[pcc:unverified]

The thinning count is typical with probability `1-o(1)`
under the explicit schedule. Conditioning the iid sampled
base to have distinct points also costs only `o(1)`.
Consequently a typical random fixed-genus base has fewer
than `p` representations for **every** target, and so do
all its subbases. A hypothetical `p^o(1)` evaluator of the
single coefficient in `F_p[J(F_p)]` would then give exact
positive/empty decisions and greedy witness extraction on
that typical base without masks or an auxiliary modulus.
The moment estimate is a prose derivation; it does not
construct the coefficient evaluator, an empty certificate
for every possible base, or a DLP algorithm. [pcc:unverified]

For fixed base `B` of `K` indexed points define the weighted
polynomial over `F_p`

`Q_(B,T)(x)=sum_(S subset B, |S|=m, sum S=T) prod_(i in S)x_i`.

Its monomials are distinct, so `Q_(B,T)` is nonzero exactly
when a representation exists. Setting `x_i=1` on `H` and
zero elsewhere gives `C_m(H,T)`. The finite Boolean cube
support lemma, whose recursive polynomial version is checked
by `CryptoLean.BooleanCubeSupport.support_bound` in draft
crypto-lean PR #58, gives

`Pr_mask(C_m(B intersect mask,T)!=0)>=2^(-m)`

for every positive `B,T`. The bound is tight for a unique
witness: its monomial is seen only when all its `m` indices
are retained. This statement uses Boolean **subset masking**;
it does not claim that the signed determinant panel computes
the group-algebra coefficient. For the optional parity variant,
there is no field homomorphism `F_p -> F_2` for odd `p`.
[pcc:unverified]

On targets with exactly one witness, masking is unnecessary:
`C_m(B,T)=1`, and the modular count on every deletion equals
exact membership because no second witness can appear. The
promise-preserving deletion argument above recovers that
witness with `K+1` coefficient calls. The random-base moment bound
gives a fixed thinned base with a constant fraction of unique
targets, enough for a conditional relation oracle that may
skip other targets. The stronger pattern-rank moment bound
above makes the `F_p` coefficient an exact membership test on
**all** targets and subbases of a typical random base, still
conditional on computing the coefficient. On an arbitrary
base, zero modular count is not an empty certificate when
the witness count is divisible by the coefficient
characteristic.
[pcc:unverified]

The fixed-target supply bound also gives a **conditional
Las Vegas witness finder** without an empty certificate for
each sampled base. Given any prescribed `T`, independently
sample and thin bases under the `lambda_0=1/2` schedule.
For each base, query the hypothetical `F_p[J(F_p)]`
coefficient oracle on the full base. If it returns zero,
resample. Otherwise run deletion with the same oracle and
verify the final size-`m` subset sum; resample if verification
fails. On the unique-witness event, of probability at least
`1/4-o(1)` for **every fixed target**, the coefficient is
one on the full base, every deletion answer is exact, and
verification succeeds. Hence the number of independent
base trials has bounded expectation and total expected work
would be `p^o(1)` if each oracle call, setup, and failed
trial had that cost. Verification makes emitted witnesses
correct even when modular cancellation affects other trials.
This is only a reduction to the missing oracle; changing
bases between calls cannot by itself close the relation
system for discrete logarithms. [pcc:unverified]

The earlier prime-order **group-only** screen applies to
this proposed evaluator. If a `p^o(1)` coefficient oracle
could be implemented using only opaque group operations and
equality, then on a unique-witness base its `K+1` answers
would recover the witness. That contradicts the model's
`p^(-1+o(1))` success upper bound for such work. A viable
coefficient circuit must exploit curve coordinates or other
structure outside that restricted model. This is not a lower
bound on coordinate-aware arithmetic. [pcc:unverified]

Choose `t=ceil(2^m*(K*log 2+log N+c*log p))`
independent uniform masks on the full `K` indices. For any
particular positive pair `(H,T)`, the chance that all masks
give `C_m(H intersect mask,T)=0` is at most
`exp(-t/2^m)`. A union bound over at most `2^K*N`
subbase/target pairs shows that, with probability at least
`1-p^(-c)`, the **same** panel family detects every positive
pair and never reports positive on an empty pair. Replacing
`log N` by a fixed-genus Weil upper bound avoids a Jacobian
order computation. Since `m=O_g(log p/loglog p)` and
`K=O((log p)^2)`, both `t` and `t*K` are `p^o(1)`.
The family need not be certified by enumerating all targets;
the guarantee is over its random construction. [pcc:unverified]

Conditional on that good family and the coefficient oracle,
test `B,T` by OR-ing the nonzero predicates of its `t`
coefficient replies. For a positive base, process each
index `i`: delete it whenever the same
test on the current base without `i` remains positive.
Positivity is monotone under adding indices, so any index
that could not be removed when tested remains essential
after later deletions. The final positive base is therefore
a single size-`m` witness; verify its sum in `J(F_p)`.
This uses at most `(K+1)*t=p^o(1)` coefficient queries and
gives simultaneous positive/empty correctness except for
the `p^(-c)` preprocessing failure event. Empty answers have
no independently checkable certificate on that event.
Thus this is a conditional randomized reduction, **not** a
proved positive/empty inverter or a DLP algorithm.
[pcc:unverified]

A generic deterministic replacement for these masks cannot
follow merely from the degree bound. The vector space of
homogeneous multilinear degree-`m` polynomials in `K` variables
over `F_p` has dimension `binom(K,m)=p^(g+o(1))`.
Evaluation on fewer than that many fixed Boolean masks has a
nonzero kernel polynomial. The simultaneous random-family
argument works because it only needs to hit the at most
`2^K*N` **curve-derived** polynomials for one base; it does
not hit every polynomial in that vector space. This is a
linear-algebra screen on generic deterministic hitting sets,
not on structured curve-specific ones. [pcc:unverified]

The direct **sparse group-algebra DP** already fails before
the full base is processed. Keep the random independent-point
base schedule above, and let `s` be the first prefix length
with `b=binom(s,m)>=p`. Since `binom(K,m)=p^(g+o(1))`
and `g>=2`, such an `s<=K` exists. The inequality
`binom(s,m)<=(e*s/m)^m` and `m=o(log p)` imply
`s/m->infinity`; minimality then gives

`p<=b<p*s/(s-m)=(1+o(1))*p`.

For the `b` size-`m` subsets of this prefix, the expected
number of ordered distinct pairs with the same Jacobian sum,
divided by `b`, is

`sum_(k=1)^m binom(m,k) binom(s-m,k) c_k`.

The terms `k<=g` are `p^(-1+o(1))`, since their binomial
factors are `p^o(1)` and `c_k=O_g(1/p)`. For `k>=g+1`,
the curve-character collision bound gives
`c_k<=(1+o(1))/N`. Vandermonde's identity makes the sum
of the remaining binomial factors at most `b`, so their
contribution is at most `b/N=p^(1-g+o(1))=o(1)`.
Thus the collision count is `o_p(b)`. Every group label
reached by exactly one subset contributes coefficient `1`
over any field, including `F_p`. The number of subsets in
colliding labels is at most the ordered collision count.
Therefore the degree-`m` prefix coefficient has at least
`b-o_p(b)=p^(1+o_p(1))` nonzero group-algebra
positions. Explicitly materializing the sparse dictionary
already costs `p^(1-o(1))` work. The calculation applies to
the predetermined prefix (or a point-independent ordering);
it does not lower-bound a target-specific circuit that
avoids enumerating its support. [pcc:unverified]

### Regular-representation trace versus geometric trace

There is an exact trace expression for the modular target
coefficient, but its ambient space has dimension `N`.
Write `G=J(F_p)`, let `e_g` be the standard basis of the
integral group algebra `Z[G]`, and let `L_F` denote left
multiplication by `F`. For
`F=[u^m]prod_(i in H)(1+u*e_[P_i-P_0])`,

`Tr(L_(e_(-T)*F))=N*[e_T]F`.

Indeed `L_(e_g)` permutes the `N` group-basis vectors and
has trace `N` if `g=0`, zero otherwise. Reducing this
identity modulo `p` recovers the desired `F_p` coefficient
only when `p` does not divide `N`; the identity itself is
integral, and an auxiliary characteristic prime to `N`
also permits division by `N`. Explicitly building this
regular representation
still costs `p^(g+o(1))` states, matching the exact
translation-invariant linear-state barrier above.
[pcc:unverified]

The ordinary cohomology of the **geometric** Jacobian does
not replace those states while preserving the target test.
Translation by any rational class `a` acts trivially on
the usual `ell`-adic cohomology (`ell!=p`) of the
abelian variety. Its Frobenius-twisted Lefschetz number
is therefore independent
of `a`. Concretely, the fixed-point equation for
`Frob composed with translation by a` is
`x-Frob(x)=a`; the Lang isogeny has kernel `J(F_p)` and
each geometric fiber has exactly `N` points. Thus that
Lefschetz trace is `N` for **every** `a`, whereas the
regular-representation trace of translation is
`N*1_(a=0)`. A target-sensitive twisted sheaf or compressed
relative trace is not excluded, but must explain how it
recovers the delta test with `p^o(1)` construction and
evaluation work. [pcc:unverified]

The Lang cover makes the distinction sharper. Put
`lambda=Frob-1:J -> J`, a finite etale isogeny of degree
`N`, and take the direct-image sheaf
`lambda_* Q_ell`. For rational `a`, its geometric stalk is
the `N`-point fiber `lambda^(-1)(a)`. Frobenius acts there
as translation by `a`: if `Frob(x)-x=a`, then
`Frob(x)=x+a`. Its stalk trace is therefore
`N*1_(a=0)`. This **does** implement the delta test
geometrically, but it packages precisely the `N`-state
regular representation in a rank-`N` sheaf. Rank alone is
not an arithmetic-circuit lower bound: a compact geometric
description or a special trace algorithm could avoid
explicitly materializing its stalk. A proposed compressed
trace must also handle the sum over all size-`m` subsets;
testing one already known group element for zero is easy.
[pcc:unverified]

The **individual Lang-preimage route** has a separate, exact
extension-degree cost. If `a in J(F_p)` has prime order `ell`
and `Frob(Q)-Q=a`, then, because `a` is rational,

`Frob^n(Q)=Q+n*a` for every `n>=1`.

Thus `Q` first becomes rational over `F_(p^ell)`; an
explicit extension-field coordinate representation costs
`Omega(ell*log p)` bits. Moreover Frobenius permutes its
`ell`-point orbit as one `ell`-cycle for **every** nonzero
`a in <G>`; the full `N`-point fiber has `N/ell` such
cycles. Its unweighted traces and characteristic
polynomial depend only on `ell`, not on the discrete log
of `a` to base `G`. Recovering that log from the fiber
would require a *marked* nontrivial character eigenspace
or another target-sensitive selector. This screens explicit
preimage materialization and unlabelled orbit spectra,
not a compact implicit fiber circuit or a character-aware
algorithm. [pcc:unverified]

Over a splitting coefficient field of characteristic prime
to `N`, the same regular trace decomposes into the `N`
group characters. Fourier inversion gives
`1_(g=0)=N^(-1)*sum_chi chi(g)`; every character has a
nonzero coefficient in this exact expansion. Hence an exact
**linear** character formula for the delta function on all
group elements uses all `N` characters. This does not rule
out a nonlinear coordinate-aware formula specialized to the
sampled product, nor an approximate character method with
a separately proved error bound. [pcc:unverified]

The direct **independent-character Monte Carlo** estimator
also has a quantitative precision problem. Let `f(x)` be
the nonnegative number of size-`m` subset sums equal to
`x`, so `sum_x f(x)=M=binom(K,m)`, and let
`Z_chi=chi(-T)*sum_x f(x)chi(x)` for a uniform complex
character. Orthogonality and Parseval give exactly

`E Z_chi=f(T),  E |Z_chi|^2=sum_x f(x)^2`.

If `f(T)` is zero or one, then
`Var(Z_chi)=sum_x f(x)^2-f(T)^2>=M-1`.
The average of `t` independent character samples has
root-mean-square error at least `sqrt((M-1)/t)`; achieving
RMS error below `1/2` by this estimator takes
`t>4(M-1)=p^(g+o(1))` on the thinning schedule.
Each character's weighted subset sum is itself a cheap
degree-`m` product coefficient, but unbiased independent
averaging cannot recover a zero/one target count at
subpolynomial total cost. This variance calculation does
not exclude importance sampling, correlated character
queries, nonlinear decoding, or a curve-aware trace.
[pcc:unverified]

### Selector-scheme trace and a Frobenius-orbit screen

The subset coefficient also has an exact finite-scheme
trace formulation with a **compact presentation**. Assume
`K<p`, as in the schedule, and set

`R_m=F_p[z_1,...,z_K]/(z_i^2-z_i (all i), sum_i z_i-m)`.

The Boolean idempotents split this algebra as
`R_m = product_(S subset [K], |S|=m) F_p`; its dimension
is `M=binom(K,m)`. Thus the selector scheme
`X_m=Spec(R_m)` is finite etale, with one rational point
for each allowed subset. The Abel-sum map
`sigma:X_m -> J`, `S |-> sum_(i in S)[P_i-P_0]`,
has a succinct description by Boolean selectors and
successive Jacobian additions. For rational `T`, the
geometric stalk of `sigma_* Q_ell` has one basis vector
per subset summing to `T`. Every such point is rational,
so Frobenius acts as the identity and

`Tr(Frob^n | (sigma_* Q_ell)_T)=f(T)` for every `n>=1`.

Equivalently, the target fiber's zeta function is
`(1-t)^(-f(T))`. This formulation preserves the target
test and has `O(K)` selector equations, but direct finite
algebra or pushforward construction has `M=p^(g+o(1))`
states. Passing to extension fields does not shorten it
through nontrivial Frobenius orbits: all selector points
remain fixed. A compact presentation and a zero- or
one-dimensional **final** target stalk do not establish
a fast way to compute that stalk or certify it empty.
The missing step is a `p^o(1)` target-fiber trace algorithm
on this particular structured map, including setup and
negative instances. [pcc:unverified]

This suggests three precise successor tests. First, seek a
relative trace algorithm for `sigma` that contracts the
Boolean product before constructing its degree-`M`
pushforward, and bound all intermediate ranks. Second,
combine the selector map with the Lang delta sheaf and
prove a trace algorithm whose complexity is tied to a
small target fiber rather than to `M*N`; a compact fiber
description alone does not imply that bound. Third, seek
a product-aware **correlated** character quadrature that
recovers `f(T)` from `p^o(1)` character values on every
queried subbase; it must evade both the exact universal
Fourier-support count and the independent-sample variance
bound above. Each test requires a positive/empty decision
and witnessed positive output under the full end-to-end
work budget. None is yet an algorithm. [pcc:unverified]

The first successor has an immediate **linear-state**
screen at a balanced selector cut. Take
`s=floor(K/2)`, `j=floor(m/2)`, and
`B=binom(s,j)=p^(g/2+o(1))` on the explicit schedule.
For two distinct `j`-subsets of the first `s` independently
sampled curve points, let `k` be the size of either side
of their symmetric difference. The existing curve-sum
collision estimates give `c_k=O_g(1/p)` for `k<=g`
and `c_k<=(1+o(1))/N` for `k>=g+1`. Thus the expected
number of ordered colliding pairs divided by `B` is at
most

`sum_(k=1)^j binom(j,k)binom(s-j,k)c_k`
` <= p^(-1+o(1))+B/N=o(1)`.

With probability `1-o(1)`, at least `(1-o(1))*B`
partial subsets have distinct Jacobian labels. Masking
to any one exact size-`j` subset makes its degree-`j`
group-algebra coefficient the corresponding basis vector
`e_label`. Therefore a linear sketch that answers **all**
target coefficients for **all** these masks by linear
decoding has dimension at least
`p^(g/2+o(1))`. This excludes that explicit family of
universal linear contractions. It does not lower-bound a
nonlinear, target-specific trace algorithm, nor one that
uses only the unmasked full product. [pcc:unverified]

### Exterior-power line-bundle encoding

There is a second exact geometric packaging of the same
target coefficient. Let `A=J^vee` be the dual abelian
variety and let `P_a` be the degree-zero line bundle on
`A` corresponding under the Poincare bundle to
`a in J(F_p)`. The biextension law gives
`P_a tensor P_b ~= P_(a+b)`. Put

`V=direct_sum_(i=1)^K P_[P_i-P_0]`,
`E_m=exterior_power^m V`.

The input bundle `V` has rank `K=p^o(1)`, while

`E_m ~= direct_sum_(S subset [K], |S|=m) P_(sum_(i in S)[P_i-P_0])`

has rank `M=binom(K,m)=p^(g+o(1))`. A degree-zero
line bundle `P_a` has `h^0(A,P_a)=1` if `a=0` and
zero otherwise: a nonzero section of a nontrivial
degree-zero bundle would give a nonzero effective divisor
with zero intersection against an ample divisor power.
Consequently the exact representation count is

`f(T)=h^0(A,E_m tensor P_(-T))`.

In fact `h^i(A,E_m tensor P_(-T))=binom(g,i)*f(T)`:
all cohomology of a nontrivial degree-zero line bundle
on an abelian variety vanishes, while the cohomology of
the trivial bundle has dimensions `binom(g,i)`. Thus
the ordinary Euler characteristic is zero for **every**
target when `g>=1`, even on a unique positive instance.
Numerical Chern classes and Riemann--Roch likewise see
only the rank `M`, since all summands are numerically
trivial. A method based only on these invariants cannot
decide the target coefficient. [pcc:unverified]

Nor can one take the exterior power **after** computing
cohomology. For any nonzero rational class `a`, let
`V=P_a direct_sum P_(-a)`. Every `H^i(A,V)` vanishes,
but `exterior_power^2 V ~= P_0=O_A` has `h^0=1`.
This two-summand control shows exactly where the
cohomology-before-exterior-power shortcut loses a
representation. [pcc:unverified]

The ordinary determinant line of this bundle is also too
coarse. Each `P_a_i` occurs in exactly
`binom(K-1,m-1)` summands of `E_m`, so

`det(E_m tensor P_(-T))`
` ~= P_(binom(K-1,m-1)*sum_i a_i - M*T)`.

It records only the total base sum and `T`, not the
individual size-`m` subset sums. Already at `K=2,m=1`,
two pairs `(a,b)` and `(a+c,b-c)` have the same
determinant line, while their target representation
counts can differ. Thus a determinant-line computation
alone cannot replace individual `H^0` extraction.
[pcc:unverified]

The potentially useful part is the compact `exterior_power^m`
expression: a new algorithm could try to compute its
**individual** `H^0` without expanding `M` summands.
To meet the goal it must handle both `h^0=0` and `h^0>0`
in `p^o(1)` total work and recover a subset from a
positive result. The identity alone supplies neither an
empty certificate nor a fast cohomology computation; the
small dimension of the final `H^0` on a unique target
does not bound intermediate ranks. [pcc:unverified]

Sources checked for this proposed route: the trace and
selector sections immediately above and the local
`crypto-autoresearcher:knowledge/leads/ecdlp/` atlas at
`HEAD` (text search for exterior power, Fourier--Mukai,
Poincare line bundle, cohomology, and line bundle found
no matching lead). The shared `research-kb` executable
was unavailable in this workspace. This search does not
establish literature priority. [pcc:unverified]

### Dual-Frobenius coherent trace

The exterior-power encoding admits a target-sensitive
**coherent Lefschetz trace** over the prime field. Let
`pi:J -> J` be the `p`-Frobenius and
`phi=pi^vee:A -> A` its dual (the Verschiebung on `A`).
Use rigidified Poincare bundles so that
`phi^* P_a ~= P_(pi(a))` compatibly with tensor products.
Every `a in J(F_p)` satisfies `pi(a)=a`, so `phi`
preserves each line-bundle summand of
`E_m tensor P_(-T)`. [pcc:unverified]

The tangent space to `Pic^0(A)=J` is `H^1(A,O_A)`.
The action of `phi^*` there is the differential of its
dual `pi`, hence zero in characteristic `p`. Since
`H^i(A,O_A)=exterior_power^i H^1(A,O_A)`, `phi^*`
acts by zero for every `i>0` and by the identity on
`H^0(A,O_A)`. A nontrivial `P_a` has no cohomology.
Consequently, with compatible rigidifications,

`sum_(i=0)^g (-1)^i Tr(phi^* | H^i(A,E_m tensor P_(-T)))`
` = f(T) mod p`.

This is an exact prime-characteristic version of the
missing modular coefficient, despite the untwisted Euler
characteristic being zero. It remains a **formula**, not
a trace evaluator: computing the cohomology after
expanding `E_m` takes `M=p^(g+o(1))` summands.
[pcc:unverified]

The obvious fixed-point evaluation recovers the earlier
Fourier barrier. The fixed scheme of `phi` is
`H=ker(1-phi)`, the Cartier dual of
`G=ker(1-pi)=J(F_p)`, and has length `N`. If `p` does
not divide `N`, then `H` consists of `N` geometric
points, dual to the `N` group characters. The fiber
action of `phi` on `P_a` at `h in H` is the character
`chi_a(h)`. With `D=det(1-dphi)` nonzero, the
fixed-point formula becomes

`f(T)=D^(-1)*sum_(h in H) chi_(-T)(h)`
`             *[u^m]prod_i(1+u*chi_(a_i)(h))`.

Applying the same formula to `O_A` gives `D=N` in
`F_p`, so this is exactly the `N`-character Fourier
inversion written geometrically. Direct localization
still needs `N=p^(g+o(1))` terms. If `p` divides `N`,
the fixed scheme may be nonreduced and this simple
termwise formula does not apply, although the coherent
trace identity above remains valid modulo `p`. A
coordinate-aware method would need to evaluate the
**aggregate** trace without enumerating its fixed scheme
or expanding the exterior power. [pcc:unverified]

Sources checked for this trace lead: the preceding
regular-trace, selector, and exterior-power sections;
the local `crypto-autoresearcher:knowledge/leads/ecdlp/`
atlas at `HEAD` had no text match for Verschiebung,
dual Frobenius, or Cartier dual. The shared `research-kb`
CLI remained unavailable. This is no claim of novelty.
[pcc:unverified]

### Fixed-scheme coordinate algebra is the group algebra

The compact-quotient-trace proposal can be identified
exactly before attempting an implementation. Since
`G=ker(1-pi)=J(F_p)` is a constant finite etale group
scheme, the fixed scheme
`H=ker(1-phi)` is its Cartier dual. Therefore

`O(H) ~= F_p[G]`

as a Hopf algebra. Under this identification, the
Poincare fiber character `chi_a` is exactly the group
basis element `e_a`, and multiplication satisfies
`chi_a*chi_b=chi_(a+b)`. Thus the compact-coordinate
quotient expression

`chi_(-T)*[u^m]prod_i(1+u*chi_(a_i)) in O(H)`

is the **same group-algebra element** as the earlier
coefficient primitive, expressed in the fixed scheme's
coordinate ring. Passing from an explicit group-basis
presentation to equations for `ker(1-phi)` changes its
representation, not the coefficient task. A fast
coordinate-aware trace algorithm remains possible in
principle, but a quotient-algebra name alone supplies no
complexity bound. [pcc:unverified]

The ordinary algebra trace of multiplication by this
element is `N*f(T)` in `F_p`, by the regular-representation
identity. When `p` divides `N`, this trace is identically
zero for **every** input element of `O(H)`, even if
`f(T)=1`; the dual-Frobenius coherent Lefschetz trace
above is a different, derived fixed-point invariant and
still equals `f(T) mod p`. When `p` does not divide `N`,
dividing the algebra trace by `N` recovers the coefficient,
but an explicit multiplication matrix has size `N`.
[pcc:unverified]

In the cyclic prime-to-`p` control `G=Z/n`, choosing a
generator `Q` identifies `O(H)` with
`F_p[z]/(z^n-1)` and `chi_(dQ)=z^d`. The aggregate trace
then asks for the coefficient of `z^(d_T)` in the
degree-`m` part of `prod_i(1+u*z^(d_i))` modulo
`z^n-1`. The exponents `d_i,d_T` are discrete logs of
the supplied group classes relative to that generator;
assuming them as input would hide the task. Even with
known exponents, the target coefficient is a modular
subset-sum count over `M` candidates. This cyclic control
screens a naive sparse-polynomial implementation, not an
algorithm using Jacobian coordinates directly.
[pcc:unverified]

Sources checked for this quotient-algebra lead: the
preceding group-algebra and dual-Frobenius sections;
the local `crypto-autoresearcher:knowledge/leads/ecdlp/`
atlas at `HEAD` had no text match for quotient-algebra
trace, residue trace, fixed-point trace, or Frobenius
quotient. The shared `research-kb` executable remained
unavailable. No priority conclusion follows.
[pcc:unverified]

### A residue control when the regular trace vanishes

The cyclic `p`-power case shows exactly what a residue
replacement for the zero regular trace must extract.
Let `G=Z/n` with `n=p^e`, choose a generator, and put
`R=F_p[z]/(z^n-1)=F_p[t]/(t^n)` by `t=z-1`.
For `F in R` define

`rho(F)=[t^(n-1)] (1+t)^(-1)*F(1+t)`.

This is the local Grothendieck residue of
`F(z)*dz/(z*(z^n-1))` at `z=1`. On the group basis,
`rho(z^d)=1` for `d=0 mod n` and zero for
`1<=d<n`: for `d>0`, `(1+t)^(d-1)` has degree
below `n-1`; for `d=0`, `(1+t)^(-1)` has top
coefficient `1` because it equals `(1+t)^(n-1)`
in `F_p[t]/(t^n)`. Hence `rho` is
exactly the target-coefficient functional, even though
the regular multiplication trace is identically zero
because `p` divides `n`. [pcc:unverified]

For known discrete-log exponents `d_i,d_T`, applying
`rho` to
`z^(-d_T)*[u^m]prod_i(1+u*z^(d_i))` gives the
size-`m` modular subset-sum count. The product and
each power `z^(d_i)` have short repeated-squaring
circuits, but the displayed residue asks for a Hasse
coefficient of order `n-1>=p-1`. An implementation that
explicitly forms the truncated Taylor vector in `t`
uses at least `n` field entries, outside `p^o(1)` work.
This is **not** a lower bound on circuit-aware high-order
coefficient extraction; it states the exact missing
operation. The cyclic control also assumes the `d_i`
logs, so a Jacobian implementation must obtain its
characters from coordinates without that assumption.
[pcc:unverified]

### Normalized Haar projection across both characteristics

The ordinary trace, the prime-to-`p` character average,
and the cyclic residue are instances of one exact
functional on `R=O(H)=F_p[G]`. Write its group basis as
`e_a`, with `Delta(e_a)=e_a tensor e_a`, and define

`lambda(sum_a c_a*e_a)=c_0`.

It is the unique normalized invariant functional:
`lambda(1)=1` and
`(id tensor lambda)Delta(f)=lambda(f)*1`. Indeed,
invariance on `e_a` forces `lambda(e_a)=0` for every
`a!=0`. The pairing
`(f,g) |-> lambda(f*g)` is nondegenerate in **every**
characteristic, since its matrix on the group basis is
the permutation matrix `1_(a+b=0)`. Thus

`lambda(e_(-T)*[u^m]prod_i(1+u*e_(a_i)))=f(T) mod p`

also when `p` divides `N`. For `p` prime to `N`,
`lambda=Tr(multiplication)/N`; for `p|N`, the ordinary
trace vanishes but `lambda` does not. The preceding
cyclic `p`-power residue realizes this same `lambda` as
a high local Hasse coefficient. [pcc:unverified]

This distinction matters for proposed pointwise
localizations. When `G=Z/p^e`, its dual
`H=mu_(p^e)` has only **one** geometric point over
an algebraic closure, and every basis character `z^d`
evaluates to `1` there. Values at reduced geometric
points alone cannot distinguish `lambda(z^0)=1` from
`lambda(z^1)=0`; nilpotent local data are necessary.
The residue accesses that data at order `p^e-1`.
The precise remaining algorithmic question is whether
the normalized Haar projection of the compact
curve-derived product can be evaluated in `p^o(1)`
total work from Jacobian coordinates, including
subbases and empty cases, without constructing the
rank-`N` coordinate algebra or its high jets. This
reformulation supplies no evaluator by itself.
[pcc:unverified]

Sources checked for this projection lead: the preceding
trace and residue sections; the local
`crypto-autoresearcher:knowledge/leads/ecdlp/` atlas at
`HEAD` had no text match for Haar integral, Reynolds
operator, or identity-weight projection. The shared
`research-kb` executable remained unavailable. No
novelty conclusion follows. [pcc:unverified]

The **proper-principal-minor filtration** of this additive
matrix has no forced early zero at a regular unique witness.
For its `m x d` evaluation submatrix `E_S`, suppose
`rank E_S=d-1`, so its kernel is one line. After an
independent uniform change of section basis over `F_p`, the
kernel vector has every coordinate nonzero with probability
at least `1-d/(p-1)`. In that event every proper subset
`J` of the `d` columns of `E_S` is independent: a dependence
would give a kernel vector supported on `J`. Cauchy--Binet
then makes each nonempty proper principal minor
`det G(S)_(J,J)` a nonzero polynomial of degree `|J|` in
the weights. A union bound over at most `2^d-2=p^o(1)`
such minors shows that, for uniform weights in `F_Q`,

`Pr(some proper principal minor vanishes)
 <= (2^d-2)*d/Q = p^(-g-1+o(1))`.

Consequently the witness matrix has **full determinant zero
and all proper principal minors nonzero** with probability
`1-o(1)` over basis and weights. A nested solver that keeps
only completed candidates with a zero proper principal
minor would discard this witness; ordinary pivot elimination
sees the rank defect only at the final pivot in this basis.
The calculation says
nothing about nonzero minor values, adaptive basis choices,
other Schur-complement invariants, or a full determinant
solver. [pcc:unverified]

For comparison with a standard decoding route, the desired
codeword agrees with the zero received word on exactly `m`
positions and differs on `K-m`. The usual Johnson/Guruswami--Sudan
agreement scale for degree-`m` evaluation codes is
`sqrt(K*m)`, strictly above `m` whenever `K>m`.
On the polylogarithmic-base schedule,
`m/sqrt(K*m)=sqrt(m/K)=Theta_g(1/sqrt(log p*loglog p))`.
The desired word is therefore far outside the ordinary
zero-received-word interpolation radius. A target-dependent
received word or a promise-aware singular-sum solver would be
a genuinely different method. [pcc:unverified]

The **dual canonical-circuit formulation** makes that defect
exact. Let `B=sum_(i=1)^K P_i`, let `L` be the target-conditioned
degree-`m` line bundle, and put `k=K-m`. The dual AG-code
line bundle is `H=K_C+B-L`, of degree `k+2g-2` and
section-space dimension `k+g-1`. Standard residue/evaluation
duality gives a parity-check matrix for the code above by
evaluating `H^0(H)` at the `P_i`, up to nonzero column
scalings. If `A` has `t<k` columns, then `H(-A)` has
degree at least `2g-1`, so Riemann--Roch gives
`h^0(H(-A))=k+g-1-t`: **every** such column set is
independent. At `t=k`, the residual bundle has degree
`2g-2`, and Riemann--Roch gives

`h^0(H(-A))=g-1+h^0(K_C-H+A)`.

The final degree-zero term is one precisely when
`H(-A)~=K_C`, and zero otherwise. Thus the `k` columns
drop rank by exactly one precisely when
`L~=B-A`, meaning the complementary `m` points form the
target representation. This is an exact critical-degree
criterion on every smooth curve, not a decoding algorithm.
The complement identity above shows that searching for this
size-`k` circuit is the same short long-sum inversion problem.
It nevertheless gives a concrete alternative solver target:
detect a canonical-bundle rank drop in a
`(k+g-1) x K` structured parity-check matrix in
`p^o(1)` work, including the no-circuit case, without
enumerating `binom(K,k)=p^(g+o(1))` subsets.
[pcc:unverified]

An **adaptive rank-query shortcut** does not find that circuit
in a simple planted-matroid oracle model. Put
`r=k+g-1` and plant one uniformly random `k`-set `A` as
the only circuit of size at most `r`; assume every other
subset has the generic rank compatible with this circuit.
A query set `S` of size below `k` has rank `|S|`.
For `k<=|S|<=r`, its rank differs from the generic value
only if `A subset S`. For `|S|>r`, rank is already
saturated at `r`, so the answer reveals nothing about `A`.
Before the first informative answer, an adaptive query is
independent of the hidden `A`. Hence `Q` rank queries and a
final guess succeed with probability at most

`(Q*binom(r,k)+1)/binom(K,k)
 = p^(-g+o(1))` when `Q,k=p^o(1)` and
`binom(K,k)=p^(g+o(1))`.

This is a lower bound only for that planted **rank-oracle**
model. Actual AG-code matrices expose field entries and can
have further structured rank anomalies. A useful canonical-
circuit algorithm must exploit that coordinate structure or
an oracle richer than generic subset ranks. [pcc:unverified]

The **Schur-square dimension of a shortened dual code** gives
no earlier signal in the large-base schedule. Shorten the
dual evaluation code at any `t` sampled points `S` and then
puncture those positions. Up to nonzero coordinate scalings,
the resulting code evaluates `H^0(H(-S))` on the other
`K-t` points. For `t<=k-3`, its line-bundle degree is
`k+2g-2-t>=2g+1`. The normal-generation theorem for a
line bundle of degree at least `2g+1` makes
`Sym^2 H^0(H(-S)) -> H^0(2H(-2S))` surjective.
If `K-t>2*deg(H(-S))`, as in the schedules with `K/k->infinity`,
evaluation of that square space is injective. The Schur
square therefore has dimension exactly

`h^0(2H(-2S))=2k+3g-3-2t`,

independent of **which** points were shortened, including
points of a hidden canonical circuit. A locator based only
on these dimensions must get within two shortening steps
of the critical `k`-set before it can see a deviation.
Normal generation gives the same conclusion for every
Schur power `a>=2` satisfying
`a*deg(H(-S))<K-t`: its dimension is
`a*(k+2g-2-t)-g+1`, again independent of `S`.
The field entries and more refined invariants may still
carry information; this is not an AG-code decoding lower
bound. [pcc:unverified]

For **genus two**, the two remaining shortening sizes have
an explicit Schur-square classification. At `t=k-2`, put
`M=H(-S)`, a basepoint-free degree-four line bundle with
`h^0(M)=3`. The multiplication map
`Sym^2 H^0(M) -> H^0(2M)` has six-dimensional source.
Its kernel is the space of conics containing the image of
`C -> P^2` defined by `|M|`. A nonzero such conic forces
the degree-four map to factor as the degree-two
hyperelliptic map followed by a conic embedding; hence
`M~=2H_hyp`, where `H_hyp=K_C` is the degree-two
hyperelliptic pencil. In that case the kernel has dimension
one and the Schur square has dimension five. Otherwise it
has dimension six. At `t=k-1`, `deg M=3` and `h^0(M)=2`;
the three products of two independent pencil sections are
linearly independent, so the Schur square always has
dimension three. These equalities require the remaining
evaluation set to be larger than `2*deg M`, as above.

If `S` is a proper prefix of a **regular witness** at
`t=k-2`, its two omitted witness points `P,Q` satisfy
`M~=K_C(P+Q)`. The five-dimensional exceptional case
would require `P+Q~H_hyp`, i.e. a conjugate fiber.
The oriented genus-two base excludes two points from one
fiber. Thus every proper witness prefix has the generic
Schur-square dimension, including the final `t=k-1`
step. A dimension-only shortening walk obtains no
positive witness signal before the full `k`-column rank
drop; richer coordinate data remain open. [pcc:unverified]

For a **non-hyperelliptic curve of genus `g>=3`**, the
same `t=k-2` boundary has a one-dimensional Schur signal
on a proper witness prefix. Its residual bundle is
`M=K_C(P+Q)` for two distinct omitted witness points.
Riemann--Roch gives `h^0(M)=g+1`; write its section space
as `H^0(K_C)+<w>`, where `w` is a meromorphic differential
with simple poles at `P,Q`. Max Noether's multiplication
theorem makes `Sym^2 H^0(K_C)` fill `H^0(2K_C)`, of
dimension `3g-3`. The quotient
`H^0(2M)/H^0(2K_C)` has dimension four: two independent
simple-pole and two independent double-pole principal
parts. Products `w*H^0(K_C)` fill the two simple-pole
directions because the canonical system separates `P,Q`;
`w^2` supplies one double-pole direction. There is no
second independent double-pole product, so

`dim image(Sym^2 H^0(M) -> H^0(2M))=3g`,

one below `h^0(2M)=3g+1`. With enough remaining sampled
points, this is the observed Schur-square code dimension.
In contrast, a generic very ample degree-`2g` bundle on a
non-hyperelliptic curve is normally generated by the
Green--Lazarsfeld degree/Clifford bound, giving dimension
`3g+1`. Thus this *dimension* can flag a near-witness
prefix for `g>=3`, unlike the oriented genus-two case.
Other special bundles can also flag, and locating a
`(k-2)`-subset still has `binom(K,k-2)=p^(g+o(1))`
candidates. No `p^o(1)` prefix locator or DLP solver
follows from the one-dimensional jump. [pcc:unverified]

The resulting **degree-two residual walk** has an exact
gonality limit. Suppose a shortened set `S` has effective
residual divisor `E=P+Q`, and replace one selected rational
point `R in S` by an unused base point `R'`. For the new
residual `E'` to remain effective of degree two in the same
target relation, it must satisfy

`E+R ~ E'+R'`.

If the curve has gonality at least four, every effective
degree-three divisor has a zero-dimensional complete linear
system: two distinct linearly equivalent such divisors
would give a degree-at-most-three pencil. Hence the displayed
linear equivalence is equality of divisors. A nontrivial
incoming `R'` must already be one of `P,Q`; if neither
residual point is an unused base point, no one-point swap
stays in the effective degree-two stratum. This screens a
local Schur-defect walk on generic genus-five-and-higher
curves of gonality at least four. Trigonal curves, larger
swaps, and nonlocal coordinate methods remain outside it.
[pcc:unverified]

There is a small exact outgoing-anchor set on the remaining
non-hyperelliptic genera three and four. On a genus-three
plane quartic, a degree-three divisor `E+R` moves only if
it is `K_C-P_0` for some point `P_0`, by Riemann--Roch.
The canonical line through the fixed degree-two `E`
(the tangent line if `E=2P`) has a residual divisor of
degree two, and `R` must lie in that residual divisor:
at most two geometric choices. On a genus-four canonical
curve, every degree-three pencil comes from a ruling of
its containing quadric; there are at most two rulings, and
each fixes at most one third point `R` once `E` is fixed.
Thus only a bounded set of selected anchors can start a
one-point effective-residual move in these cases. This
does not bound how many incoming points a valid pencil
may offer, nor the cost of locating a useful near-witness
`E`. [pcc:unverified]

For a swap of `t` selected anchors at once, the same argument
uses two effective divisors of degree `t+2`:

`E+R_1+...+R_t ~ E'+R'_1+...+R'_t`.

If the gonality `gamma>t+2`, they are equal as divisors;
the update merely permutes points already in the residual
and removed anchors. Thus a genuinely new effective-
residual move needs `t>=gamma-2`. For a generic curve in
each requested genus, the Brill--Noether gonality
`gamma=floor((g+3)/2)` gives:

| genus `g` | generic gonality | first swap size not excluded by gonality |
| ---: | ---: | ---: |
| 2 | 2 | 1 (no gonality obstruction) |
| 3 | 3 | 1 |
| 4 | 3 | 1 |
| 5 | 4 | 2 |
| 6 | 4 | 2 |
| 7 | 5 | 3 |

Reaching this size only permits a pencil; it does not find
one containing the chosen residual and anchors, produce a
new sampled point, or close a relation cycle. Special curves
of lower gonality use their actual `gamma`. [pcc:unverified]

The **minimal-pencil incidence count** sharpens this for
generic genera five through seven, even if a pencil is
chosen *after* observing a random base. For generic genus
`g`, the variety of degree-`gamma` pencils has
Brill--Noether dimension `rho=2*gamma-g-2` (zero or one in
these cases). Choosing a pencil and one of its fibers gives
an incidence family of dimension at most `rho+1`;
choosing `t=gamma-2` distinct points inside that fiber is
finite. In ambient `C^t` of dimension `t`, the fraction
of rational `t`-tuples that lie together in some such
fiber is at most `O_g(p^(rho+1-t))` when this exponent is
negative, by the fixed-complexity point bound. Thus:

| generic genus | `gamma` | `rho` | minimal `t` | incidence codimension `t-rho-1` |
| ---: | ---: | ---: | ---: | ---: |
| 5 | 4 | 1 | 2 | 0 |
| 6 | 4 | 0 | 2 | 1 |
| 7 | 5 | 1 | 3 | 1 |

For `K=p^o(1)` independently sampled base points, a union
bound over at most `K^t` tuples shows that, in generic
genus six or seven, **no** minimal-gonality pencil fiber
contains the required `t` base points with probability
`1-p^(-1+o(1))`. This holds before any target-conditioned
choice of the pencil. It screens a minimal-size base-to-base
swap on those random bases, but says nothing about larger
swaps, special curves, or anchors generated outside the
base. Genus five has codimension zero here and remains a
specific pencil-guided lead. [pcc:unverified]

There is an explicit **genus-five pair-to-pencil primitive**
for that remaining lead. Work in odd characteristic on a
generic non-trigonal canonical genus-five curve
`C subset P^4` cut out by three independent quadrics
with symmetric matrices `M_0,M_1,M_2`. For distinct
rational points `P,Q in C`, a quadric
`M(lambda)=sum_i lambda_i*M_i` contains the whole line
`ell=<P,Q>` precisely when
`P^T*M(lambda)*Q=0`: the pure `P` and `Q` terms
already vanish. This single linear condition cuts a line
in the net `P^2` of quadrics. Restrict the determinant
`det M(lambda)`, a plane quintic, to that line. Factoring
the resulting degree-five polynomial finds all rational
rank-four singular quadrics in this pencil, excluding
degenerate boundary cases. [pcc:unverified]

For each such quadric with vertex `V` away from `ell`,
the plane `Pi=<P,Q,V>` lies on the quadric. Its
intersection with the other two defining quadrics is a
degree-four scheme on `C` containing `P+Q`; factoring
the residual degree-two scheme gives `R+S` when it splits.
Planes in the same ruling give a degree-four pencil, so
`P+Q+R+S` is one of its fibers. All matrix operations,
degree-five factorization, plane restriction and
degree-two factorization cost `poly(log p)` for a supplied
pair on this fixed-genus model. This constructs at most
five candidate singular quadrics per pair, not a target
representation or a relation cycle. A useful algorithm
still needs a positive-density rational/split output
analysis and a target-aware way to reuse the residual
points or pencil classes across `p^o(1)` calls; the
fresh-column rank budget applies to private outputs.
[pcc:unverified]

Two standard AG-code/subset-sum searches do not exploit that defect
enough. First, choose `n=m-g` sampled positions uniformly and solve
for a section vanishing there. On the unique-witness event, this
recovers its section only when all `n` positions lie in the witness,
an event of probability
`binom(m,n)/binom(K,n)=p^(-g+o(1))`; scanning the
remaining `K` positions for its other `g` zeros is cheap only after
that hit. Second, split `m` into nearly equal halves and hash all
half-subset Jacobian sums. The list size
`binom(K,floor(m/2))=p^(g/2+o(1))` under the explicit schedule, so
ordinary meet-in-the-middle still has a positive exponent and
comparable memory. These are costs for the specified algorithms,
not lower bounds for algebraic AG-code decoding. [pcc:unverified]

There is a **Schur-power compression lead** for that AG code, but
its most direct implementation loses the cross-point products.
Let `V=H^0(C,L)` for the degree-`m` residual bundle, with
`d=dim V=m-g+1`, and let `ell_P in V^*` be evaluation at a
rational point. Multiplication of sections maps
`Sym^2(V) -> H^0(C,L^2)`. Since `dim H^0(C,L^2)=2m-g+1`,
the quadratic relations among the evaluation vectors have
dimension at least

`d*(d+1)/2 - (2m-g+1)=Theta(m^2)`

for fixed `g` and growing `m`. Equivalently, the span of the
**diagonal** tensors `ell_P^2` has dimension at most
`2m-g+1=O(m)`. This is a real curve-specific compression
of coordinatewise products of codewords. [pcc:unverified]

It does **not** automatically compress a Hasse product gate
`ell_P*ell_Q` with `P!=Q`. Here is an exact two-factor test in
odd characteristic. Take a nonzero quadratic `Q` in the kernel
of section multiplication. It vanishes on every diagonal
`ell_P^2`. The sampled evaluation functionals span `V^*`
because evaluation on `K>m` distinct points is injective.
If the polar bilinear form of `Q` vanished on every pair of
sampled evaluation vectors, it would vanish on all of
`V^* x V^*`, forcing `Q=0`, a contradiction. Thus some
distinct sampled `P,Q` have a cross tensor
`ell_P odot ell_Q` outside the span of the diagonal
evaluation squares. Replacing all Hasse cross products by
the `O(m)` Schur-square state therefore drops information.
The surviving lead is to find a *different* compact operator
for the specific high elementary-symmetric tensors appearing
in the directional Hasse equations, and to bound its work on
both positive and empty targets. The quadratic-ideal dimension
alone is no solver or exponent improvement. [pcc:unverified]

A **generalized-birthday filtration** is a separate possible escape,
but two requirements are missing. For `m=2^a` lists over a group of
size `N`, the ideal Wagner scale uses about
`H=N^(1/(a+1))` entries per list and repeatedly keeps pair sums in
nested additive buckets of index about `H`. If `a` grows like
`log_2 m`, then `H=p^o(1)` for fixed `g`; a fully filterable
construction would have the desired subexponential size. The
specific unique-thinning schedule above supplies only
`K/m=exp(O(sqrt(log p*loglog p)))` points per color, whereas
`log H=Theta(log p/log m)` is asymptotically larger. That schedule
cannot directly feed the ideal tree; increasing the sampled base
to `mH=p^o(1)` abandons its unique-witness analysis and needs a new
representation and output-count argument. [pcc:unverified]

This direct-list shortage is not specific to the displayed value of
`b`. For any constant-expected-witness thinning schedule above with
`m->infinity` and `qB/m^2->infinity`, the kept size `K` concentrates
so that `binom(K,m)=Theta(N)` with probability `1-o(1)`.
Stirling then gives

`log(K/m)=log(N)/m-1+o(1)`.

If `m=2^a`, Wagner's ideal direct leaf size satisfies
`log H=log(N)/(a+1)`. Consequently

`log H / log(K/m) ~ m/(log_2 m+1) -> infinity`.

Thus *every* such constant-witness unique-thinning regime has
direct per-color lists asymptotically too small for this ideal
Wagner tree, even though both `K` and `H` may be `p^o(1)`. Enlarging
the base and changing the representation law remains possible; the
calculation rules out only feeding the existing unique base to the
ideal tree without a new list-amplification mechanism. It also
does not supply the missing additive filtration. [pcc:unverified]

Grouping several original points into each leaf does not fix that
entropy shortage while the base remains in the unique-supply regime.
Partition the `K` kept points into `t=2^a` disjoint colors and let
each leaf list contain all `r=m/t`-point sums from its color. The
product of the leaf-list lengths counts only those `m`-subsets with
exactly `r` points in each color, so it is at most `binom(K,m)=Theta(N)`.
An ideal Wagner tree with each leaf length `H=N^(1/(a+1))` would
require product length `H^t=N^(t/(a+1))`. For `t>=4`, one has
`t>a+1`, so this exceeds `N` by a growing power. Thus disjoint
block-subset leaves cannot attain ideal Wagner supply from a
constant-witness base. Overlapping or target-dependent lists need
their own candidate accounting. [pcc:unverified]

There is, however, a **multi-representation supply window** if the
base is enlarged deliberately. Take `t=2^a=o(m)`, `a->infinity`,
`r=m/t` integral, and target leaf length
`H=ceil(N^(1/(a+1)))`. Give each color
`K_c=ceil(r*H^(1/r))` independently sampled point indices.
The elementary bound `binom(K_c,r)>=(K_c/r)^r` gives at least `H`
candidate subsets per color. They can be generated explicitly in
`O(rH)` group operations after truncating to `H` entries; all
`t` lists cost `O(trH)=p^o(1)` whenever `H=p^o(1)` and `m=p^o(1)`.
For the alternate scale `m~g*L^(1-alpha)`, `L=log p`, choose
`t=m^beta` rounded to a power of two with fixed `0<beta<1`.
Then

`log(t*K_c)=O(log m)+Theta(L^alpha*t/log t)=o(L)`.

Thus the enlarged base itself is still `p^o(1)` and direct candidate
enumeration fits a subexponential budget. Its combinatorial number
of colored full tuples is about `H^t`, far above `N`; uniqueness is
intentionally abandoned. This restores the candidate-count budget,
not an algorithm: the lists' sums may collide or correlate, and
an exact nested additive filtration of index `H` is absent on a
prime-order Jacobian subgroup. A coordinate-aware controlled-carry
filter would need proved closure, retained-list concentration,
target success, and charged setup. [pcc:unverified]

The enlarged leaves can at least be made **individually usable**.
For each color, select `H` distinct `r`-subsets uniformly from its
`M=binom(K_c,r)>=H` candidates, independently of the sampled curve
points. Each selected sum has law `nu^{*r}`. The character estimate
above and Parseval give

`TV(nu^{*r}, uniform_J) <= sqrt(N)*delta^r/2=o(1)`,

because `r=m/t->infinity`. To bound repeated *group sums* within a
leaf, classify a pair of selected subsets by
`k=|I\J|=|J\I|`. For `k>=g+1`, the pair-collision bound is
`c_k<=(1+o(1))/N`, giving total expected collisions
`O(H^2/N)=p^(-g+o(1))`. For `1<=k<=g`, a fixed subset has at most
`sum_(k=1)^g binom(r,k)binom(K_c-r,k)=(rK_c)^(O_g(1))`
nearby subsets among `M>=H` choices. Their collision chance is
`O_g(1/p)` each, so their total contribution is
`H*(rK_c)^(O_g(1))/p=p^(-1+o(1))`. A union bound over the
`t=p^o(1)` colors still tends to zero. Therefore all `H` retained
sums in every leaf are distinct with probability `1-o(1)`, and each
entry has a nearly uniform marginal. This does **not** establish
independence among entries or their behavior after Wagner's
target-conditioned merge filters. Those conditional distributions,
and the filter itself, remain the central open step. [pcc:unverified]

One can prove a **first-merge occupancy statement** under a slower
tree scale. Take the alternate `alpha=1/3` supply scale above and
choose `t=2^a` on the order of `m^(1/8)`, with `r=m/t` integral.
Then `r=Theta_g(L^(7/12))`, while
`log K_c=O_g(L^(5/12)/log L)`; in particular
`r/log K_c->infinity`. Stirling and `K_c/r=H^(1/r)->infinity`
give `M=binom(K_c,r)=H*exp(r+O(log r))`. Let
`theta=1/H`, and let `A,B subset J(F_p)` be any prescribed sets of
size `(1+o(1))*theta*N`, chosen independently of the sampled
point bases. [pcc:unverified]

For two distinct random `r`-subsets of one color, write
`k=|I\J|`. If `k>=g+1`, condition on their common point sum.
Their two residual sums are independent with law `nu^{*k}`. The
Parseval bound above gives
`TV(nu^{*k},uniform_J)<=O_g(p^(-1/2))=o(theta)`, uniformly in
`k>=g+1`, so the chance that their complete sums lie in `A` and
`B` is `theta^2*(1+o(1))`. If `1<=k<=g`, the chance of selecting
such a near-identical pair is at most
`(r*K_c)^(O_g(1))/M`; the chance of one sum lying in `A` is at
most `theta*(1+o(1))`. Its contribution relative to `theta^2`
is at most
`(r*K_c)^(O_g(1))*H/M=exp(-r+O_g(log K_c+log r))=o(1)`.
Thus the two leaf sums satisfy the same bucket-scale pair estimate
`Pr(S_I in A, S_J in B)=theta^2*(1+o(1))`, uniformly over these
prescribed sets. This is an **annealed** estimate over the random
base and subset choices; it does not say a fixed sampled base has
uniform subset sums on all of `J`. [pcc:unverified]

Now take two independent colors, each with `H` selected leaf sums,
and let `X_A` count the `H^2` ordered cross-color pairs whose sum
lies in a prescribed bucket `A` of density `theta`. Its mean is
`H^2*theta*(1+o(1))=H*(1+o(1))`. In the second moment, two
distinct pair events may share one leaf or no leaves. Condition on
the leaves in one color; the preceding uniform pair estimate for
the other color applies to the corresponding translated sets
`A-S_i`, also of density `theta`. Hence every distinct event pair
has joint probability `theta^2*(1+o(1))`, uniformly in its overlap
pattern. It follows that
`Var(X_A)=O(H)+o(H^2)` and `X_A/H->1` in probability. So a fixed
first-level Wagner filter retains the intended `Theta(H)` entries
with high probability at this scale, at `p^o(1)` enumeration cost.
The bucket may depend on an independent target class, since the
estimate is uniform in its selected set after conditioning on that
target.
This does not produce the filter, show simultaneous occupancy for
all buckets, or control correlations after the first adaptive
merge. [pcc:unverified]

An **overprovisioned leaf base** strengthens that pairwise statement
without enumerating its candidate universe. Keep the same
`alpha=1/3`, `t~m^(1/8)`, `r=m/t`, and `H`, but sample
`K_c=ceil(r*N^(1/r))` independent curve points per color. Then
`log K_c=O_g(L^(5/12))=o(L)`, so all `t*K_c` point samples still cost
`p^o(1)`. Stirling gives
`M=binom(K_c,r)=N*exp(r+O(log r))`, which can be polynomial in `p`;
the algorithm samples only `H=p^o(1)` distinct random `r`-subsets
per color, without enumerating `M`. Independent subset draws repeat
with probability at most `H^2/M=p^(-g+o(1))`, so rejection to enforce
distinctness keeps their generation at `p^o(1)` work.
[pcc:unverified]

For any two distinct sampled subsets `I,J` in one color and any
two classes `x,y in J(F_p)`, the joint probability of their sums is

`Pr(S_I=x, S_J=y)=(1+o(1))/N^2`, uniformly in `x,y`.

Indeed, if `k=|I\J|>=2g+2`, condition on the shared sum. Each
residual `k`-point sum has the **pointwise** Fourier bound
`|nu^{*k}(z)-1/N|<=delta^k`, with
`N*delta^(2g+2)=O_g(p^(-1))`; the two residual sums are
independent. For `1<=k<=2g+1`, at most
`(r*K_c)^(O_g(1))` subsets are this close to a fixed `I`.
Their selection probability is at most that count divided by
`M-1`. Since one complete `r`-sum has point probability
`(1+o(1))/N`, the near-overlap contribution relative to `1/N^2`
is at most
`N*(r*K_c)^(O_g(1))/M
 = exp(-r+O_g(log K_c+log r))=o(1)`.
Here `r=Theta_g(L^(7/12))` dominates `log K_c`. Thus distinct
leaf outputs are pairwise uniform even at single-class resolution,
**averaged over the random base and subset choices**. A fixed
sampled base is not asserted to produce independent uniform
outputs, and this pairwise fact alone does not control the adaptive
multi-level filter. [pcc:unverified]

It also gives **abundant full-target supply** without enumerating
the Cartesian product. Fix any target `T in J(F_p)` independently of
the point bases. Let `Z_T` count the `H^t` colored tuples formed by
choosing one of the `H` sampled `r`-subsets in each color whose
Jacobian sums equal `T`. Each individual tuple is a sum of `m=tr`
independent curve points, so pointwise character mixing gives

`E[Z_T]=(1+o(1))*H^t/N`.

For any two **different** tuples, at least one color chooses two
distinct leaf entries. Their pair of group sums is uniformly
`(1+o(1))/N^2` by the preceding result. The other colors are
independent of that color; adding their two sums only translates
the uniform pair. Thus, uniformly over distinct tuples,

`Pr(both tuple sums equal T)=(1+o(1))/N^2`, and
`E[Z_T(Z_T-1)]=(1+o(1))*H^t*(H^t-1)/N^2`.

Since `H^t/N=N^(t/(a+1)-1)->infinity`, the second moment gives
`Var(Z_T)/E[Z_T]^2=o(1)` and
`Z_T/E[Z_T]->1` in probability. In particular an enlarged random
base represents **every fixed target with probability `1-o(1)`**
over its sampling, and the expected multiplicity is very large.
This is an existence result: enumerating `H^t` tuples is far beyond
`p^o(1)`, and no efficient target-conditioned filtering or witness
extraction follows. [pcc:unverified]

Independent leaf thinning does not convert this abundance into an
easy unique search. If every one of the `H` entries in each color is
retained with probability `rho`, the expected target count becomes
`rho^t*H^t/N`. Tuning that mean to a constant requires expected
retained leaf length

`h=rho*H=Theta(N^(1/t))`.

Because `t/(a+1)->infinity`, one has
`log h=log N/t=o(log H)`; these isolated-witness lists are far
smaller than the `H=N^(1/(a+1))` leaves required by the ideal
Wagner filter tree. The surplus representations pay for its
intermediate filtering. A correlated or target-conditioned
restriction might behave differently, but independent thinning
alone gives no extraction algorithm. [pcc:unverified]

The same estimate applies to a **reused fixed base** in the
averaged-target sense needed by relation collection. Let `F(B)` be
the fraction of `T in J(F_p)` with `Z_T=0` for the sampled colored
base `B`. The preceding failure probability is `o(1)` uniformly
in each fixed `T`, so averaging over targets gives
`E_B[F(B)]=o(1)`. Markov's inequality implies `F(B)=o(1)` with
probability `1-o(1)` over the base sampling (with a suitable
vanishing threshold). Thus a typical one-time base represents a
`1-o(1)` fraction of target classes. This improves the supply
density relative to the unique-witness regime, but the solver must
still find a representation in `p^o(1)` work for those targets and
certify or cheaply abandon the others. [pcc:unverified]

The overprovisioned pointwise-mixing argument can use the smaller
`m~gL/log L` representation length from the polylogarithmic-base
schedule, while replacing that schedule's base by the enlarged
colored base. Choose `t=2^a~m^beta` for any fixed
`0<beta<1/2`, put `r=m/t`, and again take
`K_c=ceil(r*N^(1/r))`. Then

`r=Theta_g(L^(1-beta)/(log L)^(1-beta))`,
`log K_c=Theta_g(L^beta*(log L)^(1-beta))=o(r)`.

Hence `t*K_c=p^o(1)`, `H=N^(1/(a+1))=p^o(1)`, and the same
near-overlap and Fourier bounds give pointwise pairwise-uniform
leaf outputs. The full-target second moment and typical fixed-base
coverage statements follow unchanged. This reduces the sampled
base scale for a fixed `beta`, but not the `H^t` search burden or
the missing additive filter. [pcc:unverified]

The sampling formulas need no exact Jacobian order. In their
definitions of `H` and `K_c`, replace `N` by the public estimate
`N_0=p^g`. Weil gives `N/N_0=1+O_g(p^(-1/2))`, so
`log N_0=log N+o(1)` and every displayed `p^o(1)` size, overlap
ratio, and second-moment conclusion is unchanged. The true `N`
remains in the probability analysis, while setup uses only `p`
and fixed `g`. [pcc:unverified]

Abundant supply does not remove the **opaque-group target-search
barrier**. In the case where `J(F_p)` itself has prime order `N`,
give it a known generator `G`, choose an independent uniform target
`T=[d]G`, and
even reveal the discrete logs of every sampled base point to the
solver. In the generic-group model, each element it can form is
`[a]T+[b]G` for known scalars `a,b`. Two distinct such formal
expressions with different `a` coefficients agree for exactly one
value of uniform `d`; equal `a` with different `b` never agree.
Until a target-dependent equality occurs, random opaque encodings
reveal no information about `d`. With `K+Q` initial and computed
forms, at most `O((K+Q)^2)` pairs can trigger such an equality;
an untested output subset succeeds with probability `O(1/N)` on
the no-collision branch when `K+Q=o(sqrt(N))`.
Consequently a `Q`-operation generic algorithm has success at most
`O((K+Q)^2/N+1/N)` for finding a represented subset, even when
the fixed base covers almost all target classes. For
`K,Q=p^o(1)` and `N=p^(g+o(1))`, this tends to zero. The argument
is restricted to uniform independent targets, prime-order generic
encodings, and group-only work; it does not bound algorithms using
curve coordinates or Riemann--Roch equations. [pcc:unverified]

Even with larger lists, a fresh arbitrary hash of each pair sum does
not maintain the previous level's bucket constraint after addition.
If each of the two final retained lists has at most `H` elements and
was formed independently of a uniform target, their pair sums cover
at most `H^2` targets, so final success is at most `H^2/N`, far from
constant when `a` grows. The usual birthday tree relies on a nested
additive filtration, not just fast arbitrary hashing. On a cyclic
prime-order target subgroup there is no nontrivial exact quotient of
intermediate index below its order. A new coordinate-aware **sum
filter** with controlled carry or another verifiable closure law,
plus its full setup and pair-enumeration cost, would be the needed
oracle. This screens the naive hash replacement; it does not rule
out a geometric approximate filtration. [pcc:unverified]

The failure of a random bucket has an exact sumset form. Let
`A subset J(F_p)` include each class independently with probability
`1/H`, where `H=p^o(1)` and `N=#J=p^(g+o(1))`. For a fixed target
`x`, the involution `a -> x-a` partitions all but at most
`#J[2]<=2^(2g)` elements into disjoint pairs. Each pair lies wholly
in `A` with probability `1/H^2`, independently across pairs.
Therefore

`Pr(x notin A+A) <= exp(-(N-2^(2g))/(2H^2))`.

A union bound over `N` targets gives `A+A=J(F_p)` with probability
`1-o(1)`. A random hash bucket of subexponential index has maximal
sumset, so it cannot act as a controlled-carry region for later
merges. This is a statement about independent random buckets; a
structured coordinate bucket could behave differently.
[pcc:unverified]

The earlier projective degree/point bound also constrains an exact
**algebraic** bucket. If a bucket `A` has at least `c*N/H` classes
for fixed `c>0` and is contained in the zero set on `J` of a
nonzero degree-`d` polynomial in the fixed `3 Theta` embedding,
then `c*N/H <= O_g(d*p^(g-1))`, hence
`d=Omega_g(p/H)=p^(1-o(1))`. The same applies to each nonzero
equation in a conjunction defining `A`. This rules out
bounded-degree equations for a subexponential-index bucket, but
does not rule out high-degree compact circuits, coordinate
inequalities, or other efficiently evaluable predicates.
[pcc:unverified]

The obvious prime-order controlled-carry bucket is circular. Let
`G` generate a cyclic subgroup of known prime order `N`, and write
`P=[d]G` with `0<=d<N`. The label
`h(P)=floor(H*d/N)` partitions discrete logs into `H` intervals;
adding two labels has only the usual bounded integer carry. But an
oracle evaluating `h` on arbitrary group inputs already recovers
`d` in `O(log N)` oracle calls. The first label confines `d` to an
interval of length at most `ceil(N/H)`. For each subsequent query
`h(P+[k]G)`, choose known `k` to move one bucket boundary to the
midpoint of the current candidate interval. Because the interval
is at most one bucket wide and `N/H->infinity`, its two halves give
different labels and no other boundary lies inside. Repeating
halves the interval until one integer remains. Thus a
`p^o(1)`-time implementation of these exact discrete-log buckets
would itself be a `p^o(1)` DLP algorithm. This does not exclude a
different approximate filtration derived directly from curve
coordinates. [pcc:unverified]

This suggests a quantitative gate for a proposed coordinate bucket.
For `A subset J(F_p)` of size `M~N/H`, define its additive energy

`E(A)=#{(a,b,c,d) in A^4 : a+b=c+d}`.

Writing `r_A(x)=#{(a,b) in A^2:a+b=x}`, Cauchy--Schwarz gives
`E(A)=sum_x r_A(x)^2 >= M^4/|A+A|`. Thus if a Wagner level needs
`|A+A|<=C*M` for a constant carry factor `C`, it necessarily has
`E(A)>=M^3/C`. For an independent Bernoulli bucket of density
`1/H`, let `M_0=N/H` be its expected size. Direct quadruple
counting gives
`E[E(A)]=M_0^4/N+O(M_0^2+M_0^3/N)=M_0^3/H*(1+o(1))` when
`N/H^2->infinity`. The random bucket misses the required energy by
a factor of order `H` in expectation; Markov bounds the chance of
energy at least `c*M_0^3` by `O(1/H)` for fixed `c>0`. A coordinate
filter should therefore be
tested for energy at least `Omega(M^3)` together with a nested
target-steering law; energy alone is not sufficient. This is an
algebraic screen, not a runtime lower bound. [pcc:unverified]

The energy gate has a useful **Fourier-bias converse** for any
particular bucket, without a random-bucket model. Normalize
`mu_A=1_A/M` and put `H_0=N/M`. With the unnormalized group-character
sum convention, Parseval and the energy identity give

`sum_chi |hat(mu_A)(chi)|^2=H_0`,
`E(A)=(M^4/N)*sum_chi |hat(mu_A)(chi)|^4`.

If `|A+A|<=C*M`, Cauchy--Schwarz requires
`sum_(chi != 1)|hat(mu_A)(chi)|^4>=H_0/C-1`. Since the
nontrivial squared Fourier mass is `H_0-1`, some nontrivial
character obeys

`|hat(mu_A)(chi)|^2 >= (H_0/C-1)/(H_0-1)`.

Thus a constant-carry bucket with `H_0->infinity` must have
constant correlation with a group character. Conversely, if
every nontrivial coefficient is at most `epsilon` in absolute
value, then

`E(A) <= (M^4/N)*(1+epsilon^2*(H_0-1))`,
`|A+A| >= N/(1+epsilon^2*(H_0-1))`.

In particular `epsilon^2*H_0=o(1)` forces
`|A+A|=(1-o(1))*N`, the opposite of a constant-carry
Wagner bucket. This is a necessary condition on a proposed
filter, not a lower bound on all coordinate-aware merges.
For a bucket formed by an interval of a rational coordinate,
a uniform twisted character-sum estimate strong enough to
give `epsilon=O(H_0*p^(-1/2)*polylog(p))` would screen it
whenever `H_0^3*polylog(p)^2=o(p)`; that uniform estimate
has not been proved here and is a separate proof obligation.
[pcc:unverified]

The same gate applies to **complementary buckets**. If
`|A|=|B|=M=N/H_0`, define
`E(A,B)=#{a+b=a'+b':a,a' in A; b,b' in B}`. Fourier
orthogonality gives

`E(A,B)=(M^4/N)*sum_chi
 |hat(mu_A)(chi)|^2*|hat(mu_B)(chi)|^2`.

If every nontrivial coefficient of `A` has magnitude at most
`epsilon`, Parseval for `B` bounds the nontrivial sum by
`epsilon^2*(H_0-1)`. Hence
`|A+B|>=N/(1+epsilon^2*(H_0-1))`. In particular one
Fourier-flat bucket is enough to prevent a constant-size
target-aligned cross-sumset with *any* comparably sized
partner. Conversely `|A+B|<=C*M` forces a common nontrivial
character with
`|hat(mu_A)(chi)*hat(mu_B)(chi)| >=
 (H_0/C-1)/(H_0-1)`, by Cauchy--Schwarz on the nontrivial
Fourier mass. This still screens a small-cross-sumset
filtration only, not every target-specific merge rule.
[pcc:unverified]

There is also a **conditional positive reduction** from a
computable small-doubling bucket to DLP, without running a
Wagner tree. Restrict first to `J(F_p)=<G>` of certified prime
order `N`. Suppose a bucket `A subset J(F_p)` has
`|A|=N/H_0` with `H_0=p^o(1)`, `H_0->infinity`,
`|A+A|<=C*|A|` for a fixed `C`, and membership in `A`
is computable in `p^o(1)` total work from curve coordinates.
The Fourier-bias converse gives a nontrivial character of
normalized bucket bias at least `C^(-1/2)-o(1)`. Let
`F(k)=1_A([k]G)` on `Z/N`; its unnormalized-as-average
Fourier coefficient at some nonzero frequency has magnitude
at least `theta=Omega(1/H_0)=p^-o(1)`.

Here is an explicit sublinear **heavy-frequency learner**
for any bounded oracle function `F:Z/N->C`. Normalize
`hat(F)(j)=N^-1*sum_k F(k)*exp(-2*pi*i*j*k/N)`.
For a consecutive frequency interval `I`, its energy is

`E_I=sum_(j in I)|hat(F)(j)|^2
 =E_(x,z uniform) F(x)*conj(F(x-z))*K_I(z)`,
`K_I(z)=sum_(j in I)exp(-2*pi*i*j*z/N)`.

For `I={a,...,a+m-1}` and `omega=exp(-2*pi*i/N)`, evaluate
the kernel in `poly(log N,log(theta^-1))` bit work as
`K_I(0)=m` and
`K_I(z)=omega^(a*z)*(1-omega^(m*z))/(1-omega^z)` for
`z!=0`; this avoids an `m`-term summation. Precision
polynomial in `log N+log(theta^-1)` suffices for the
`theta^2/4` energy tolerance, including when the denominator
has magnitude `Theta(1/N)`.

For `m=|I|`, the Dirichlet kernel obeys
`|K_I(0)|=m` and
`|K_I(z)|<=min(m,N/(2*||z||_N))` for `z!=0`, where
`||z||_N` is the distance to zero modulo `N`. A dyadic-shell
envelope `W(z)` above this bound has average
`Z=N^-1*sum_z W(z)=O(log N)` and can be sampled in
`poly(log N)` bit operations: choose a shell with weight its
size times its constant envelope height, then a uniform
residue in that shell. Sample `x` uniformly and `z` from
`W(z)/(N*Z)`; the real part of
`Z*F(x)*conj(F(x-z))*K_I(z)/W(z)` is an unbiased
estimator of `E_I` of absolute value at most `Z`.
Thus `poly(theta^-1,log N)` oracle calls estimate each
interval energy to additive `theta^2/4` with controlled
failure probability; Hoeffding gives
`O(theta^-4*polylog(N))` calls per interval.

Recursively bisect the frequency range, retaining intervals
whose estimated energy exceeds `theta^2/2`. Every coefficient
of magnitude at least `theta` survives. On the good
estimation event each retained interval has true energy at
least `theta^2/4`; by Parseval, at most `4/theta^2`
disjoint intervals survive at each of `O(log N)` levels.
The learner therefore lists all heavy frequencies in
`O(theta^-6*polylog(N))` oracle work, with bounded error; repetition
and candidate verification make the following DLP use
Las Vegas in expected `p^o(1)` work. Cap the explored
intervals at `O(theta^-2*log N)` per run and restart on
overflow, so even a bad estimation event has bounded cost.

For a target `T=[s]G!=0`, query the same bucket at
`F_T(k)=1_A([k]T)=F(s*k)`. Since `N` is prime,
`hat(F_T)(j)=hat(F)(j*s^-1)`; the heavy-frequency set
is multiplied by `s`. Learn both lists above a threshold
below the bias bound, try every ratio `j_T/j_G` of nonzero
listed frequencies, and verify `[s]G=T`. Both lists have
`poly(theta^-1)=p^o(1)` entries, so this is an expected
`p^o(1)` DLP algorithm **conditional on constructing the
bucket and its coordinate membership test**. The reduction
is group-theoretic after membership calls and works in the
genus-one control too. It supplies a sharper design target:
a computable bucket with genuine small doubling would itself
solve the prime-cyclic case; no such bucket has been found.
The generic noncyclic Jacobian and all relation-cycle costs
remain outside this restricted implication. [pcc:unverified]

The actual oracle design target is even weaker than small doubling:
any `p^o(1)`-evaluable bounded coordinate function `h:J->C`
whose restriction `k |-> h([k]G)` has a **nonzero** Fourier
coefficient of magnitude at least `theta=p^-o(1)` gives the same
prime-cyclic DLP reduction by heavy-frequency lists and verified
ratios. Small doubling is one sufficient certificate of such
leakage. A function with only `p^(-Omega(1))` nontrivial bias
does not meet this learner's `p^o(1)` cost target. No generic
prime-field Jacobian coordinate function with the required
nontrivial bias and charged evaluation cost is known here.
[pcc:unverified]

The heavy-frequency implication can reach a **prime-order
subgroup of a noncyclic Jacobian** if the leaked global
character detects that subgroup. Let `K=<G> subset J(F_p)`
have prime order `ell`, handle `T=0` directly, and otherwise
write `T=[s]G`. Let a bounded
`p^o(1)`-evaluable `h:J->C` have a group Fourier coefficient
`hat(h)(chi)=E_(x in J)h(x)*conj(chi(x))` of magnitude at least
`theta=p^-o(1)` for some `chi` whose restriction
`lambda=chi|_K` is nontrivial. For a uniform known shift
`U in J`, define

`c_U(lambda)=E_(k in K)h(U+k)*conj(lambda(k))`.

Changing variables `x=U+k` gives the exact correlation

`E_U c_U(lambda)*conj(chi(U))=hat(h)(chi)`.

Thus `E_U |c_U(lambda)|^2>=theta^2`. Since `|h|<=1`,
`|c_U|<=1`, so
`Pr_U(|c_U(lambda)|>=theta/2)>=3*theta^2/4`.
The shift may be sampled as the sum of `2g+2` independent
rational curve-point classes; its law is `O_g(p^-1)` in
total variation from uniform, negligible against
`theta^2=p^-o(1)`. Its class `U` is known by group
addition even though its logarithm to base `G` is not.

On each sampled coset, give the heavy-frequency learner the
two scalar-indexed oracles
`F_U(k)=h(U+[k]G)` and
`F_(U,T)(k)=h(U+[k]T)=F_U(s*k)` on `Z/ell`.
Whenever `c_U(lambda)` is heavy, both returned lists
contain corresponding nonzero frequencies with ratio `s`.
Try and verify every ratio. The expected number of shifts
is `O(theta^-2)`, and the learner, scalar multiplication,
and ratio checks remain `poly(theta^-1,log p)=p^o(1)`.
No knowledge of `chi` or its frequency is needed by the
algorithm. A small-doubling bucket supplies a possible
heavy character, but it might annihilate `K`; the
nontrivial-restriction condition cannot be dropped.
This is a conditional prime-subgroup DLP reduction, not
an index-calculus inverter or a generic fixed-genus
algorithm, because no qualifying coordinate statistic
has been constructed. [pcc:unverified]

An exact **small-torsion control** shows why the restriction
condition matters. On an odd-degree hyperelliptic model with a
rational branch root `alpha`, put `W=(alpha,0)`; then
`div(x-alpha)=2*(W-infinity)`. The rational two-Tate pairing
with `[W-infinity]` gives a nontrivial order-two character
`chi_W:J(F_p)->{+1,-1}`. For a reduced Mumford divisor
`(u,v)` whose support avoids `W`, its value is the quadratic
character of `(-1)^(deg u)*u(alpha)`; on exceptional classes
use an equivalent disjoint divisor in the pairing. Thus a
simple coordinate statistic can have **constant** global
Fourier bias. But `chi_W` is trivial on every odd prime-order
subgroup `K`, so `k |-> chi_W(U+[k]G)` is constant for every
shift `U` and cannot recover a logarithm in `K`. Any helpful
character for a prime-order `ell` target subgroup must itself
have order divisible by `ell`. This is a restricted control,
not an attack on the large-prime component. [pcc:unverified]

There is an exact **affine Fourier invariance screen** for
cheap attempts to turn such a control into high-order leakage.
On a prime-cyclic `K`, translation of `h(k)` multiplies each
Fourier coefficient by a unit phase; precomposition
`k |-> a*k` for `a!=0` permutes the frequency labels;
and multiplication by a known character shifts those labels.
For a weighted translate sum
`h_new(k)=sum_j w_j*h(k+b_j)` with
`sum_j |w_j|<=1`, each coefficient obeys

`|hat(h_new)(r)|
 <= |hat(h)(r)|*sum_j |w_j|
 <= |hat(h)(r)|`.

Thus translations, invertible scalar maps, two-torsion
character modulation, and bounded linear orbit averages
cannot amplify a `p^(-Omega(1))` high-order coefficient
to the required `p^-o(1)` size. This screen leaves
**nonlinear** short-circuit statistics open, for example
bounded products or thresholds of `h_0(P+[2^j]R)`
over `L=p^o(1)` shifts. A useful candidate must be
coordinate-evaluable in `p^o(1)` total work and exhibit
a Fourier coefficient `p^-o(1)` whose character is
nontrivial on the large prime subgroup; merely increasing
algebraic degree or circuit depth is insufficient.
[pcc:unverified]

The first nonlinear-orbit control is frozen before its run.
On the existing public `p=31`, order-`179` and `p=53`,
order-`2719` genus-two prime subgroups, set
`h_0(P)` to the quadratic character of `u_0(P)+1`,
with zero mapped to zero. For `L=1,2,4,8,16`, define

`h_L(P)=prod_(j=0)^(L-1) h_0(P+[2^j]G)`.

The coordinate-input evaluator uses only the Mumford
pair of `P`, public `G`, point addition, and Legendre
evaluation; exhaustive scalar enumeration is solely a
finite control. Two deterministic SHA-256 permutations
of the same `h_0` values preserve its histogram and
serve as paired baseline sequences, using keys
`orbit-product-control-0` and
`orbit-product-control-1`. The
[seed manifest](orbit_product_seeds.json) freezes both
streams. The script `orbit_product_spectral_control.py`
records every
nonzero-frequency normalized DFT magnitude maximum,
its frequency, zero fraction, full-sequence digest,
and both controls for both fixtures and every `L`.
There is no PRNG. A `4x` candidate/control maximum
ratio at the same `L` on **both** fixtures would retain
this family as a toy lead; otherwise the fixed family
fails this finite signal gate. Neither outcome proves
an asymptotic bias or a DLP algorithm. [pcc:unverified]

The frozen [orbit-product control](orbit_product_spectral_control.py)
used NumPy `2.3.5` and evaluated every scalar class in both
prime subgroups through the coordinate-only point evaluator.
The candidate/max-control Fourier ratios for
`L=1,2,4,8,16` were respectively
`(1.189,1.178,0.828,1.093,0.836)` at `p=31`, and
`(1.162,1.058,0.777,0.867,0.924)` at `p=53`.
No length met the predeclared `4x` rule on both panels;
`retained_lengths=[]`. The full
[JSON report](orbit_product_spectral_control.json) has
SHA-256
`6517dc7b40d555c27c18dfed9a0d479562971c1b905980a5592f684d4b2ee75d`;
the script SHA-256 is
`da3118a19f67d1cf8049bc6b9fe41109e5ae8ab00b4e5f4ef00f6455bccf426b`.
This rejects only this fixed small-toy family under its
frozen signal rule. Other nonlinear statistics, larger
fields, and a genuine `p^-o(1)` heavy coefficient remain
open; no DLP cost changed. [pcc:unverified]

The fixed-pencil route suggests a stronger **asymptotic
screen for this orbit-product family**, conditional on
the pencil geometry studied above only for selected
models. Fix a large odd prime-order character `chi` of
`J(F_p)`, with order above `(2g)!`, and a good
`g`-subset pencil curve `D_a`. Its pullback has the same
large prime order, by the character-restriction argument.
The factor `h_0(P+R_j)` is the trace of a quadratic
Kummer sheaf for the rational function
`u_0(P+R_j)+1`, outside a translated lower-degree
Mumford chart. Translation preserves divisor degree,
and `D_a` has bounded degree in a fixed Jacobian
embedding, so the restriction of each factor to
`D_a` has `O_g(1)` zeros and poles, uniformly in
the public shifts `R_j`. The product of `L` such
factors has conductor `O_g(L)` on the normalization.
Its tensor product with the order-`ell` unramified
`chi|D_a` cannot be geometrically trivial: a quadratic
sheaf cannot cancel a character of odd prime order.
The curve Weil bound therefore gives `O_g((L+1)*sqrt(p))`
for the sum on each good `D_a`.

Summing `p^(g-1)` pencils, and charging bad pencils
and the `O_g(L*p^(g-1))` translated-chart exceptions,
would give, for this coordinate statistic,

`|hat(h_L)(chi)|
 =O_g((L+1)/sqrt(p)+L/p)`

when Fourier coefficients are normalized by `#J(F_p)`.
For `L=p^o(1)` this is `p^(-1/2+o(1))`, far below
the heavy-frequency inverter's `p^-o(1)` threshold.
This is a conditional proof route, not a verified theorem:
it needs a uniform intersection/conductor bound on the
moving pencil curves and the previously stated branching
and character-restriction hypotheses. It rules out this
bounded-order Kummer product mechanism if those gates
hold, while leaving other nonlinear high-order statistics
and the positive/empty index-calculus inverter open.
[pcc:unverified]

A distinct **multiplication-orbit product** escapes that
linear-conductor screen in principle. Define

`q_L(P)=prod_(j=0)^(L-1) h_0([2^j]P)`.

One factor `h_0([2^j]P)` alone only permutes Fourier
frequencies on an odd prime subgroup, but the product
convolves their spectra. It is evaluable with `O(L)`
doublings and coordinate tests. On a polarized Jacobian,
`[2^j]^*Theta` is numerically `4^j*Theta`; hence
the divisor/conductor upper bound for the product can
grow like `O_g(4^L)`, instead of `O_g(L)` for
translated factors. At `L` proportional to `log p`,
this upper bound no longer forces a square-root Fourier
screen, while evaluation remains `p^o(1)`. This is an
escape **possibility**, not evidence of a heavy
coefficient: cancellations or random-looking products
could still make every frequency small.

The finite control is frozen before execution on the
same `p=31`/order-`179` and `p=53`/order-`2719`
public subgroups, with the same coordinate Legendre
`h_0`, lengths `1,2,4,8,16`, and two histogram-preserving
SHA-256 controls keyed by `doubling-orbit-control-0`
and `doubling-orbit-control-1`. The
[seed manifest](doubling_orbit_seeds.json) fixes these
streams. The coordinate-input evaluator iterates actual
Jacobian doubling; scalar enumeration is only a finite
control. The predeclared retention rule is a `4x`
maximum nonzero Fourier magnitude over **both** controls
at the same length on **both** fixtures. All lengths,
failures, sequence digests, and controls are retained by
`doubling_orbit_spectral_control.py`. A toy pass would
still need a growing-field bias proof and a complete
algorithm; a toy failure rejects only this fixed family.
[pcc:unverified]

The frozen [doubling-orbit control](doubling_orbit_spectral_control.py)
used NumPy `2.3.5` and exhausted both prime subgroups
through the coordinate-only evaluator. The
candidate/max-control Fourier ratios for
`L=1,2,4,8,16` were
`(1.026,0.841,1.190,1.060,1.230)` at `p=31`, and
`(1.158,1.257,1.165,1.107,1.389)` at `p=53`.
No length met the frozen `4x` criterion on both;
`retained_lengths=[]`. The complete
[JSON report](doubling_orbit_spectral_control.json) has
SHA-256
`76aaa25781eb70c9be4310c81779e31d056213b4aa1205978e22c02659dd67a9`;
the script SHA-256 is
`3feed099c9cfd0cc060c925fa73c720395bb84536cf3656c5b79aef5acd0bf46`.
This is a finite rejection of the specified coordinate
sign product, not a bound on all compact high-conductor
circuits or on growing prime fields. No end-to-end work
exponent changed. [pcc:unverified]

The **complete doubling cycle** has an exact Fourier
limit, independent of curve geometry. On a prime-order
`K=<G>` of order `ell`, let `t=ord_ell(2)` and take
`L=t`. Then `q_t([2]P)=q_t(P)`, because doubling
cyclically permutes the `t` factors. Its scalar-indexed
function `F(k)=q_t([k]G)` therefore satisfies
`F(2k)=F(k)`, so `hat(F)(2r)=hat(F)(r)` up to the
choice of Fourier sign. Every nonzero frequency lies
in an orbit of length `t`. Parseval and `|F|<=1`
give the exact bound

`max_(r!=0) |hat(F)(r)| <= t^(-1/2)`.

If `t=p^Omega(1)`, the full-cycle product cannot meet
the heavy-frequency learner's `p^-o(1)` threshold.
In the two public controls, `ord_179(2)=178` and
`ord_2719(2)=1359`, giving full-cycle bounds about
`0.075` and `0.027`, respectively. This does **not**
bound shorter `L`, whose product need not be doubling
invariant, or prime orders with `t=p^o(1)`.
[pcc:unverified]

For the **leading Mumford `u` coefficient on an odd-degree
hyperelliptic model**, that proof obligation has a more specific
route. Let `C:y^2=f(x)` have genus `g>=2`, `deg(f)=2g+1`, and rational
point `infinity`. On the full-degree reduced chart, write
`u_D(X)=prod_(P in D)(X-x(P))`; then
`s(D)=-[X^(g-1)]u_D=sum_(P in D)x(P)` lies in `F_p`, with field traces
for closed points. For every nontrivial group character `chi` and
every additive character parameter `t in F_p`, the sum

`S_(chi,t)=sum_(A in J(F_p), reduced degree g)
  chi(A)*psi(t*s(A))`

is a degree-`g` effective-divisor coefficient of a rank-one curve
`L`-function, up to `O_g(p^(g-1))` exceptional divisors. Pull the
Lang character sheaf for `chi` back along `C -> J`, and tensor it
with the Artin--Schreier sheaf for `psi(t*x)`. Its Euler-product
coefficient counts effective divisors with precisely the displayed
weight, because both the Abel class and the trace of `x` add over
closed places. If `t!=0`, the `x` pole of order two at infinity
gives bounded wild conductor and a geometrically nontrivial sheaf;
if `t=0`, nontrivial `chi` gives a nontrivial unramified sheaf.
The standard curve Riemann-hypothesis bound on its fixed-degree
`L`-polynomial gives `O_g(p^(g/2))` for that coefficient, uniformly
in `chi,t`. A degree-`g` effective divisor that is not its unique
full-degree reduced representative contains infinity or a
hyperelliptic conjugate pair; counting the remaining support and
each pair parameter gives `O_g(p^(g-1))` such divisors. Hence

`|S_(chi,t)|=O_g(p^(g/2)+p^(g-1))=O_g(p^(g-1))`.

The same bound holds for `chi=1,t!=0`. Assign lower-degree reduced
classes arbitrarily to bucket labels; there are only
`O_g(p^(g-1))` of them. If `I subset F_p` is an ordinary interval of
length `p/H_0+O(1)` and `H_0=p^o(1)`, additive Fourier expansion of
`1_I` with coefficient `l_1` norm `O(log p)` then gives

`|A_I|=(1+o(1))*N/H_0`,
`max_(chi != 1)|hat(mu_(A_I))(chi)|
 =O_g(H_0*log(p)/p)`.

Thus `epsilon^2*H_0=o(1)` and the cross-energy bound yields
`|A_I+B|=(1-o(1))*N` for **every** comparably sized bucket
`B`. So this particular coordinate-interval bucket cannot be
a constant-carry Wagner bucket as `H_0->infinity`. This is a
restricted hyperelliptic
screen, using standard rank-one sheaf bounds but not independently
formalized here; it does not address other Mumford coordinates,
nonhyperelliptic charts, or target-specific nonlinear merges.
[pcc:unverified]

There is a **curve-independent trace-coordinate version** of the
same restricted screen. For any smooth fixed-genus `g>=2` curve
with rational `P_0`, Riemann--Roch gives a nonconstant
`f in L((g+1)*P_0)` with its only pole at `P_0`, of order
`d<=g+1<p` for large `p`. The Abel map `Sym^g(C)->Pic^g(C)` is
birational. Outside the locus of special degree-`g` divisors
and those containing `P_0`, a class `A` therefore has a unique
effective degree-`g` representative `D_A` of `A+g*P_0`; set
`s_f(A)=sum_(P in D_A) f(P)`, including field traces at closed
points. The excluded locus is a proper fixed-complexity closed
subset of `Sym^g(C)` and its image, so each has
`O_g(p^(g-1))` rational points uniformly in fixed genus.

For every `(chi,t)!=(1,0)`, the weighted degree-`g` effective-
divisor sum for `chi([D-g*P_0])*psi(t*sum_D f)` is again a
coefficient of the rank-one `L`-function for the Lang character
sheaf tensored with `Artin--Schreier(t*f)` on `C-{P_0}`. The
sheaf has conductor bounded in `g`; when `t!=0`, its wild pole
at `P_0` makes it geometrically nontrivial, and when `t=0`,
nontrivial `chi` does. Its `L`-polynomial has `O_g(1)` reciprocal
roots of absolute value at most `sqrt(p)`, so the coefficient
is `O_g(p^(g/2))`. Charging the excluded divisors gives the
same `O_g(p^(g-1))` twisted sum as above. Interval buckets of
`s_f` with `H_0=p^o(1)` therefore have Fourier bias
`O_g(H_0*log(p)/p)` and almost-full cross-sumsets against any
comparably sized partner. This includes nonhyperelliptic
curves and the leading-Mumford example, but only screens this
trace-coordinate filter family. Efficient bucket evaluation,
the uniform exceptional-locus bound, and the sheaf argument
still require independent verification before treating this
as a formal theorem. [pcc:unverified]

The **second elementary symmetric coordinate** also has a
trace-based screen, including the other `u` coefficient in
genus two. For the same unique degree-`g` divisor `D_A`, put
`s_1=sum_D f`, `s_2=sum_D f^2`, and
`e_2=(s_1^2-s_2)/2 in F_p` (assume odd `p>2*(g+1)`).
For `t!=0`, the finite-field quadratic Gauss identity writes

`psi(t*s_1^2/2)=sum_(v in F_p) c_(v,t)*psi(v*s_1)`,
`|c_(v,t)|=p^(-1/2)`.

Apply this expansion to the **full effective-divisor sum first**.
Each inner sum for
`chi([D-g*P_0])*psi(sum_D(v*f-t*f^2/2))` is the degree-`g`
coefficient of a rank-one curve `L`-function. Its pole order
at `P_0` is `2d<=2g+2<p`, so its conductor and polynomial
degree are bounded in `g`, uniformly in `v,t,chi`; the
coefficient is `O_g(p^(g/2))`. Since
`sum_v |c_(v,t)|=sqrt(p)`, the full effective-divisor
sum is `O_g(p^((g+1)/2))`. Comparing it with unique
representatives only afterwards adds `O_g(p^(g-1))`, not
`sqrt(p)*O_g(p^(g-1))`.

Consequently interval buckets of `e_2` with
`H_0=p^o(1)` have nontrivial normalized group Fourier
coefficients at most
`O_g(H_0*log(p)*(p^(-(g-1)/2)+p^(-1)))`.
Their squared bias times `H_0` tends to zero, so the
cross-energy gate again gives almost-full cross-sumsets.
On an odd-degree hyperelliptic model with `f=x`,
`e_2` is the coefficient `u_(g-2)` of the full-degree
Mumford polynomial, while `s_1=-u_(g-1)`. In genus two
these are **both** `u` coefficients, and their ordinary
interval buckets fail this constant-carry test. This does not
screen `v` coefficients, nonlinear digit-dependent filters, or all
possible bucket encodings; the sheaf and exceptional-locus
steps remain unverified prose. [pcc:unverified]

In fact the same argument reaches **every elementary symmetric
coordinate** `e_k` for `1<=k<=g`, without requiring a special
quadratic Gauss identity. Assume `p>g*(g+1)` and keep
`s_j=sum_D f^j`. Newton's identities express

`e_k=(-1)^(k-1)*s_k/k+R_k(s_1,...,s_(k-1))`.

For `t!=0`, expand the unit-modulus function
`psi(t*R_k)` on `F_p^(k-1)` in additive characters.
Parseval makes the squared `l_2` norm of its normalized
Fourier coefficients one, so their `l_1` norm is at most
`p^((k-1)/2)`. Each resulting effective-divisor sum has
phase `psi(sum_D h(P))` for

`h=(-1)^(k-1)*t*f^k/k+sum_(j<k) v_j*f^j`.

The leading pole of `h` has order `k*d<=g*(g+1)<p`,
independent of the Fourier frequencies. Its rank-one
`L`-function therefore has bounded conductor and a
degree-`g` coefficient `O_g(p^(g/2))`. Expand the full
effective-divisor sum before charging the same
`O_g(p^(g-1))` exceptional divisors. The twisted sum
on good Jacobian classes is bounded by

`O_g(p^((g+k-1)/2)+p^(g-1))
 <= O_g(p^(g-1/2))` for `k<=g`.

An interval bucket of any `e_k` with `H_0=p^o(1)` hence
has nontrivial normalized group Fourier bias at most
`O_g(H_0*log(p)/sqrt(p))`, and its sum with any
comparably sized bucket occupies `(1-o(1))*N` classes.
For an odd-degree hyperelliptic curve with `f=x`, the
`e_k` are, up to alternating signs, **all** coefficients
of the full-degree Mumford `u` polynomial. This screens
ordinary interval buckets of every `u` coefficient in
fixed genus, including genus `2` through `7`; it leaves
`v` coefficients, high-complexity bucket functions, and
target-specific nonlinear merging open. The uniform
sheaf and exceptional-locus arguments remain unverified
prose, and this is not an inversion algorithm.
[pcc:unverified]

The genus-two **Mumford `v` coefficients** have a narrower
higher-dimensional sheaf gate. On
`C:y^2=f(x)` with `deg f=5`, a generic reduced divisor
`P_1+P_2-2*infinity` has

`v_1=(y_1-y_2)/(x_1-x_2)`,
`v_0=(x_1*y_2-x_2*y_1)/(x_1-x_2)`.

As `P_2` approaches infinity with local parameter `t`,
`x_2~t^(-2)` and `y_2~t^(-5)`. Hence `v_1` and,
generically, `v_0` have pole order three along the theta
divisor of `J`. For `p>3` and nonzero additive parameter
`a`, the Artin--Schreier sheaf of `a*v_i` has nontrivial
wild monodromy there; tensoring with a Lang-character
sheaf, which is lisse across theta, cannot cancel it.
The top compact cohomology of the resulting rank-one
sheaf on the regular chart therefore vanishes.

The remaining gate is a **uniform total-Betti bound**
`B_p=p^o(1)` for these twists as the group character
and `a` vary. If such a bound holds, Deligne's weight
bound gives twisted sums `O(B_p*p^(3/2))`. An ordinary
interval bucket with `H_0=p^o(1)` labels would then have
nontrivial normalized group Fourier bias
`O(B_p*H_0*log(p)/sqrt(p))`, assuming the omitted theta
points contribute their `O(p)` bound. The cross-energy
gate would make its sum with any comparable bucket
almost all of `J(F_p)`. This is a conditional screen,
not a proved bound for `v_0` or `v_1`: the uniform Betti
estimate, including wild ramification and character
variation, still needs a theorem or independent check.
If an actual twisted sum has `p^(2-o(1))` magnitude,
its character is instead a candidate for the heavy-Fourier
DLP route. Neither outcome
constructs the missing index-calculus inverter.
[pcc:unverified]

A one-variable shortcut only handles the **split-divisor
sector**. For fixed `P_1 in C(F_p)` and generic `x_1`, regard
`v_i(P_1,P_2)` as a rational function of `P_2` on `C`.
Its pole at infinity has order three (for `v_0`, exclude
the at most two points with `x_1=0`), and its other poles
lie over `x_2=x_1`, with bounded order. Pulling a Lang
character back to `C` is unramified. Thus the ordinary
curve Weil bound gives `O_g(sqrt(p))` for each nonexceptional
inner sum, uniformly in the character and nonzero additive
parameter, and `O(p^(3/2))` after summing `P_1`. This
does **not** bound the full Jacobian sum. A degree-two
effective divisor over `F_p` can instead be a Frobenius
pair `{P,Frob(P)}` with `P in C(F_(p^2))`; there are
`p^2/2+O(p)` such pairs, the same main order as split
pairs. Substituting `P_2=Frob(P_1)` gives, for example,
`v_1=(y-y^p)/(x-x^p)` on `C(F_(p^2))`. At every
`x in F_p` for which `f(x)` is a nonzero nonsquare,
the two points above `x` satisfy `y^p=-y`, so the
numerator is nonzero and the denominator has a simple
zero. There are `p+O(sqrt(p))` such simple poles in
total. The ordinary one-variable conductor is therefore
`Omega(p)`; its Weil bound over `F_(p^2)` allows
`O(p^2)`, too large for the desired screen. The same
pole count holds for `v_0` apart from `x=0`.
The bounded-degree description lives on the two-dimensional
restriction of scalars, bringing back the uniform surface
Betti obligation. Consequently the split-sector bound cannot
be promoted to the interval-bucket screen by discarding the
nonsplit sector. [pcc:unverified]

There is a different, **conditional fixed-slope pencil** route
that includes both sectors. Fix `t in F_p` and map
`phi_t:C -> P^1`, `P |-> b=y(P)-t*x(P)`. It has degree
five: `b` has its only pole at infinity, of order five.
Assume that, outside `O(1)` exceptional slopes, its eight
finite branch points are simple with distinct branch
values. Riemann--Hurwitz gives eight after the order-five
ramification at infinity. The finite branch permutations
are transpositions whose product is a five-cycle, hence
they generate `S_5`. Unordered pairs among the five
points of a fiber form a connected degree-ten cover
`D_t -> P^1_b`. A transposition moves three pairs of
two-subsets; the five-cycle at infinity has two cycles
of length five. Riemann--Hurwitz then gives

`2*g(D_t)-2=-20+8*3+2*4=12`, so `g(D_t)=7`.

Away from bounded exceptional points, `D_t(F_p)`
parametrizes precisely the full-degree Mumford classes
with `v_1=t`, including nonsplit Frobenius pairs. For a
Jacobian character `chi`, let `L_i` be the pullback of
its Abel-character sheaf along the `i`th labelled point
on the `S_5` Galois closure. If `chi` became geometrically
trivial on `D_t`, all `L_i tensor L_j` would be trivial.
Thus all `L_i` would be the same `L` with `L^2=1`.
The five points form a principal divisor of
`y-t*x-b`, so `L^5=1` as well, forcing `L=1`.
The labelled Galois closure maps to `C` through any
one point with degree `4!=24`; the index argument below
forces `chi^24=1`, because Abel images of `C` generate
`J`. Consequently characters whose order does not
divide `24`, in particular those nontrivial on a large
prime-order DLP subgroup, restrict nontrivially to the
normalization of every good `D_t`.

The curve Weil bound would then give
`|sum_(A:v_1(A)=t) chi(A)|=O(sqrt(p))` for each good
`t`, uniformly in such `chi`. A bucket containing
`p/H_0` slopes would have normalized high-order
character bias `O(p^(-1/2)+H_0/p)` for `H_0=p^o(1)`;
the `O(1)` bad slopes cost `O(p)`. This would screen
the **high-order Fourier part** of ordinary `v_1`
interval buckets without a surface Betti theorem. The
uniform simple-branching condition, exceptional-point
count, and character-sheaf argument need independent proof;
small-order characters are not covered, so this is not
yet a full small-doubling screen or an inverter.
[pcc:unverified]

The same pencil proposal applies to the intercept `v_0=b`.
After an `x` translation with `f(0)!=0`, use
`psi_b(P)=(y(P)-b)/x(P)=t`. For generic `b` this
degree-five map has poles of orders `3,1,1` at infinity
and the two points above `x=0`. If its ten finite branch
points are simple with distinct values, the same
transposition argument gives `S_5` monodromy. On
two-subsets, the `3+1+1` permutation at infinity has
three three-cycles and one fixed point. The pair-cover
genus is then determined by

`2*g(D_b)-2=-20+10*3+3*2=16`, so `g(D_b)=9`.

The five points in each fiber also lie on
`y=t*x+b`, whose divisor is their sum minus
`5*infinity`; hence the same degree-24 index argument
excludes geometric triviality for characters of order
not dividing `24`. Under the generic-branching and
bounded-bad-parameter hypotheses, the `v_0` interval
bucket has the same `O(p^(-1/2)+H_0/p)` high-order
normalized Fourier bound. These hypotheses still need
proof for the intended curve family. [pcc:unverified]

A deterministic characteristic-zero control shows the
simple-branching condition is nonvacuous in genus two.
For `f=x^5-x+1`, SymPy `1.14.0` gives, with `z` the
varying line parameter,

`disc_x(f-z^2)
 =3125*z^8-12500*z^6+18750*z^4-12500*z^2+2869`,

`disc_x(f-z^2*x^2)
 =-108*z^10-27*z^8-2250*z^4-1600*z^2+2869`.

Each polynomial has gcd one with its derivative over
`Q[z]`. The first is the fixed-slope `t=0` pencil;
the second is the fixed-intercept `b=0` pencil. The
degree-eight and degree-ten squarefree discriminants
certify their respective simple finite branch values
over characteristic zero. Since these conditions are
nonzero polynomial conditions in the fixed coefficient,
only `O(1)` parameters are bad on this model over all
sufficiently large prime fields. The exact replay is
`sympy.discriminant(f-z**2,x)` and
`sympy.discriminant(f-z**2*x**2,x)`, followed by
`gcd(delta,diff(delta,z))`. This control does not
establish the branching condition for every smooth
genus-two model or the character-norm step.
[pcc:unverified]

The fixed-coefficient pencil has an **all-genus conditional
extension**. Let `C:y^2=f(x)` have odd degree `n=2g+1`,
take `p` larger than the fixed ramification constants,
and fix a coefficient index `0<=k<g`. Write

`v(x)=R_a(x)+t*x^k`,
`R_a(x)=sum_(j!=k, 0<=j<g) a_j*x^j`.

For each fixed `a in F_p^(g-1)`, the rational map
`phi_a(P)=(y(P)-R_a(x(P)))/x(P)^k` has degree `n`
on a generic chart (for `k=0`, omit the denominator;
for `k>0`, translate `x` so `f(0)!=0` and exclude
parameters cancelling a pole above `x=0`).
Its `n` points above `t` are exactly the intersections
with `y=v(x)`. Choosing `g` of them gives a
`binom(n,g)`-sheeted curve `D_a -> P^1_t` whose rational
points encode **both split and nonsplit** generic Mumford
divisors with the other `v` coefficients fixed. Suppose
all but `O_g(p^(g-2))` choices of `a` give a separable,
simply branched map with `S_n` monodromy and bounded
ramification at infinity. Then `D_a` is geometrically
connected and its normalization has genus `O_g(1)`.

The character restriction argument is uniform in `g`.
On the `S_n` Galois closure let `L_i` be the Abel-character
sheaf of the `i`th labelled point. If `chi` restricts
geometrically trivially to `D_a`, then
`tensor_(i in S) L_i=1` for every `g`-subset `S`.
Comparing subsets differing in one index makes all
`L_i` equal to some `L`, with `L^g=1`.
The complete intersection divisor of `y-v(x)` is
`sum_i P_i-n*infinity`, so `L^n=1` as well. Since
`gcd(g,2g+1)=1`, `L=1`. The Galois closure maps to
`C` through one labelled point with degree `(n-1)!`;
on the étale locus, trivial pullback means the kernel
of the character contains an index-`(n-1)!` subgroup
of the curve fundamental group. Its cyclic image
therefore has order dividing `(n-1)!`. The Abel map
`C -> J` surjects on the relevant abelian geometric
fundamental group, so `chi^((n-1)!)=1`.
Thus every character whose order does not divide
`(2g)!` stays geometrically nontrivial on good `D_a`.

On each good curve, twist that unramified character by
`psi(s*t)` for an additive Fourier frequency `s`.
Its conductor is `O_g(1)` and it is geometrically
nontrivial for every `s` (at `s=0` by the preceding
argument, and at `s!=0` by wild ramification at the
poles of `t`). The curve Weil bound and the `O(log p)`
Fourier `l_1` norm of an interval give
`O_g(sqrt(p)*log p)` for a length-`p/H_0` interval
on each good `D_a`. Summing the `p^(g-1)` pencils
and charging bad `a` and nongeneric divisors at
`O_g(p^(g-1))` predicts normalized high-order
character bias

`O_g(H_0*log(p)/sqrt(p)+H_0/p)`.

This covers each Mumford `v` coefficient in fixed genus,
including `2` through `7`, **conditional** on uniform
generic branching, bounded bad-parameter geometry, and
the stated character-sheaf restriction step. It does not
control low-order Fourier modes or construct an
index-calculus inverter. [pcc:unverified]

There is a **prime-order Jacobian corollary** under the
same hypotheses. If `J(F_p)` has prime order larger
than `(2g)!`, every nontrivial group character is in
the high-order range above. For a `v_k` interval bucket
`A` with `|A|=N/H_0` up to `1+o(1)`, let
`epsilon=O_g(H_0*log(p)/sqrt(p)+H_0/p)` bound every
nontrivial `|hat(1_A)(chi)|/|A|`. For any bucket `B`
with `|B|>=N/H_B`, Fourier variance and Cauchy--Schwarz
give

`1-|A+B|/N <= epsilon^2*H_B`.

Thus `H_0,H_B=p^o(1)` would force
`|A+B|=(1-o(1))*N`, ruling out constant-carry
Wagner merging with these ordinary `v_k` interval
buckets on prime-order Jacobians. For composite-order
Jacobians, the uncovered bounded-order characters can
still affect the full-group sumset. This remains a
conditional filter screen, not a DLP algorithm.
[pcc:unverified]

For `k=0`, the generic-branching hypothesis has a simple
all-genus witness in characteristic zero. Set
`f=x^n-x+1`, `n=2g+1`, and all fixed `a_j=0`, so
`phi_a=y`. Its finite critical abscissae satisfy
`n*x^(n-1)=1`; these `n-1` roots are distinct, and
at each one `f(x)=1-(n-1)*x/n`. The latter values are
distinct and nonzero over `Q`, so the `2(n-1)=4g`
critical values `y=+/-sqrt(f(x))` are distinct.
The pole of `y` at infinity has order `n`, and
Riemann--Hurwitz gives exactly these `4g` simple
finite branches. Thus the bad-parameter discriminant
for this `k=0` pencil is not identically zero on this
model; all but `O_g(p^(g-2))` choices of fixed
coefficients are good over all sufficiently large
primes for it. This proves nonvacuity of the branching
condition for every fixed `g`, while the uniform claim
for arbitrary curves and `k>0` remains open.
[pcc:unverified]

The deterministic branch-control protocol for the
remaining indices is fixed before execution. For
`g=2,...,7`, `n=2g+1`, `k=0,...,g-1`, take the public
model `f=x^n-x+1` over `F_257` and set every fixed
coefficient `a_j=0`. For each of the `27` cases,
compute in `F_257[z]` the discriminant in `x` of
`f-z^2*x^(2k)` (`k=0` included), its degree, and
the gcd degree with its `z` derivative. Degree zero
of that gcd supports simple distinct finite branch
values for that one pencil; a positive degree or zero
discriminant is retained as a failure. The script
`v_pencil_branch_control.py` evaluates the discriminant
at enough field elements for the coefficient-degree
bound `4n-4`, interpolates, and checks extra points.
This is a deterministic algebraic control with no PRNG,
no challenge scalar, and no DLP measurement; it does
not establish uniformity across curves or primes.
[pcc:unverified]

The [frozen control](v_pencil_branch_control.py) returned
`27/27` smooth curves and squarefree branch
discriminants at `p=257`; every interpolant matched its
three extra evaluations. For each `g`, the discriminant
degree was `4g` at `k=0` and `4g+2` at every `k>0`:
the respective degree pairs for `g=2,...,7` were
`(8,10)`, `(12,14)`, `(16,18)`, `(20,22)`, `(24,26)`,
and `(28,30)`. All gcd degrees were zero. The complete
[JSON report](v_pencil_branch_control_257.json) has
SHA-256
`bfd73d9ed4cadf012d93f8b942c9f823fe4774751d9a65c54574f4362afc106f`;
the script has SHA-256
`790c7bdd4b85bac4c1a5c7c47e763aeb8441ab46d5544004fd57445025145fbc`.
These are exact finite checks on one model and one prime.
They do not prove the all-primes bad-parameter bound,
the character restriction, or an inversion algorithm.
[pcc:unverified]

There is a limited **characteristic-zero lift** of this
control. Write `c=-z^2` and `m=2k`. For `m=0`, the
derivative of `x^n-x+1+c` is independent of `c`, so
its discriminant has degree exactly `n-1` in `c`.
For `2<=m<n`, examine the `n-1` critical roots as
`c` tends to infinity. Exactly `n-m` roots satisfy
`x^(n-m)~-(m/n)c`; at each, the polynomial value
has order `c^(n/(n-m))`. The other `m-1` roots tend
to zero and have polynomial value tending to one.
The resultant product therefore has degree exactly
`n` in `c`. Thus the characteristic-zero discriminant
degrees in `z` are `2n-2` and `2n`, respectively.
The `F_257` interpolants have those full degrees,
so reduction did not drop degree. Their squarefreeness
then implies the corresponding integer discriminants
are squarefree over `Q`. Hence the bad-parameter
polynomial is nonzero for **this fixed model** for
every `g=2,...,7` and every `k<g`; outside finitely
many primes, only `O_g(p^(g-2))` parameter tuples fail
simple branching. The lift does not cover arbitrary
hyperelliptic curves, and the character restriction
and inversion gaps remain. [pcc:unverified]

The [frozen additive-energy companion](wagner_ambiguity_limit.md)
tests the already studied eight-bucket Mumford labels on prime-order
toy subgroups of sizes 233, 179, and 2719. On the largest fixture,
their median doubling ratios are `7.653–8.169` and normalized
energies `0.129–0.135`, close to the balanced hash control
`7.997 / 0.129`. The hidden-scalar interval gives `1.997 / 0.667`.
The old coordinate families therefore fail this finite energy gate;
the comparison carries no growing-field lower bound.
[pcc:unverified]

A [separately frozen quadratic-character control](wagner_character_energy_protocol.md)
tests a high-degree, short-circuit coordinate label outside the
low-degree rational-function screen: three Legendre-symbol bits of
fixed affine forms in the Mumford coefficients define eight buckets.
The script and protocol were pushed before the single capped run;
the Git checkpoint gate passed. On the public `p=53`, prime-order
`2719` fixture, all eight buckets are nonempty, with sizes
`303–367`. Their median normalized energy is `0.129701` and
median doubling is `7.985746`; the paired balanced hash gives
`0.129491 / 7.997059`, while the hidden-scalar interval gives
`0.666670 / 1.997059`. On the `p=31`, order-`179` replication,
the character family gives `0.196325 / 6.247024`, close to the
hash's `0.192359 / 6.5`, while the interval gives
`0.667355 / 1.954545`. The [raw JSON](wagner_character_energy.json),
stderr, exit status, and replay were preserved; the original JSON
SHA-256 is `8be09ced0bec1d995797566394b5b8b1856b5c9d594449a44569ed41e08b469c`.
Stdout, stderr, and status replayed byte-for-byte. The frozen
random-like prediction held, so this particular Legendre bucket
does not supply the high additive energy needed for the
controlled-carry route on these toys. The finite panel does not
rule out other high-degree coordinate circuits, larger fields,
adaptive filters, or an asymptotic construction. [pcc:unverified]

An exact theta-difference kernel has a stronger rank screen. For a
subset `A subset J`, form the full `N` by `N` matrix
`M_(x,y)=1_A(x-y)` over the complex numbers. Fourier
diagonalization gives `rank(M)=#supp(hat(1_A))`, while the finite-
group uncertainty inequality gives
`#A*#supp(hat(1_A))>=N`. If `A` is a theta translate, then
`#A=O_g(p^(g-1))` and `N=p^(g+o(1))`, so every exact separated
factorization of this full difference kernel has rank
`Omega_g(p)`. This excludes a `p^o(1)`-rank **global** theta
lookup table. For two independent uniform lists of length
`H=p^o(1)`, expected theta-difference hits are also only
`H^2*#A/N=p^(-1+o(1))`; Markov makes the list matrix zero with
high probability. These screens do not bound correlated
target-conditioned lists or approximate kernels. [pcc:unverified]

There is an exact **matroid rank formulation** of the regular
target-conditioned section search. Let `D` be the degree-`g` target
divisor and let
`V=H^0(C,O((m+g)P_0-D))`, of dimension `r=m-g+1`. Evaluate a
basis at the `K` distinct sampled points, disjoint from `D`, to form
a `K` by `r` matrix `E`. For an `m`-subset `A`, its kernel is

`ker(E_A)=H^0(C,O((m+g)P_0-D-sum_(i in A)P_i))`.

The line bundle on the right has degree zero, so its section space
has dimension either zero or one. Consequently `rank(E_A)` is
either `r` or `r-1`; a rank drop gives one projective section,
and its residual zero divisor is exactly the `m` sampled points
in `A`. Hence the regular witness count satisfies the exact identity

`W = #{A subset [K]: |A|=m, rank(E_A)=r-1}`.

Equivalently, without using the degree-zero simplification,
`W=sum_(|A|=m) (p^(r-rank(E_A))-1)/(p-1)`. This is a
coefficient of the rank-generating polynomial of the evaluation
matroid. On a unique instance, the desired object is one exceptional
`m`-row submatrix among `binom(K,m)=(1/2+o_p(1))*N` candidates.
The identity suggests searching for a compressed, curve-adapted
rank-generating calculation; evaluating the displayed sum by
enumeration retains `p^(g+o(1))` work. It applies to regular
hyperelliptic and non-hyperelliptic curves alike. [pcc:unverified]

A **Cauchy--Binet coordinate-flat oracle** makes the compact-circuit
opportunity precise. Introduce one variable `w_i` per sampled row
and form

`D_E(w)=det(E^T*diag(w_1,...,w_K)*E)
 = sum_(I subset [K], |I|=r) det(E_I)^2*prod_(i in I)w_i`.

The determinant gives an `O(K*r^2+poly(r))` arithmetic circuit,
so constructing `D_E` takes `p^o(1)` work in the square-log
schedule even though its expanded coefficient list has
`binom(K,r)=p^(g+o(1))` entries. For an `m`-subset `A`, set
`w_i=0` outside `A`. Distinct squarefree monomials cannot cancel,
so this restricted polynomial is identically zero exactly when
`rank(E_A)<r`, equivalently when `A` is a representation.
The missing task is to find an `m`-coordinate flat on which this
compact determinant vanishes identically, with a fast empty
certificate. Scalar evaluation is not that test: `D_E` is
nonzero because `K>m` forces `E` to have full column rank, and
Schwartz--Zippel gives `Pr_w(D_E(w)=0)<=r/p=p^(-1+o(1))`
for uniform weights on both positive and empty targets. A
near-full-pool restriction is not a pooling decision oracle
either: if `|A|>=m+1`, the section zero bound gives
`rank(E_A)=r`, so `D_E` restricted to `A` is nonzero whether or
not `A` contains a witness `m`-subset. A
curve-adapted coefficient-support search or shared restriction
algorithm remains a distinct full-row lead; Cauchy--Binet alone
does not improve the end-to-end exponent. The zero coefficients
are not a small output list either: they are exactly the
`r=m-g+1` subsets with residual class in `W_(g-1)`, whose
uniform-target expected count is `p^(g-1+o(1))` by the
Brill--Noether calculation below. Complete zero-coefficient
enumeration still has a positive exponent. [pcc:unverified]

The determinant has a **sparse high-derivative formulation** of the
same search. For an `n=r-1=m-g` subset `I`, its squarefree
mixed derivative is the linear form

`partial_I D_E(w)
 = sum_(j notin I) det(E_(I union {j}))^2*w_j`.

If `rank(E_I)=n`, its kernel is a unique projective section `s_I`.
The coefficient of `w_j` is zero exactly when `s_I(P_j)=0`.
Since `s_I` already vanishes at `n` sampled points and has degree
`m=n+g`, at most `g` further coefficients can vanish. Exactly
`g` zero coefficients give a verified `m`-point representation.
For a genus-two oriented base, every witness has such a rank-`n`
prefix: the alternative rank drop would make the residual
degree-two bundle canonical and its omitted pair hyperelliptic
conjugates, which the orientation excludes. Thus genus-two
inversion can be phrased as finding one high-order derivative
whose `K-n` coefficients have two zeros. A supplied derivative
is evaluated in `p^o(1)` work, but there are
`binom(K,n)=p^(g+o(1))` choices of `I`. Automatically
differentiating the compact determinant circuit one chosen time
does not solve the **search over derivative indices**. A circuit
that locates a sparse high derivative, including empty-target
certification, is a distinct algebraic lead. For a precommitted
`I` in the uniform-point model, conditional on its points and
`rank(E_I)=n`, the residual zero divisor has degree `g`.
The probability that `g` of the other sampled points hit it is
at most `binom(K-n,g)*(g/(M-K))^g=p^(-g+o(1))`.
Thus random derivative-index trials alone retain a positive
exponent; the full coefficient values or shared circuit structure
would have to guide selection. [pcc:unverified]

**Overprovisioning does not rescue target-blind prefix lists.**
Fix any indexed base of size `K`, any `m<=K`, and let
`n=m-g>=0`. A chosen `n`-prefix `I` has only
`binom(K-n,g)` possible `g`-point completions. Their group sums
form at most that many target classes. For a uniform independent
target in a Jacobian group of order `N`, the probability that
`I` lies in *any* representation is therefore at most
`binom(K-n,g)/N`. A list of `Q` prefixes chosen using all base
coordinates but independently of the target covers at most
`Q*binom(K-n,g)/N` of target classes, even if most targets
have many representations. With `K,Q=p^o(1)` and
`N=p^(g+o(1))`, this is `p^(-g+o(1))`; explicit
target-blind prefix coverage of a constant fraction needs
`Q>=N/binom(K-n,g)=p^(g-o(1))`. The same conclusion holds
after conditioning on a constant-density set of represented
targets, including the overprovisioned reusable-base regime.
This bound is independent of the thinning schedule and curve
model. It leaves target-conditioned prefix selection and an
implicit representation of exponentially many prefixes open.
[pcc:unverified]

Riemann--Roch confines **all** rank deviations from the uniform
rank-`r` matroid to a narrow cardinality band. For any row subset
`A` of size `s<=m-2g+1`, the line bundle `L(-A)` has degree at
least `2g-1`, so `h^0(L(-A))=r-s` and `rank(E_A)=s`. For
`s>=m+1`, its degree is negative, so `rank(E_A)=r`. Therefore
only the `2g-1` sizes

`m-2g+2 <= s <= m`

can differ from `rank(E_A)=min(s,r)`. This fixed-width correction
is a concrete target for a curve-adapted rank-generating algorithm,
but each layer near `s=m` still contains `p^(g+o(1))` subsets in
the polylogarithmic schedule. [pcc:unverified]

The rank band has an exact **factorial-moment interpretation**.
For a projective nonzero section `[s] in P(V)(F_p)`, let
`z(s)` be its number of sampled zero evaluations, and define

`M_k=sum_([s] in P(V)(F_p)) binom(z(s),k)`.

Double-counting section--`k`-subset incidences gives, with
`h_A=h^0(L(-A))`,

`M_k=sum_(A subset [K], |A|=k) (p^(h_A)-1)/(p-1)`.

For every `0<=k<=m-2g+1`, Riemann--Roch makes
`h_A=r-k` for **every** `A`, so

`M_k=binom(K,k)*(p^(r-k)-1)/(p-1)`.

These factorial moments are exactly independent of the target
and the locations of the `K` distinct sampled points. Positive
and empty instances have the same coefficients of
`G(t)=sum_[s](1+t)^(z(s))` through degree `m-2g+1`.
All target-dependent information in this zero-count polynomial
lies in its final `2g-1` coefficients; at the top,
`M_m` is exactly the number of `m`-point representations.
An algorithm using only the universal low moments cannot decide
membership. A `p^o(1)` evaluator of the nonuniversal tail,
with witness extraction and empty-target certification, would
be a new fixed-width route to inversion; the formula itself
does not compute that tail. [pcc:unverified]

In genus two this tail can be sharpened. At `k=m-2`, the
degree-two residual bundle has one section except when it is
canonical, in which case it has two. Hence
`M_(m-2)=binom(K,m-2)+p*E_can`, where `E_can` counts the
canonical residual subsets. A uniform target has
`E[E_can]=binom(K,m-2)/#J(F_p)=Theta((m/K)^2)=o(1)`
in the square-log schedule, so this moment is also universal
with probability `1-o(1)`. The next moment `M_(m-1)` counts
degree-one residual partials and has expected size
`Theta(p*m/K)=p^(1-o(1))`; `M_m` has constant expected size.
Thus even though only the final two moments normally carry
the target signal, explicitly listing the penultimate partials
still has a positive exponent. A compressed relation between
these two moments is open. [pcc:unverified]

The same moments give a **nonnegative factorial-tilt screen** for
the square-log schedule. Fix a target with `Y` representation
sections, put `k_0=m-2g+1`, and choose nonnegative real
coefficients `a_0,...,a_k0`, not all zero. Give a projective
section `[s]` weight

`w(s)=sum_(k=0)^k0 a_k*binom(z(s),k)`.

The normalized weighted law has representation probability

`Y*(sum_k a_k*binom(m,k))/(sum_k a_k*M_k)
 <= Y*max_(k<=k_0) binom(m,k)/M_k`.

For `k<=k_0`, the exact moment formula above makes this ratio

`R_k=(binom(m,k)/binom(K,k))*(p-1)/(p^(r-k)-1)`.

Its consecutive quotient is

`R_(k+1)/R_k=((m-k)/(K-k))*((p^(r-k)-1)/(p^(r-k-1)-1))
 > p*(m-k)/(K-k)>1`

for all `k<k_0` once `K=o(p)`. Thus the largest ratio occurs at
`k_0`. Since `binom(K,k_0)=p^(g+o(1))`, `binom(m,k_0)=p^o(1)`,
and `(p^g-1)/(p-1)=p^(g-1+o(1))`,

`Pr_w(representation)<=Y*p^(-(2g-1)+o(1))`.

This is an operational sampler family: for a pure `k` weight,
choose a uniform `k`-subset `A` and then a uniform projective
section of `H^0(L(-A))`; all these spaces have the same dimension
in this range. A nonnegative mixture chooses `k` with probability
proportional to `a_k*M_k`. The linear algebra and sampling cost
`p^o(1)` per draw when `K=poly(log p)` and the coefficients can
be computed and sampled at that cost. For `Y=p^o(1)`, even
`p^o(1)` draws have negligible success. [pcc:unverified]

The weaker `p^(-g+o(1))` screen holds for **any** nonnegative
factorial tilt of degree at most `m-g`. For `k<=k_0` use the
bound above. For `k_0<k<=m-g`, Riemann--Roch guarantees at
least one projective section vanishing on every `k`-subset,
so `M_k>=binom(K,k)`. The ratio `binom(m,k)/binom(K,k)`
decreases with `k`, and its value at `k_0+1` is
`p^(-g+o(1))`. A successful tilt must therefore use a
target-dependent selection mechanism outside these
nonnegative low-order weights, or impose more than `m-g`
zeros, where the residual section is no longer guaranteed.
This is a restricted sampling statement, not a lower bound on
arbitrary circuit samplers. [pcc:unverified]

A fixed-index **generalized Hamming weight** reformulation
sharpens the matroid target bit. Assume `K>=m+1` and
let `C_T` be the length-`K`
evaluation code with parity-check dual
`D_T=C_T^perp=ker(E^T)`. For an index set `S`, the
shortened dual subcode supported on `S` is
`ker(E_S^T)` and has dimension
`|S|-rank(E_S)`. For `|S|=m-1`, the residual bundle
`L_T(-S)` has degree one and at most one section, so
`rank(E_S)>=r-1` and this shortened dimension is at
most `g-1`. The same holds for smaller supports by
extending them to size `m-1`. [pcc:unverified]

For `|S|=m`, `L_T(-S)` has degree zero and its section
dimension is one exactly when `S` represents `T`.
Consequently the shortened dual dimension is `g` on a
witness and `g-1` otherwise. Write `d_g(D_T)` for the
smallest support size of a `g`-dimensional subcode.
The preceding argument gives `d_g(D_T)>=m`. The
generalized Singleton bound gives `d_g(D_T)<=m+1`:
`dim D_T=K-r`, and any coordinate set of size
`r+g=m+1` leaves at least `g` dimensions after
imposing the `K-(m+1)` outside-zero constraints.
Hence, for `K>=m+1`,

`d_g(D_T)=m` exactly on represented targets, and
`d_g(D_T)=m+1` exactly on empty targets.

The index `g` is fixed even though `m` grows. A
`p^o(1)` algorithm for this **one-bit generalized-weight
decision** on the target-conditioned AG dual code and
every queried subbase would be an exact positive/empty
oracle. Greedy deletion would then use at most `K` such
calls; at a final base of size `m`, direct rank testing
and Jacobian verification finish the witness. Standard
support enumeration still visits `binom(K,m)=p^(g+o(1))`
sets, and a small `g` or a compact exterior-power
description of the dual code alone supplies no fast
generalized-weight algorithm. The open test is a
curve-adapted fixed-index weight method with charged
setup, decision, and witness costs. [pcc:unverified]

The fixed index is not by itself a generic-code shortcut.
For any code `D`, append `g-1` independent one-coordinate
codewords on new positions to form
`D'=D direct_sum F_p^(g-1)`. Its generalized weights obey
`d_g(D')=d_1(D)+g-1`: a minimum-weight word plus all
new coordinates attains this value, while a
`g`-dimensional subcode projecting to a `j`-dimensional
subcode of `D` has support at least
`d_j(D)+g-j>=d_1(D)+g-1` by the strict increase of
generalized weights. Thus a useful fixed-`g` method
must exploit the AG evaluation geometry, not merely
the number of subcode dimensions sought.
[pcc:unverified]

Sources checked for this lead: the preceding matroid and
rank-band sections; the local
`crypto-autoresearcher:knowledge/leads/ecdlp/` atlas at
`HEAD` had no text match for generalized Hamming weight,
Wei duality, or weight hierarchy. The shared
`research-kb` executable remained unavailable. This
does not establish priority. [pcc:unverified]

An **exact row-span memoization screen** applies even before that
correction band. For any `k<=m-2g`, let `A` be a `k`-subset and
`P` a sampled point outside it. The residual bundle `L(-A)`
has degree at least `2g`. Riemann--Roch gives

`h^0(L(-A))=m-k-g+1` and
`h^0(L(-A-P))=m-k-g`.

Thus some section vanishes on `A` but not at `P`, so its
evaluation row `e_P` is outside the span of the rows indexed by
`A`. If two distinct `k`-subsets had the same row span, choosing
`P` in one and outside the other would contradict this fact.
Therefore the map from `k`-subsets to their row spans is
injective for every `k<=m-2g`, on **every** smooth genus-`g`
curve and for every target-conditioned degree-`m` line bundle.
At `k=m-2g`, the square-log schedule has
`binom(K,k)=p^(g-o(1))` different spans. An exact incremental
algorithm that materializes one state per reachable row span
cannot merge enough states at this layer to achieve `p^o(1)`
work. This does not constrain a target-guided search that avoids
most subsets or an implicit circuit representing all spans
without materialization. [pcc:unverified]

The same degree argument determines the **matroid connectivity**
at every large cut, without a finite-panel extrapolation. Let
`E_0` be the full set of `K` evaluation rows, let `rho` be its
rank function, and write
`lambda(A)=rho(A)+rho(E_0\A)-rho(E_0)`.
If both `A` and its complement have at least `m+1` rows, each
has rank `r` because a nonzero section cannot vanish at more
than `m` sampled points. Therefore `lambda(A)=r` exactly.
Every subcubic branch-decomposition tree with `K` leaves has an
edge with at least `K/3` leaves on each side. Since
`K/m->infinity` in the polylogarithmic schedule, both sides of
that edge exceed `m` for all large `p`. Moreover `lambda(A)<=r`
for every cut, so the matroid branchwidth is exactly `r` (or
`r+1` under the convention that adds one). Here
`r=(g+o(1))*log p/log log p` grows without bound. Thus merely
reordering a standard connectivity-parameterized matroid DP
cannot give it constant width; a DP explicitly tabulating all
`F_p` boundary states has at least `p^r` potential states at
the balanced cut. This is a width result, not a lower bound on
symbolic or circuit-compressed algorithms. [pcc:unverified]

Nor can a change of section basis make the evaluation matrix
bounded-degree sparse. Let `S` be the sum of all `K` indexed base
classes. The complement identity

`sum_(i in A)[P_i-P_0]=T` iff
`sum_(i notin A)[P_i-P_0]=S-T`

allows any length-`m` search to use the shorter length
`k=min(m,K-m)<=K/2`, with a known shifted target. Suppose
`K=p^o(1)` and `binom(K,k)=Theta(N)=p^(g+o(1))`. Since
`binom(K,k)<=(e*K/k)^k`, necessarily `k->infinity`; otherwise
`log binom(K,k)=o(log p)`. Its section space has dimension
`r'=k-g+1->infinity`. Every nonzero basis section of the
degree-`k` line bundle vanishes at at most `k` distinct sampled
points. Thus **every** `K` by `r'` evaluation matrix has at
least `r'*(K-k)` nonzero entries and density at least
`1-k/K>=1/2`. In particular its row/column incidence graph
cannot have bounded degree. When `k=o(log p)`, the same binomial
bound gives `log(e*K/k)>=(g+o(1))*log p/k->infinity`, hence
`K/k->infinity` and density `1-o(1)`. This screens a global
Riemann--Roch basis change, not sparse auxiliary-variable circuits
or fast transforms for structured dense matrices. [pcc:unverified]

The rank corrections in that band admit an exact Brill--Noether
description. Write `s=m-t`, where `0<=t<=2g-2`, and let
`W_h subset Pic^h(C)` be the classes with a nonzero section.
For `t<=g-1`, the row rank is below `min(s,r)=r` exactly when
`L(-A) in W_t`. For `t>=g-1`, Riemann--Roch gives

`h^0(L(-A))=t-g+1+h^0(K_C tensor L(-A)^(-1))`,

so the row rank is below `min(s,r)=s` exactly when
`K_C tensor L(-A)^(-1) in W_(2g-2-t)`. At `t=g-1` the two
descriptions agree. A uniform target makes either degree-`h`
class uniform in `Pic^h(C)(F_p)`, which has `N` elements.
Consequently, for any fixed distinct base, the expected number of
exceptional `s`-subsets over a uniform target is exactly

`binom(K,m-t)*#W_(min(t,2g-2-t))(F_p)/N`.

For fixed genus, `#W_h(F_p)=Theta_g(p^h)` when `0<=h<=g-1`.
In the polylogarithmic base schedule the expectation is therefore
`Theta_g(p^h*(m/K)^t)`, with `h=min(t,2g-2-t)`.
The desired outer layer `t=0` has constant expected count; the
middle `t=g-1` has `p^(g-1+o(1))` exceptional subsets; the
opposite outer layer `t=2g-2` has `o(1)` expected count.
Thus the constant-width rank correction is still highly
nonuniform across layers. Traversing all middle-layer anomalies
does not meet the `p^o(1)` budget; a compressed target-conditioned
calculation remains the missing step. [pcc:unverified]

The outer adjacent layer already shows the cost of a naive
partial-divisor search. Take `s=m-1`. A nonzero kernel section has
a residual degree-one divisor, hence a unique rational curve point
`R`; conversely, each equality between the target class and an
`(m-1)`-subset plus a rational point gives that section. For any
fixed distinct base of size `K` and uniform target, the expected
number of such partial pairs `(A,R)` is exactly

`binom(K,m-1)*#C(F_p)/N`.

Each full `m`-subset witness gives exactly `m` extendable partial
pairs, so the expected fraction of partial pairs whose residual
point is an unused base point, under incidence-weighted sampling,
is exactly

`m*binom(K,m) / (binom(K,m-1)*#C(F_p))
 = (K-m+1)/#C(F_p) = p^(-1+o(1))`.

Thus uniform sampling of partial solutions followed by a base
membership test needs `p^(1-o(1))` partials for constant success.
The ratio does not constrain a target-conditioned method that
selects unusually extendable partials without enumerating them.
[pcc:unverified]

Two direct birthday-style uses of this matroid identity retain a
positive exponent. First split `m=a+b` with `a,b=m/2+O(1)` and
enumerate half-subset row spans. For the polylogarithmic base
schedule, Stirling gives

`log binom(K,a)=(g/2+o(1))*log p`, and likewise for `b`.

Thus even constructing both complete half-lists costs
`p^(g/2+o(1))`, the generic-group square-root exponent. On a
unique-witness instance, exchangeability makes its support uniform
among the `m`-subsets. A target-independent sampled `a`-subset lies
inside that support with probability
`binom(m,a)/binom(K,a)=p^(-g/2+o(1))`, giving the same cost for
independent half-list sampling. This does not lower-bound a
target-conditioned way to generate promising halves.
[pcc:unverified]

Second, randomly project the `r`-dimensional row space to `k<r`
dimensions and look for an early projected rank drop. Let `h` be
the unique nonzero witness functional up to scalar, annihilating
its `m` rows. Its hyperplane descends through a projection `pi`
exactly when `h` belongs to the image of the dual map `pi^*`.
For a uniform `k`-dimensional dual image this probability is

`(p^k-1)/(p^r-1) = p^(k-r)*(1+o(1))`.

Even dropping one dimension therefore preserves the witness
hyperplane in only `O(1/p)` random projections. A
`p^o(1)` collection of independent target-blind projections
misses it with probability `1-o(1)`. A useful multi-block
rank-merging method needs a target-conditioned projection or a
state that preserves the full functional without explicitly
enumerating the half-lists. These calculations screen the stated
birthday constructions, not every matroid algorithm.
[pcc:unverified]

An alternative **high-multiplicity oracle** avoids colorings. In the
oriented point chart with affine coordinates `s in F_p^n`, put
`P(s)=prod_(i=1)^K ell_i(s)`, and define the Hasse derivative
`D^[alpha]P(s)` as the coefficient of `z^alpha` in `P(s+z)`.
For `m>=2g`, the degree-`m` residual linear system is basepoint-free,
so no evaluation form is identically zero. Because each `ell_i` is
affine linear, the multiplicity of `P` at a
geometric chart point equals the number of vanishing sampled
evaluations. A nonzero target-conditioned section has at most `m`
such zeros. Thus the equations

`D^[alpha]P(s)=0 for every |alpha|<m`

hold **exactly** at the desired regular representations. Their number
is `M=binom(n+m-1,n)=4^(m+o(m))=p^o(1)`. Maintaining the Taylor
coefficients of `prod_i (ell_i(s)+L_i(z))` through total `z`-degree
`m-1` uses `O(K*n*M)` coefficient-ring operations, where `L_i` is
the linear part of `ell_i`; this is a `p^o(1)` arithmetic-circuit
description including its construction. It is not an evaluation or
solution algorithm for the common zeros. [pcc:unverified]

The local high-multiplicity scheme is reduced at a regular witness.
Let `S` be its `m` zero factors and set
`H(z)=prod_(i in S) L_i(z)`. The linear parts of the equations with
`|alpha|=m-1` are the coefficients of the directional derivative
`D_v H(z)` as the chart point moves by `v`. If all those linear parts
vanish along `v`, then `D_v H=0`. For sufficiently large `p>m`, factor
`H` into distinct linear factors with multiplicities less than `p`;
dividing by each factor to one less than its multiplicity and then
reducing modulo that factor shows its linear form annihilates `v`.
The witness evaluation forms span the `n` chart
directions by the divisor-degree argument above, so `v=0`. Hence
the Jacobian has rank `n` at every regular witness; on the signed
unique event the high-multiplicity system has one reduced geometric
point. A solver must still find that point and certify empty instances
in `K^(O(1))*2^(O(m))` total work. Standard expanded elimination can
again encounter `p^(g-o(1))` intermediate complexity. [pcc:unverified]

The full `4^(m+o(m))` Hasse list admits a **one-direction exact
set-theoretic compression**. Write each affine evaluation as
`ell_i(s)=a_i+L_i(s)`. For every nonconstant factor, choose
`v in F_p^n` with `L_i(v)!=0`. A uniform direction fails this test
with probability at most `K/p=o(1)`, and checking all `K` slopes
finds a suitable one in expected `O(K*n)` field operations. Constant
nonzero factors cannot vanish and need no test; basepoint-freeness
excludes constant-zero factors. Put
`C_(j,v)(s)=[t^j]P(s+t*v)` for `0<=j<m`.
At **every geometric chart point** `s`, if exactly `h` evaluations
vanish there, each of those factors contributes exactly one power
of `t`, while the others are units at `t=0`. Hence
`ord_t P(s+t*v)=h`, and the `m` equations `C_(j,v)(s)=0` hold exactly
when `h=m`. Their truncated-product circuit has `O(K*m)` gates.
This equality includes extension-field points; it is an equality of
zero sets, not of scheme structures or solving costs.
[pcc:unverified]

The same directional equations give a **prefix-root obstruction** to
enumerative solving. Set `n=m-g` and
`L=O((m+g)P_0-D)`, so `deg L=m` and, for `m>2g-2`,
Riemann--Roch gives `dim H^0(L)=n+1`.
For every `n`-subset `A` of the `K` distinct sampled rational
points, the evaluation map `H^0(L)->F_p^A` has `n+1`
input dimensions and at most `n` output dimensions. Rank-nullity
therefore gives `h^0(L(-A))>=1`. Hence some `F_p` projective
section vanishes on `A`. Any nonzero section of `L` vanishes at
no more than `m` distinct sampled points, and therefore accounts
for at most `binom(m,n)=binom(m,g)` such subsets. Counting section--subset
incidences gives at least

`binom(K,n)/binom(m,g)
 = g!*binom(K,m)/((K-m+1)*...*(K-m+g))`

distinct `F_p` projective sections vanishing at `n` or more base
points. For the constant-supply polylogarithmic schedule
`binom(K,m)=Theta(p^g)` and `K=p^o(1)`, this lower bound is
`p^(g-o(1))`. A fresh uniform nonzero chart-normalizing linear
functional retains at least half of these sections with probability
`1-O(1/p)`: each fixed projective section is excluded with
probability at most `1/p`, so Markov applies to the excluded count.
For any transversal direction as above, the first `n` equations
`C_(0,v)=...=C_(n-1,v)=0` hold exactly at chart sections with at
least `n` zero factors. Thus a solver that explicitly lists all
roots of this natural prefix already spends `p^(g-o(1))` time,
even though the final `m`-equation output can be constant sized.
This is a bound on exhaustive prefix resolution, not on a
simultaneous circuit solver, a different equation order, or
target-conditioned selection of one promising prefix root.
[pcc:unverified]

More generally, for `k<=n`, the same evaluation-map rank bound
gives `h^0(L(-A))>=n-k+1` for each `k`-subset `A`. Counting
projective-section--subset incidences as above yields at least

`((p^(n-k+1)-1)/(p-1))*binom(K,k)/binom(m,k)`

distinct `F_p` projective sections with at least `k` base zeros.
This gives an exact lower-bound hierarchy for the directional
prefix through `k=n`; rank-nullity no longer forces a kernel at
`k=n+1`. The residual line bundle then has degree `g-1`, so
Riemann--Roch likewise does not guarantee a section. One possible
route is therefore to jump directly across this threshold by a
compressed test for the last `g` zeros, without constructing the
degree-`g` prefix fiber. Such a test must handle empty targets within the same
`p^o(1)` budget. [pcc:unverified]

There is a **pencil completion oracle** at one step before this
threshold. Fix `C`, an `(n-1)`-subset of the sampled base, and
suppose `V_C=H^0(L(-C))` has dimension exactly two. Compute a
basis `s_0,s_1` by linear algebra. For every sampled point
`P_i` outside `C`, form its restricted evaluation row
`e_i=(s_0(P_i),s_1(P_i)) in F_p^2`. Let `z` be the number of
zero rows, and bucket the nonzero rows by their projective
proportionality class in `P^1(F_p)`. A nonzero section of `V_C`
annihilates exactly the zero rows and one projective bucket:
in dimension two its kernel is one row line. Consequently a
target representation containing `C` exists exactly when

`z + max_bucket_size >= m-(n-1)=g+1`,

where the maximum over no nonzero-row buckets is zero. When
`z>=g+1`, any nonzero pencil section would already supply the
required sampled zeros (the gonality bound below in fact excludes
this case). The equivalence uses the fact that a
nonzero section of degree `m` cannot have more than `m`
distinct zeros.

The corresponding section and its sampled zeros are then recovered
from the perpendicular line in `O(K*poly(m,log p))` work, and
Jacobian addition verifies the target. This also handles sampled
base points common to the pencil through `z`; it assumes only
`dim V_C=2` and proper local evaluations. For a unique witness,
uniformly guessing such a prefix `C` hits its support with
probability `binom(m,n-1)/binom(K,n-1)=p^(-g+o(1))`
in the square-log schedule. The cheap **completion** therefore
does not supply a cheap **prefix finder**. A compressed search
over these projective-row collisions is a distinct target-conditioned
lead; no `p^o(1)` algorithm for that search is known.
[pcc:unverified]

The **base-divisor/gonality refinement** makes the bucket test
more precise. Regard `V_C` as a pencil in the degree-`g+1` line
bundle `L(-C)` and let `B_C` be its geometric common zero divisor,
of degree `b`. Removing `B_C` gives a basepoint-free pencil and
a map `C_curve -> P^1` of degree `d=g+1-b`. If the curve has
geometric gonality `gamma`, then `d>=gamma`. The `z` sampled zero
rows account for at most `b` common base points, and a nonzero
row bucket contains at most `d` distinct sampled points from one
fiber. Thus `z+max_bucket_size<=g+1`; equality at a
representation requires `z=b` and a complete reduced rational
fiber of size `d` in the sampled base. In particular a winning
bucket has size at least `gamma`. For an odd-degree hyperelliptic
curve, the `d=2` map is the hyperelliptic double cover, so its
fibers are conjugate pairs or ramified double points. A sampled
base containing at most one point per abscissa cannot contain a
full reduced degree-two fiber; the `d=2` completion branch is
absent. If both conjugate points are instead admitted to the
base, the degree-two branch still gives no new target relation:
`P+iota(P) ~ 2*P_0` on the odd-degree hyperelliptic model.
At a winning prefix, `z=b=g-1`, so its zero divisor consists of
the prefix `C`, the `g-1` sampled common base points, and one
conjugate pair. Deleting that pair leaves an `(m-2)`-point
representation of the same Jacobian target. Any speedup from this
branch therefore needs a faster solver for the shorter
representation, not just access to both branches above `x`.
This removes one exceptional shortcut, while typical
prefixes with `b=0` still require a `g+1` bucket. Computing or
using the base-divisor stratum across all prefixes remains open.
[pcc:unverified]

For a fixed prefix `C`, the nonzero rows also define a homogeneous
binary polynomial
`F_C(U,V)=prod_(i notin C, e_i != 0) (U*s_0(P_i)+V*s_1(P_i))`.
Its projective roots are the row buckets, with multiplicities equal
to bucket sizes. Thus a prefix finder could seek a `C` for which
`F_C` has a root of multiplicity at least `g+1-z`, using Hasse
derivatives to handle all characteristics. The product and its
repeated-root test are cheap **after** `C` is supplied; eliminating
the `p^(g+o(1))` candidate prefixes from this test is the open
step. For a **precommitted prefix index set**, there is an
average-base bound that needs no independent-row heuristic.
Sample `K` distinct rational curve points uniformly without
replacement, independently of a fixed target, and write
`M=#C_curve(F_p)=p+O_g(sqrt(p))`. Conditional on the prefix
points and on `dim V_C=2`, the remaining `R=K-|C|` points are
still uniform without replacement. Remove the pencil's common
divisor of degree `b` and let its map to `P^1` have degree
`d=g+1-b<=g+1`. A remaining point lies in that divisor with
probability at most `b/(M-K)`. Conditional on one non-base
point, each further point lies in its map fiber with probability
at most `d/(M-K)`. Union bounds therefore give

`Pr(z>0 | prefix) <= R*b/(M-K)` and
`Pr(bucket of size >=r | prefix)
 <= binom(R,r)*(d/(M-K))^(r-1)` for `r>=2`.

In particular a fixed-prefix `g+1` bucket with `z=0` has
probability `p^(-g+o(1))`, and any nontrivial bucket or sampled
common zero has probability `O_g(K^2/p)=p^(-1+o(1))`.
The bound applies to prefixes selected independently of the
remaining point coordinates. It does not apply to a prefix
chosen after inspecting the whole sampled base.
[pcc:unverified]

For `g=2`, the dimension-two hypothesis is automatic:
`deg L(-C)=3>2g-2`, so Riemann--Roch gives
`h^0(L(-C))=2` for every prefix `|C|=m-3`. On an oriented
hyperelliptic base, the degree-two pencil branch above cannot
complete, and every successful prefix is detected by a triple
projective-row bucket in a basepoint-free degree-three pencil.
This is an exact genus-two oracle formulation, but scanning its
`binom(K,m-3)=p^(2+o(1))` prefixes is still too expensive;
cheap per-prefix completion does not improve the exponent.
[pcc:unverified]

Choosing the last triple **before** the prefix is an exact
self-reduction, not an immediate batch algorithm. For a genus-two
triple `T` of sampled points, `L(-T)` has degree `m-3` and,
for `m>=6`, dimension `m-4` by Riemann--Roch. Finding a section
whose remaining `m-3` zeros lie in the base is the same
target-conditioned representation problem with length `m'=m-3`
and the shifted line bundle `L(-T)`. There are only
`binom(K,3)=p^o(1)` triples to try, but each residual instance
still has `binom(K-3,m-3)=p^(2+o(1))` candidate supports in
the square-log schedule. A shared solver for the residual
instances could help; simply reversing the enumeration order
does not. [pcc:unverified]

The fixed-prefix bound yields a **score-only adaptive-query screen**
in genus two. Consider an algorithm that may use the target,
curve, random coins, and previous oracle replies, but may inspect
the sampled base only by submitting prefix index sets and reading
their pairs `(z,max_bucket_size)`. Along the transcript on which
every reply is `(0,1)`, its next prefix is predetermined by the
target and coins, independently of the random base. A union bound
over at most `Q` queries therefore makes the probability of any
nonflat reply at most `O(Q*K^2/p)`. A flat reply cannot complete a
genus-two representation, whose threshold is three. Thus a
solver that outputs only sections completed from queried prefixes
has success at most `p^(-1+o(1))` when `Q=p^o(1)` in this
uniform-point model. Conditioning on the constant-probability
unique-witness event changes only the constant. For the
independently completed-fiber sampling construction above, its
joint `O_g(K/sqrt(p))` total-variation bound transfers the
conclusion with success at most `p^(-1/2+o(1))`. This does not
bound algorithms that read point coordinates, full evaluation
rows, or other target-conditioned information; those may choose
prefixes correlated with the remaining points. [pcc:unverified]
[pcc:unverified]

The earlier **low-degree equality-tree selector bound** also applies
at the pencil prefix size `a=n-1=m-g-1`. On its fixed balanced
base, a generic leaf emitting one prefix hits a uniform unique
witness with probability at most
`(8/3+o(1))*binom(m,a)/binom(K,a)=p^(-g+o(1))`.
If the selector makes at most `Q` zero/nonzero tests of
theta-rational functions of degree at most `d` along its generic
path, exceptional branches contribute at most `O_g(Qd/p)`.
For `Q,d=p^o(1)`, even `p^o(1)` repeated selectors have
success `p^(-1+o(1))`, so this restricted decision model cannot
provide the missing prefix finder. This uses only the
hypergeometric hit count, which is valid for this `a` even when
the dimension-removal range `a<=m-2g+1` is unavailable.
High-degree small circuits, auxiliary roots, and field-value
comparisons remain outside the bound. [pcc:unverified]

A target-blind random affine slice does not make that jump cheaply.
For any final chart zero set of size `Y` and `1<=d<=n`, one uniform codimension-`d`
affine slice contains a fixed zero with probability `p^(-d)`.
After `T` independent slices, the union bound makes the chance of
meeting any zero at most `T*Y/p^d`. If `T,Y=p^o(1)` and `d>=1`,
this tends to zero. Thus random restriction can help only if its
slice is chosen using target-conditioned geometry; this bound does
not screen such a construction. [pcc:unverified]

Sampled-point **anchors** behave differently from uniform affine
slices, but have a precise tradeoff. On a unique-witness instance,
let `S` be its `m` sampled zero points. If `a` distinct anchors are
chosen uniformly from the `K` sampled points and their evaluation
forms are set to zero, the restricted chart retains the witness with
probability exactly

`Pr(A subset S)=binom(m,a)/binom(K,a)`.

For `a<=m-2g+1`, the anchored line bundle has degree
`m-a>=2g-1`, so Riemann--Roch gives
`dim H^0(L(-A))=m-a-g+1`; these anchors really remove `a`
section dimensions. In the square-log base schedule,
`m=(g+o(1))*log(p)/loglog(p)` and `K=(1+o(1))*(log p)^2`.
For any fixed `0<c<1`, choosing `a=floor(c*m)` has survival
probability `p^(-c*g+o(1))`, since
`log(binomial(m,a)/binomial(K,a))
 = -a*log(K/m)+O(m)` and
`m*log(K/m)=(g+o(1))*log p`.
Conversely, `a=o(m)` gives survival probability `p^-o(1)` but
leaves `(1-o(1))*m` section dimensions. Thus uniform anchors
cannot both remove a fixed fraction of the section variables and
preserve a witness with `p^-o(1)` probability. A target-conditioned
anchor selector retaining `a=floor(c*m)` anchors in `p^o(1)` trials
would need a `p^(c*g-o(1))` improvement in hit probability over
uniform anchors. This screen makes no claim about such selectors or
about nonlinear restrictions. [pcc:unverified]

The same obstruction applies to any **target-independent** anchor
selector on a fixed base with a constant fraction of unique
`m`-subset sums. Let `U` be the `m`-subsets whose sum has no other
`m`-subset representation, and assume
`|U|>=c*binom(K,m)` for constant `c>0`. A uniform target
conditioned to have exactly one representation selects `S` uniformly
from `U`. For any `a`-subset `A` chosen using the entire base but
without the target,

`Pr(A subset S | unique target, base)
 <= binom(K-a,m-a)/|U|
 <= c^(-1)*binom(m,a)/binom(K,a)`.

The same bound holds for a randomized target-independent selector
by averaging over its choices. Thus base-coordinate ranking alone
does not change the exponent of the anchor hit rate on these bases.
The bound does not apply when `A` uses the target, which is exactly
the missing partial-support oracle. [pcc:unverified]

There is a **local target-information screen** even for a selector
that reads the target. In the planted model, draw independent
uniform curve points `P_1,...,P_K`, choose a uniform `m`-subset
`S` independently, and set `T=sum_(i in S)[P_i-P_0]`. Fix
an index set `I` of size `a<=m-2g-2` before seeing the base.
Conditional on its point coordinates and on any membership
pattern `J=S intersect I`, the target is a known translate of
the sum of `m-|J|>=2g+2` independent uniform curve points.
The pointwise character bound above gives, uniformly in every
target class,

`Pr(T=t | P_I, S intersect I=J)
 = (1+O_g(N*delta^(2g+2)))/N
 = (1+O_g(1/p))/N`.

Every mixture over membership patterns has the same bound.
Bayes' rule therefore yields

`Pr(I subset S | T=t, P_I)
 <= (1+O_g(1/p))*binom(m,a)/binom(K,a)`.

Indeed any event depending only on `S intersect I` has its
posterior changed by at most the same relative factor. The
target and the proposed anchor coordinates alone do not supply
the `p^(c*g)` enrichment needed for `a=c*m` when
`0<c<1` and `m-a>=2g+2`. The statement concerns the planted,
independent-point law and a fixed inspected index set. A solver
reading the **whole** sampled base, comparing features across
many candidate sets, or conditioning on a unique-witness event
can use correlations outside this local bound. [pcc:unverified]

There is also a **near-witness residual-overlap screen** for
local anchor walks. In the planted independent-point model,
let `S` be the `m`-point witness, choose an omitted divisor
`E` of `g+t` witness points, and form an anchor by retaining
`S-E` and replacing the other `t` positions by distinct
wrong rational curve points `Q_1,...,Q_t` sampled uniformly
outside `S`. Its degree-`g` residual bundle is

`L_res ~= O(E-Q_1-...-Q_t)`.

Fix `P in E` and put `F_P=O(E-P)`, of degree
`d=g+t-1`. Suppose `h^0(F_P)=t`, equivalently that this
line bundle is nonspecial. At each of the `t` random wrong
points, a nonzero current section has at most `d` rational
zeros, so the point is a basepoint of the current section
space with conditional probability at most
`d/(M-m-t)`. Otherwise the section-space dimension drops
by exactly one. A union bound gives

`Pr(h^0(L_res(-P))>0 | S,E,P)
 <= t*(g+t-1)/(M-m-t)`.

Thus, if every `F_P` for `P in E` is nonspecial, the chance
that **any** residual section contains an omitted witness
point is at most

`(g+t)*t*(g+t-1)/(M-m-t)=p^(-1+o(1))`

when `t,m=p^o(1)`. The nonspecial premise is automatic for
`t>=g`, since `deg F_P>=2g-1`. For smaller `t` it is an
explicit condition on the planted witness. In particular,
when `t=1` and `h^0(F_P)=1`, its unique zero divisor is
exactly `E-P`, contained in `S`; a wrong point outside `S`
can never leave a residual section containing `P`. For a
genus-two oriented hyperelliptic base, every distinct pair
of witness points is nonconjugate, so this one-swap zero
overlap holds for every omitted `P`. The correct anchor,
by contrast, has all `g` omitted witness points in its
residual divisor. [pcc:unverified]

This is a statement about random wrong-point replacements
and overlap with the *omitted witness*, not a lower bound on
all target-aware anchor algorithms. A solver may inspect the
whole base, use non-overlap coordinate features, or choose
wrong replacements nonuniformly. It also does not make the
omitted witness points available to an algorithm as a score.
[pcc:unverified]

Nor does simply **deduplicating degree-`g` residual divisors** collapse
the prefix family on a typical sampled base. For every `n`-subset
`A`, choose any nonzero `F_p` section of `L(-A)`, whose existence
was proved above, and write its zero divisor as `A+R_A` with
`deg R_A=g`. If `R_A=R_B` for two subsets, then
`A+R_A ~ L ~ B+R_B`, so `[A]=[B]` in the Jacobian. This implication
holds for every target line bundle and every choice of sections,
including when `h^0(L(-A))>1`. [pcc:unverified]

For `K` independent uniform sampled points put `M=binom(K,n)`.
The expected number of ordered distinct pairs of `n`-subsets with
equal Jacobian sums is exactly

`M*sum_(k=1)^n binom(n,k)*binom(K-n,k)*c_k`,

where `c_k` is the pair-collision probability proved above.
For `k<=g`, its contribution is
`O_g(M*(n*K)^g/p)=M*p^(-1+o(1))` because `K,n=p^o(1)`.
For `k>=g+1`, summing `c_k<=(1+o(1))/N` over at most
`M-1` partners per subset bounds the contribution by
`(1+o(1))*M*(M-1)/N`. In the polylogarithmic constant-supply
schedule, the displayed binomial identity above gives
`M/N=Theta_g((m/K)^g)=o(1)`. Therefore the expected collision-pair
count is `o(M)`, and Markov shows that `1-o_p(1)` of the
`n`-subset sums are unique. On such a base, for **every target**
and every selection of one section per subset, the `R_A` include
`(1-o_p(1))*M=p^(g-o(1))` distinct effective degree-`g`
divisors. Deduplication by equal residual divisors cannot shrink
an explicit prefix list to `p^o(1)`. A compact implicit map or
target-conditioned shortcut remains possible. [pcc:unverified]

There are in fact no hidden extension-field zeros in this *oriented,
rational-point* section scheme. Let
`L=O((m+g)P_0-D)`, of degree `m`, and let `E` be any `m` distinct
sampled rational points at which a geometric section vanishes.
Then `H^0(L(-E))` is a nonzero section space of a degree-zero line
bundle. On a smooth connected curve, such a space is exactly
one-dimensional: a nonzero section has an effective zero divisor of
degree zero and therefore vanishes nowhere. Since `L`, `E`, and the
evaluation matrix are defined over `F_p`, the one-dimensional
kernel descends to an `F_p` projective line. Thus every geometric
root in an `F_p` normalization chart is an `F_p` point and
corresponds to one subset; a section cannot vanish at more than
`m` distinct sampled points. For a transversal direction, an empty
`F_p` chart therefore has no geometric roots and its directional
ideal is the unit ideal by the Nullstellensatz. This identifies the
required certificate, but supplies no small-degree certificate or
fast way to construct it. It assumes the proper residual
line-bundle evaluations; raw hyperelliptic formulas at points in
the target divisor need local cancellation before use.
[pcc:unverified]

One direction need not make the witness scheme reduced: at an
`m`-zero witness only the equation with `j=m-1` can have nonzero
linearization. To restore local rank, draw `R=n+2` independent
directions **conditioned on** `L_i(v)!=0` for every nonconstant
factor. All `R*m=O(m^2)` equations retain exactly the full Hasse
geometric zero set. At a regular witness, with
`H(z)=prod_(i in S)L_i(z)`, the differential of `C_(m-1,v)` along
`w` is a nonzero fixed scalar times `D_w H(v)`. For nonzero `w`,
this homogeneous degree-`m-1` polynomial is nonzero by the full
Hasse rank proof. Schwartz--Zippel and conditioning show that one
accepted direction annihilates it with probability at most
`(m-1)/(p-K)`. A union bound over nonzero `w in F_p^n` gives
`p^n*((m-1)/(p-K))^R=p^(-2+o(1))` local rank failure for a fixed
witness, and still `o(1)` for `p^o(1)` witnesses. The `R` truncated
products cost `O(K*m*(m-g+2))=p^o(1)` circuit gates. The compressed
system has the correct geometric zero set and, with high probability,
reduced regular witnesses; an algorithm to find or exclude its roots
in `p^o(1)` total work is still missing. [pcc:unverified]

Even the possibly nonreduced **one-direction final scheme** has a
small local length. Fix a geometric witness `s_0` with exactly `m`
zero factors indexed by `S`, and a transversal direction `v`.
Write local chart displacement `z=s-s_0` and
`ell_i(s_0+z+t*v)=a_i*(t+y_i(z))` for `i in S`, where
`a_i=L_i(v)!=0` and each `y_i` is a linear form. The remaining
factors multiply to a unit in the local ring at `(z,t)=(0,0)`.
Multiplication by that unit is invertible modulo `t^m`, so the ideal
of the first `m` directional Taylor coefficients has the same local
ideal as the coefficients of
`prod_(i in S)(t+y_i(z))`: the elementary symmetric equations
`e_1(y)=...=e_m(y)=0`. The witness evaluations span all `n` chart
directions, so `z -> (y_i(z))_(i in S)` is an injective linear map.
The local algebra is therefore a quotient of
`k[y_1,...,y_m]/(e_1,...,e_m)`, the symmetric-group coinvariant
algebra of dimension `m!` over the geometric residue field `k`.
Its local length is at most `m!` in any characteristic. In the
explicit schedule, `m!=exp(O(m log m))=p^o(1)`. [pcc:unverified]

Every geometric solution of the transversal system specifies `m`
distinct stored rational points and hence one target-conditioned
section line, so the affine zero set is finite. If it has `Y`
geometric points, the total final quotient dimension is at most
`Y*m!`. On the signed unique event this is at most `m!`; on any
positive-density regime with `Y=p^o(1)` it is still `p^o(1)`.
The [finite one-direction control](unique_thinning_elimination_limit.md)
has local length two, while four directions reduce it to one.
This bounds the **final** algebra, not the cost of constructing it:
ordinary elimination can still traverse the `p^(g-o(1))` partial
component family or require large empty-instance certificates.
[pcc:unverified]

There is an immediate **dense Macaulay degree floor** despite that
small final length. Let `K'` be the number of nonconstant evaluation
forms on the affine chart and assume `m<=K'<p`. For a transversal
direction `v`, write chart points on its line as `s=u*v`. The
highest-degree part of the coefficient
`C_(j,v)(u*v)=[t^j]P((u+t)*v)` is a nonzero scalar times
`binom(K',j)*u^(K'-j)` for `0<=j<m`; the scalar is the product of
the nonzero slopes and constant nonzero factors. As `K'<p`, the
binomial coefficient is nonzero modulo `p`. The total degree of
`C_(j,v)` is therefore exactly `K'-j`, so the lowest-degree input
equation has degree `D_0=K'-m+1`. A standard dense monomial-basis
Macaulay matrix for these **expanded coefficient equations** has no
rows before degree `D_0`, and at its first possible degree already
has `binom(n+D_0,n)` columns. [pcc:unverified]

For a uniform affine normalization, a fixed evaluation form becomes
constant only when the normalizing functional is proportional to it,
with probability `O(p^(-n))`; the union bound makes `K'=K` with
probability `1-o(1)`. Under the explicit schedule, `K>>m^2`,
`n=m-g`, and
`log binom(n+K-m+1,n)=g*log p-o(log p)`.
Thus the ordinary dense Macaulay representation reaches
`p^(g-o(1))` columns before its first equation row. This screens
that **expanded** implementation, not sparse, circuit-aware, or
graded methods that avoid allocating the monomial basis.
[pcc:unverified]

A different parameter choice creates a precise **low-degree circuit
window**. Keep `L=log p`, put `b=L^(1/3)`, `B=ceil(exp(b))`, and set

`m=ceil(g*L/b + 3*g*L*log(L)/b^2)`,
`q=(p^g/(2*binom(B,m)))^(1/m)`.

Stirling's formula, with `m^2/B=o(1)`, gives
`log q=-(7/3)*log L+O_g(1)`. Thus `0<q<1`,
the mean kept size is `qB=exp(b-O(log L))`, and the random kept size
`K=(1+o_p(1))*qB` satisfies `K/m^2 -> infinity` in probability.
The same factorial-moment proof yields `lambda=1/2+o(1)` and the
unique-witness lower bound `1/4-o(1)`. Here
`m=g*L^(2/3)*(1+o(1))`, while `log K=Theta(L^(1/3))=o(m)`.
Sampling, thinning, and verification remain `p^o(1)`.
[pcc:unverified]

Compute the Taylor coefficients for `R=n+2=O(m)` accepted
transversal directions by balanced binary product trees. Introduce
at most `V=O(R*K*m)=O(K*m^2)` coefficient gate variables;
each internal convolution equation is quadratic and has `O(m)`
terms, and each tree has `O(log K)=O(b)` coefficient layers. If
each `O(m)`-term sum is implemented with binary addition gates,
ordinary arithmetic-circuit depth is `O(log K*log m)`. All the trees retain
the exact geometric zero set, while their regular roots are reduced
with high probability under the rank calculation above. This is a
bounded-degree `p^o(1)`-size polynomial-system encoding of the exact
oracle.
If a **complete** Macaulay-style algorithm for this encoding, including
empty instances, had solving degree `D=O(log K)=O(b)` and work
polynomial in its monomial matrix size, then

`log binom(V+D,D)=O(D*log(V+D))=O(b^2)=O(L^(2/3))=o(L)`.

Its setup, solve, and the order-free relation framework would all
fit `p^o(1)` work. No depth-to-solving-degree theorem is known here:
coefficient-layer depth `O(b)` alone does **not** imply degree
`O(b)`. A degree
`Theta(m)` would instead give `log binom(V+Theta(m),Theta(m))`
of order `m*b=Theta(log p)`, recovering a positive exponent.
The earlier [semi-regular branch analysis](semiregular_branch_barrier.md)
predicts a linear-in-dimension degree for a different branch-product
encoding; it is a warning model, not a theorem for these gate equations.
The next proof obligation is a curve-specific `o(m)` degree bound or
a circuit solver avoiding that Macaulay matrix altogether, with
empty-instance cost included. [pcc:unverified]

The window extends to any **fixed polynomial** degree bound in tree
depth. For fixed `0<alpha<1`, choose `b=L^alpha` and
`m=ceil(gL/b + A*L*log L/b^2)` with fixed
`A>g*(1-alpha)`, then define `B` and `q` as above.
The same Stirling calculation gives
`q=L^(1-alpha-A/g+o(1))`, `K=exp(b-O(log L))` with high
probability, and `m~gL/b`. If the complete solving degree were
`O(b^d)` for a fixed `d>=1`, choose `alpha<1/(d+1)`;
then the quadratic-gate Macaulay log-size would be
`O(b^(d+1))=o(L)`. This only tunes the supply conditional on a
solver theorem; it supplies no bound on that degree. [pcc:unverified]

The polylogarithmic-base schedule above sharpens the same
**conditional** circuit-degree window. Its kept size is
`K=(1+o_p(1))*L^2`, its length is `m=(g+o(1))*L/log L`, and the
`R=m-g+2` directional product trees have
`V=Theta_g(K*m^2)=Theta_g(L^4/(log L)^2)` quadratic coefficient
variables. They have `O(log L)` coefficient layers and
`O((log L)^2)` binary arithmetic-circuit depth. If a complete
positive-and-empty solver had solving degree
`D=o(L/log L)=o(m)` and work polynomial in the dense monomial
matrix for this **gate-variable** encoding, then

`log binom(V+D,D)=O(D*log L)=o(L)`.

All setup and the order-free relation framework would then fit
`p^o(1)` total work. In contrast, `D=Theta(m)` gives
`log binom(V+D,D)=Theta(L)` for this matrix. The small circuit and
the `o(m)` degree condition are exact quantitative targets; no
theorem establishes that degree bound or an alternative fast
solver. The expanded equations still have the separate dense
Macaulay floor. [pcc:unverified]

The affine normalization can be randomized without losing the
representation supply. For a target class represented by a degree-`g`
effective divisor `D`, take
`V=H^0(C,O((m+g)P_0-D))`, of dimension `m-g+1` when
`m>2g-2`. A nonzero witness is a projective line `[s] in P(V)`.
Choose a uniform linear functional `tau in V^*` and use the affine
slice `tau(s)=1`. For any fixed witness line, `Pr(tau(s)=0)=1/p`;
for `Y` distinct witness lines, a union bound gives failure at most
`Y/p`. In particular the unique signed event survives with
probability `1-1/p`, and all `Y=p^o(1)` regular solutions survive
with probability `1-o(1)`. Evaluating the recovered normalized
section at every stored point identifies its exactly `m` zeros;
Jacobian addition checks their target class in `p^o(1)` work.
[pcc:unverified]

Consequently, a uniform-target algorithm that solves **or certifies
emptiness** for the Hasse circuit on a constant fraction of sampled
bases, with `K^(O(1))*2^(O(m))*poly(log p)` expected total work per
call including the Riemann--Roch basis, normalization, circuit setup,
and all unsuccessful calls, would meet the inversion hypothesis in
the order-free relation framework below. The constant-density
unique-event bound and random normalization supply its success
probability; the separate larger indexed base supplies nearly
uniform known-coefficient masks; relation collection, exact linear
algebra, and final group verification then remain `p^o(1)`. No such
Hasse-circuit solver is established. [pcc:unverified]

The conditional solver need not certify empty calls. Fix a known cap
`W=p^o(1)` that includes each trial's setup and verification, and
interrupt a trial at that cap. Suppose a coordinate-input algorithm,
given only the solver base and target class for each call,
conditioned on a unique-witness random base/target pair, returns a
verified witness within the cap with probability at least
`delta=p^(-o(1))`. The unique-event bound gives average capped success
`q_0 >= (1/4-o(1))*delta=p^(-o(1))` over a fresh base and uniform
target. False outputs and nontermination outside the cap count as
failed trials. This is a sufficient interface, not an algorithm for
the capped search. [pcc:unverified]

It also respects the **fixed-base** relation requirement. Let `q_B`
be the capped success probability on a uniform target for a fixed
sampled base, including solver randomness. Since `E_B q_B>=q_0`,
at least `q_0/2` of bases have `q_B>=q_0/2`: otherwise the bound
`E_B q_B<=q_0/2+Pr_B(q_B>=q_0/2)` would contradict the mean.
Use a separate indexed mask base whose target law, conditional on
setup, is within `epsilon=o(q_0)` of uniform. On each good solver
base, the success probability per independent relation trial is at
least `q_0/3` for large `p`. If `D=p^o(1)` is the total indexed
factor-base size, cap one base attempt after
`ceil(6*(D+1)/q_0)` trials. Its expected accepted-row count is at
least `2*(D+1)`; a binomial lower-tail bound gives constant
probability of at least `D+1` rows. Restart the entire attempt on a
new solver base if it times out or the final group check fails.
The expected number of bases is `O(1/q_0)`. If base setup, exact
linear algebra, and final verification each cost `S=p^o(1)` per
attempt, the total bound is `O(D*W/q_0^2+S/q_0)=p^o(1)`.
This reduction
assumes independent capped trials and the order-free relation
framework's hidden-coefficient argument; it supplies no positive-
instance solver or new discrete-logarithm bound. [pcc:unverified]

### Single-map paired-fiber output and trace target

This paired base has constant-probability representation supply under
the preceding random-base experiment: couple each sampled `x_i` to a
fair independent sign, recover the signed thinned base, and use the
event that it has a unique representation. For fixed abscissae and
target, if `Y` counts regular unsigned norm-factor sections and `X`
counts those surviving a uniform independent signing, then exactly
`E_sign[X | x,T]=2^(-m)*Y`, since each section specifies one sign at
each of its `m` roots. Thus the expected unsigned solution count is
`2^m` times the signed count under the coupled distribution. Since
`m=o(log p)`, this output multiplicity is `p^o(1)` at the explicit
scale, but it is not a search-time bound. On the frozen `p=31,
K=9,m=4` control, unsigned Buchberger elimination used 792 S-pairs
versus 38 signed S-pairs, so the observed finite solver favored the
signed formulation. The open task is a `K^(O(1))*2^(O(m))` solver for
`U_(H,C)|A` that avoids enumerating `binom(K,m)` factors or incurring
larger intermediate elimination degree. [pcc:unverified]

The local-algebra argument above already makes every regular solution
of this squarefree norm-factor scheme reduced and `F_p`-rational.
Its geometric degree is therefore exactly `Y`, rather than a larger
hidden extension-field count. Under the coupled random experiment,
`E[Y]<=2^m*lambda=(1/2+o(1))*2^m`; the inequality allows discarded
chart exceptions. For fixed `g`, targets outside the regular degree-`g`
Mumford chart form a lower-dimensional locus, while collisions with
ramification or target support among `B=p^o(1)` sampled points have
probability `o(1)`. Markov's inequality gives
`Pr(Y>2^(2m))<=2^(-m-1)*(1+o(1))`. Combining this with the signed
unique-witness lower bound, a fraction at least `1/4-o(1)` of paired
instances have `1<=Y<=2^(2m)=p^o(1)` regular geometric solutions.
This bounds the **final quotient degree** on a positive fraction of
instances, not the degree or cost of intermediate elimination.
[pcc:unverified]

The distinction is quantitative. Long division keeps the equation
circuit at `O(K*m)` operations, but its expanded coefficient equations
can have degree `O(K)` in `n=m-g` variables. A generic degree-only
Bezout estimate for `n` equations is then `(O(K))^n`;
in the explicit regime, `n*log K=g*log p+o(log p)`, so that estimate
is `p^(g+o(1))`. The actual reduced zero-dimensional quotient has
only `p^o(1)` points on the positive-density instances above.
An output-sensitive solver still needs a bound on intermediate
elimination degrees, or a way to work with the circuit without
expanding those varieties. [pcc:unverified]

One exact output-sensitive reduction turns this gap into a trace
computation target. Let `R` be the coordinate algebra of the **regular
saturated** norm-factor scheme, with `Y<=2^(2m)<p` reduced rational
points and chart coordinates `z_1,...,z_n`, `n=m-g`. Choose a uniform
linear form `ell=sum_i alpha_i*z_i`. With probability at least
`1-Y*(Y-1)/(2p)`, its values on the points are distinct. If one can
compute the exact traces

`Tr_R(ell^j)` for `0<=j<=Y`, and
`Tr_R(z_i*ell^j)` for every `i` and `0<=j<Y`,

then `Tr_R(1)=Y` gives the output count, Newton identities recover
`P(T)=prod_(z in V)(T-ell(z))` from the first power sums, and
finite-field factorization lists its `Y` distinct roots. For each `i`,
the mixed traces form a Vandermonde system with unknowns `z_i` at
those roots; solving it recovers every section. Verification by
`U_(H,C)|A` and Jacobian addition completes extraction in
`poly(K,m,Y,log p)=p^o(1)` further work. Thus a method that constructs
these traces in `p^o(1)` **total** work, including saturation and
quotient setup, would provide the missing inverter on this positive-
density regular regime. No such trace algorithm is supplied; the
small final degree alone does not compute the traces. [pcc:unverified]

A direct univariate-residue shortcut does not yet construct these
traces. For a fixed section `z`, write `A=Q_z*U_z+R_z` in `F_p[X]`.
At every norm-factor solution `R_z=0`, so `A/U_z=Q_z` has no finite
pole and all its finite residues vanish. The different differential
`U_z'(X)/U_z(X) dX` has residue `1` at each selected abscissa, but
forming it already requires the unknown `U_z`. Summing this
differential over the regular solution set `V` gives the exact
identity

`sum_(z in V) U_z'(X)/U_z(X) = L'(X)/L(X)`, where
`L(X)=prod_(z in V) U_z(X)=Norm_R(U(X))`.

The locator `L` has degree `m*Y=p^o(1)` on the positive-density
regime above, but evaluating this norm requires the multiplication
action of `U` on the unknown quotient `R`, or an equivalent
elimination procedure. Its small output degree is not a construction
cost bound. On a unique signed instance `L=U_z`, so a genuinely
fast norm computation would invert directly. [pcc:unverified]

The standard multivariate-residue formula has the same setup gap.
If `n` equations `F_1,...,F_n` define exactly a reduced complete
intersection `V`, then summing local residues of
`h det(dF_i/dz_j)/(F_1...F_n)` gives `sum_(z in V) h(z)`.
The norm-factor system has `m>n=m-g` remainder equations. Replacing
them by `n` generic linear combinations can introduce roots that
violate the discarded equations. Already in one variable, the
overdetermined ideal `(z, z*P(z))` has the one-point quotient `(z)`,
while a generic combination `lambda*z+mu*z*P(z)` also vanishes at
the roots of `lambda+mu*P(z)`; for generic degree-`d` `P`, this
adds `d` geometric roots. This example does not prove the norm
system has such a blowup. It shows that residue extraction must
charge for selecting the exact saturated scheme rather than use its
small final degree as the setup bound. [pcc:unverified]

The full norm-factor condition has a small **equation circuit**. Because
`U_(H,C)` is monic in `X`, polynomial long division computes
`R_(H,C)(X)=A(X) mod U_(H,C)(X)` with `O(K*m)` additions and
multiplications in the coefficient ring of the `m-g` chart variables.
The `m` coefficients of `R_(H,C)` vanish exactly when `U_(H,C)|A`;
no division by a chart-dependent leading coefficient is needed.
This is a compact input description, not an `F_p`-point solver:
expanding or eliminating the coefficient equations may still cost
`p^Omega(1)`. In particular the single resultant
`Res_X(A,U_(H,C))=0` asks only for **one** common abscissa, whereas
the oracle needs all `m` norm roots in the sampled set. The next
discriminating task is to bound the cost of solving this complete
remainder circuit, without expanding its `binom(K,m)` possible
factors. [pcc:unverified]

A local Schur complement of this gate circuit is also cheap, but
only after a section is known. Write its gate equations in topological
order as `G_i=v_i-phi_i(z,v_<i)=0`, and its `m` output equations as
`R_j(z,v)=0`. The gate-by-gate Jacobian `D_v G` is unit triangular.
Eliminating the gate tangent variables gives the exact Schur
complement

`D_z R - D_v R*(D_v G)^(-1)*D_z G
 = D_z[R(z,phi(z))]`.

Forward or reverse automatic differentiation evaluates it in
`poly(K,m)` field operations at a supplied section, so it can
certify full local rank there. It does not construct a global Schur
complement of the polynomial ideal, list unknown sections, or certify
an empty call. The missing rank bound in lead 5 below concerns that
global elimination, not this local tangent calculation.
[pcc:unverified]

### Ten follow-on leads after the empty directional control

The finite positive and empty directional controls have similar
Buchberger S-pair counts. The next algorithm must account for both
outputs and avoid the expanded Macaulay floor. The following are
candidate constructions, not algorithms with established bounds;
each has a check that could retire it. [pcc:unverified]

1. **Circuit Nullstellensatz for empty calls.** Seek an identity
   `1=sum_j A_j*C_j+sum_h B_h*G_h`, where `C_j` are directional Taylor
   outputs and `G_h` are product-tree gate equations. Bound the
   certificate's *gate-variable* degree by `O(b^d)` for a fixed `d`
   on the alternate `b=(log p)^alpha` supply schedule. Test certificate
   degree separately on positive and empty frozen panels. A degree
   growing as `Omega(m)` closes this particular subexponential window.

2. **Output-sensitive border basis from the product tree.** Construct
   multiplication matrices only for the `Y*m!`-dimensional final
   algebra, using reductions represented as tree circuits. The
   essential claim is a `poly(K,m,Y*m!,log p)` setup including
   consistency tests. Compare intermediate coefficient ranks to the
   final quotient dimension; a rank near `binom(K,m)` defeats the
   output-sensitive claim. [pcc:unverified]

3. **Direct mixed-trace evaluation.** Recover the power and mixed
   traces needed for the separating-form reduction above from
   residues of `A(X)/U_(H,C)(X)` without building a Groebner basis.
   The test is whether the residue computation can eliminate the
   unknown chart variables in `p^o(1)` total work, including `Y=0`.
   Merely evaluating a trace *after* a quotient is known is circular.

4. **Low-rank separators in the balanced product tree.** Eliminate
   disjoint leaf blocks through a small interface carrying only their
   truncated Taylor coefficient vectors. A valid proof must bound the
   rank of each interface relation by `exp(O(b^d))`, independent of the
   number of possible leaf subsets. Measure exact separator ranks on
   success and empty controls; rank `binom(K,m)` kills this route.

5. **Concurrence search in the evaluation hyperplane arrangement.**
   Treat a representation as a chart point incident to at least `m`
   of the `K` hyperplanes `ell_i=0`, where chart dimension is `m-g`.
   Develop a finite-field incidence algorithm whose cost depends on
   the rare high-multiplicity vertices rather than all
   `binom(K,m-g)` generic intersections. A direct meet-in-the-middle
   enumeration still costs `K^((m-g)/2)=p^(g/2+o(1))` in the current
   schedule, so that is the explicit baseline to beat.
   [pcc:unverified]

6. **Dual-code short certificate.** View the selected section as a
   designed-distance codeword with `m` specified zeros. Search for a
   parity-check or locator certificate that identifies its zero set
   with only `poly(K,m)` syndrome operations. The certificate must be
   derivable from the public target and base without guessing a
   support. Ordinary information-set decoding retains the
   `p^(g+o(1))` intersection cost here. [pcc:unverified]

7. **Target homotopy with certified branch transport (retired in its
   fixed-base form).** The proposed transport from a known target
   representation to a requested one has no witness branch: each
   fixed `m`-subset has one fixed sum. Even allowing the base to move,
   an ordinary algebraic continuation remains on the graph of its
   starting subset, as proved below. A replacement would need a
   target-dependent way to change subset branches with `p^o(1)`
   charged work; no such step is known. [pcc:unverified]

8. **Structured abscissae with retained unique density.** Choose
   the subexponential sampled `x_i` from additive progressions so
   multipoint evaluation and product-tree transforms are fast, while
   orienting split fibers independently. Prove that the factorial
   moment uniqueness argument survives this structured sampling.
   Fast transforms alone reduce only polynomial factors, so the
   required second step is a solver-degree or separator-rank bound.
   [pcc:unverified]

9. **Closed-point batching.** Replace some rational leaves by fixed
   degree closed places and impose Frobenius-compatible zero blocks.
   Test whether this lowers chart-variable count or certificate
   degree while keeping a constant-density supply and total base
   enumeration `p^o(1)`. A norm equation that merely hides the
   former `m` constraints in extension coordinates is no gain.

10. **Coordinate-aware Wagner filters.** Build intermediate lists of
    Jacobian divisor classes with exact residue conditions preserved
    under Cantor addition, and prove their conditional distribution
    remains near uniform after each merge. The target-independent
    lists must each remain `p^o(1)` and still reach a constant fraction
    of target classes. Arbitrary coordinate hashes fail this closure
    requirement and the existing `H^2/N` final-coverage count.
    [pcc:unverified]

11. **Pencil repeated-root search.** Represent the degree-`g+1`
    completion test for each `(n-1)`-prefix by the repeated roots of
    `F_C` above. Seek a circuit that detects one heavy root over all
    prefixes in `p^o(1)` work, including an empty-target certificate.
    The baseline evaluates `p^(g+o(1))` prefixes, and constructing
    each `F_C` cheaply does not remove that search. A discriminating
    test is the rank of a shared resultant or derivative interface
    after two prefix blocks are joined. [pcc:unverified]

Even **support-selective zero-word interpolation** does not
implement lead 6 through the usual degree root-forcing step. Let
`L` be the degree-`m` section line bundle and let
`Q(Y)=sum_j Q_j*Y^j`, where
`Q_j in H^0(M tensor L^(-j))` for a line bundle `M` of degree
`D`. Assign any nonnegative integer multiplicities `s_i` at the
points `(P_i,0)`; setting some `s_i=0` selects a smaller
interpolation set. Local multiplicity forces `Q_j` to vanish to
order at least `max(s_i-j,0)` at `P_i`. If `Q_j` is nonzero, its
zero-divisor degree therefore gives

`D >= j*m + sum_(i=1)^K max(s_i-j,0)`.

For any section `f` whose sampled zero set is `S`, the degree
bound gives `|S|<=m`, and its interpolation score satisfies

`sum_(i in S) s_i
 <= j*|S| + sum_(i in S) max(s_i-j,0)
 <= j*m + sum_(i=1)^K max(s_i-j,0) <= D`.

This holds for the index `j` of any nonzero coefficient of `Q`.
The standard interpolation root-forcing argument would need the
strict opposite inequality `sum_(i in S) s_i>D`, because the
score is the guaranteed number of zeros of `Q(f)` as a section
of degree `D`. Thus no nonzero zero-word interpolant, with any
support selection or multiplicity profile, can force `Q(f)=0`
by this degree argument. Uniform `s_i=s` on all `K>m` points
recovers the earlier all-point result: `D<s*m` forces `Q=0`.
This screens that interpolation mechanism, not nonlinear code
decoding, target-dependent nonzero received values, or methods
that extract `f` without forcing `Q(f)=0` by its zero count.
[pcc:unverified]

**Formalization status for the new fresh-section, directional,
residual-divisor, pencil-completion, anchor, and interpolation bounds:** the written implications above
have no **full geometric** Lean theorem. The proof map is:

| Result | Lean declaration | Missing formal bridge |
| --- | --- | --- |
| Uniform fresh-section split count and private-column screen | None | Curve-character bound, Cauchy coefficient estimate, divisor/section bijection, and accepted-divisor overlap |
| Average-class split count and point marginals for fixed `g+2<=h<=2g` | None | Character coefficient bound, finite-group Parseval, excluded-point count, special-bundle count, and Riemann--Roch section dimension |
| Hyperelliptic `gH` and `K_C(P)` exceptional split counts | None | Hyperelliptic fiber count, pullback section-space identity, distinct-fiber bijection, and comparison with uniform-class mean |
| Adaptive fresh-pivot screen outside lower-tail classes at degrees `2g-1,2g` | None | Parseval lower-tail cardinality, basepoint classification, projective evaluation probability, and conditional union bound |
| Charged raw-section split-and-old-point screen | None | Non-basepoint evaluation kernel at old labels, projective counting, adaptive union bound, and density-cap scaling |
| Closed-row rank budget and uniform-section full-old-support bound | `CryptoLean.FreshPivot.Generic.zero_combination_determined_by_closed_weights` checks finite kernel projection injectivity under explicit coefficient laws | Instantiate the subgroup field, connect kernel injectivity to dimension, divisor/section uniqueness, Riemann--Roch section lower bound, and adaptive union bound |
| Hyperelliptic involution-orbit fresh-pivot screen at residual degree at least `2g+1` | The same generic Lean kernel lemma applies after orbit-column conversion | Formal orbit-column transformation, subgroup-field instantiation, Riemann--Roch boundary section counts, and uniform character/Cauchy marginal estimate |
| Forced complete hyperelliptic fibers leave the residual class unchanged | None | Principal fiber linear equivalence, section-division isomorphism, degree-`g` generic uniqueness, and uniform target-class count |
| Target-blind old-basepoint screen for residual degrees `g<=h<=2g-1` | None | Riemann--Roch basepoint criterion, Picard translation, effective-locus point count, and target-blind union bound |
| Adaptive forced-reuse fresh-pivot rank screen for residual degree at least `2g+1` | None | Uniform split counts across residual classes, basepoint-free boundary bound, bounded-density union bound, and triangular rank |
| Forced-reuse descent threshold | None | Riemann--Roch nonemptiness, uniform Picard translation, and Brill--Noether point count |
| Canonical basepoint locus, shorter-sum equivalence, and fixed-base coverage at residual degree `2g-1` | None | Riemann--Roch classification, line-bundle class identity, Abel--Jacobi point injectivity, Picard uniformity, binomial coverage, and genus-two split-fiber count |
| Directional prefix count for `k<=m-g` | `CryptoLean.IncidenceBuckets.total_length_le` checks bucket capacity | Riemann--Roch dimension, evaluation rank-nullity, bucket construction, zero bound, and binomial counts |
| Pencil completion, gonality/conjugate-pair screens, repeated-root test, and score-only sampling bound | None | Dimension-two kernel classification, common-divisor and gonality facts, hyperelliptic fiber equivalence, projective-root multiplicity, and conditional sampling |
| Cauchy--Binet coordinate-flat and sparse high-derivative formulations | None | Determinant expansion, rank/section identification, genus-two canonical-pair exclusion, and conditional sampling |
| Row-span injectivity through `k=m-2g` | None | Riemann--Roch dimensions after one more point, evaluation duality, and binomial scaling |
| Schur-square compression and cross-point tensor screen | None | Section multiplication rank, evaluation injectivity, polar bilinear argument, and any compact operator for the high Hasse tensors |
| Dual canonical-circuit criterion for target representations | None | AG-code residue/evaluation duality, Riemann--Roch rank at degrees `2g-1` and `2g-2`, and any fast no-circuit detector |
| Adaptive planted rank-oracle circuit screen | None | Formal planted-matroid rank model, transcript independence before first hit, and query union bound |
| Shortened-dual Schur-square dimension screen, including genus-two boundary | None | AG-code shortening identification, normal generation above degree `2g`, evaluation injectivity after squaring, and degree-four conic/hyperelliptic classification |
| Non-hyperelliptic near-witness Schur-square defect at `t=k-2` | None | Canonical multiplication surjectivity, two-point principal-parts dimension, generic degree-`2g` normal generation, and a fast prefix locator |
| Degree-two residual swap threshold across genera two through seven | None | Pencil extraction from equivalent degree-`t+2` divisors, generic gonality values, plane-quartic canonical lines, genus-four quadric rulings, and residual-divisor update identity |
| Minimal-gonality pencil incidence screen in generic genera six and seven | None | Brill--Noether dimension, bounded-complexity point count, and random-base tuple union bound |
| Genus-five pair-to-tetragonal-pencil quintic primitive | None | Canonical complete-intersection model, singular-quadric/ruling geometry, residual scheme factorization, rational-output density, and relation-cycle construction |
| Growing-degree completed-fiber supply and branch-versus-subset tradeoff | None | Uniform character/Cauchy estimate with growing degree, effective fiber sampling/factoring, and a joint solver across slot choices |
| Universal low factorial moments | None | Section--subset incidence double count, Riemann--Roch dimensions, and top-moment witness identity |
| Nonnegative factorial-tilt sampler screen | None | Universal moments, monotone ratio, Riemann--Roch lower bound, and operational section sampling |
| Target-blind prefix coverage with abundant representations | None | Completion-count union bound and Jacobian-order asymptotics |
| Distinct degree-`g` residual divisors | None | Divisor-class implication and sampled-sum collision bound |
| Point-anchor and equality-tree hit bounds | None | Hypergeometric count and theta-degree exceptional-path bound |
| Local planted-anchor posterior bound | None | Pointwise curve-character mixing and Bayes conditioning on a membership pattern |
| Near-witness residual-overlap screen | None | Riemann--Roch nonspecial section dimension, adaptive basepoint avoidance, and genus-two canonical-pair criterion |
| Weighted zero-word interpolation screen | `CryptoLean.WeightedZeroWord.no_strict_score` checks the arithmetic implication | Local multiplicity of `Q_j` and divisor-degree premise |

The arithmetic lemma was compiled with Lean `v4.35.0` from
`aburan28/crypto-lean` draft PR #58, commit
`42ce47499aef89318bea19798681984e6a4b1221`, based on revision
`74f8e91395ec7dddc457f858b7aca9b34fe1a7a4`. Its three
declarations' `#print axioms` output lists only `propext` and
`Quot.sound`. A compiled `.olean` also passed both
`leanchecker CryptoLeanCore.WeightedZeroWord` and
`leanchecker --fresh CryptoLeanCore.WeightedZeroWord` locally,
each with exit status zero. The same draft PR's commit
`c15ed8c48453148ace286a2a5dd0ced38adb6c07` adds the
`Init`-only incidence-capacity lemma; it compiled and passed
`leanchecker --fresh CryptoLeanCore.IncidenceBuckets` with the
same axiom set. A further `Init`-only lemma,
`CryptoLean.FreshPivot.zero_combination_has_zero_weights`, checks
that a list of integer point-label rows with distinct chronological
fresh pivots has no nonzero row-weight combination cancelling every
point column. The later `Generic.zero_combination_has_zero_weights`
checks the same implication under explicit coefficient laws, while
`Generic.zero_combination_determined_by_closed_weights` checks
injectivity of the kernel projection to marked closed-row weights.
The module compiled with Lean `v4.35.0`; its declarations' `#print
axioms` report only `propext`. The full module, including the new
generic declarations, passed
`leanchecker --fresh CryptoLeanCore.FreshPivot` locally. These
lemmas do not instantiate
the subgroup field, formalize the geometric fresh-pivot premise, or
prove the full index-calculus algorithm.
The project pins Mathlib
`cfc55fc58714a59dc06e6e79edc6d1d95140d3c2`. In this Cloud
workspace, `elan toolchain install leanprover/lean4:v4.35.0`
failed during extraction with `No space left on device` on a
32 GB filesystem; the incomplete temporary toolchain was removed.
A reduced official Lean distribution was extracted locally and
compiled the `Init`-only arithmetic module. The full Mathlib proof
gate could not run locally. GitHub Actions did not start for draft
PR #58 because GitHub reported an account billing lock, so
full-project integration is unverified. Neither this arithmetic
check nor a future integration build would formalize the missing
line-bundle premise or the full index-calculus algorithm.
[pcc:unverified]

A uniform target-independent affine hyperplane through the chart
contains any fixed unique witness with probability exactly `1/p`.
Thus ordinary random codimension-one slicing, even followed by a
free solver on the slice, needs `Omega(p)` trials on the unique
instances; it cannot supply the missing `p^o(1)` inverter. A
target-dependent slice would need its own proved construction cost.
[pcc:unverified]

The fixed-base homotopy screen is exact. For a base
`P_1,...,P_K`, its represented-target set is
`S={-sum_(i in I) P_i : I subset {1,...,K}, |I|=m}`. Each subset
labels one constant target class, so a nonconstant algebraic path of
target classes cannot carry a representation with fixed base.
Interpolating Mumford coefficients does not change this: intermediate
coefficients may not even define Jacobian classes, and the valid
intermediates are representable only when they lie in `S`.
[pcc:unverified]

Moving the base does not give generic branch switching. Over the
algebraic closure, let `B=C^K` parameterize ordered point bases and
write `Phi_I:B->J`, `Phi_I(P_1,...,P_K)=-sum_(i in I)P_i`.
The incidence set in `B x J` is the finite union of the graphs
`Gamma_I=graph(Phi_I)`. Each graph is irreducible, and distinct
subsets give distinct graphs: varying a point in their symmetric
difference changes one sum but not the other. Consequently any
irreducible algebraic path lying in this incidence set is contained
in a single `Gamma_I`; it cannot generically transport a known
subset `I` to a different unknown subset. Paths deliberately routed
through graph intersections would need a separately costed rule for
choosing and reaching those intersections. This screens the
specified homotopy construction, not every possible dynamic-base
algorithm. [pcc:unverified]

There is also a degree screen for a **single global target
polynomial**. Average the unique-witness probability over the random
base and uniform target. Since it is at least `1/4-o(1)`, some fixed
base has at least `(1/4-o(1))*#J(F_p)=Theta(p^g)` distinct
representable target classes. Embed the principally polarized
Jacobian using `3 Theta`; for fixed `g`, its projective degree is
`3^g*g!`, independent of `p`. If a homogeneous polynomial `F` of
degree `d` restricts nontrivially to `J` and vanishes on every one
of those target classes, then `J intersect V(F)` has degree at most
`d*3^g*g!` and dimension `g-1`. The projective degree/point bound
gives at most `O_g(d*p^(g-1))` rational points there. Therefore
`d=Omega_g(p)`. In particular a degree-`p^o(1)` global hypersurface
cannot be the complete membership predicate on that base. This
does not lower-bound circuit size: repeated squaring can produce
degree `p` with `O(log p)` gates, and a target-conditioned system
need not be one global hypersurface. [pcc:unverified]

The same degree screen applies to an **adaptive low-degree equality
tree**, a stronger restricted model than one global polynomial.
First fix a thinned base with both outcome densities bounded below.
For a base with `K` kept points, let `M=binom(K,m)` and let `A_base`
be the fraction of targets with exactly one representation. The
moment argument gives `E_base[A_base]>=1/4-o(1)`, while the typical
base calculation above gives `M/N=1/2+o_p(1)`. Restricting to bases
with `M/N<=2/3` removes only `o(1)` probability, so some such fixed
base has `A_base>=1/4-o(1)`. On that base, represented targets have
density at least `1/4-o(1)`, and unrepresented targets have density
at least `1-M/N>=1/3`. [pcc:unverified]

Consider a randomized target algorithm whose fixed-coin execution
branches only on zero or nonzero tests of rational functions of the
target coordinates. Suppose each test along its generic execution
path has numerator and denominator of theta degree at most `d`,
and each execution makes at most `Q` tests. Tests whose answer is an
identity on `J` can be simplified away. The degree/point bound on
`J` says that each remaining test or pole event is taken by a
uniform target with probability `O_g(d/p)`. A union bound along the
generic path gives probability `O_g(Qd/p)` of any different branch.
Adaptivity causes no extra factor: only tests on that one path need
be counted. [pcc:unverified]

For each fixed coin string, the tree therefore makes one constant
yes/no decision on all but `O_g(Qd/p)` of targets. Averaging the
coins, its membership-decision error on the fixed balanced base is
at least `1/4-o(1)-O_g(Qd/p)`. If a leaf outputs a fixed indexed
`m`-subset instead, the generic leaf succeeds for at most one
target, so witness-extraction success is at most
`O_g(Qd/p)+1/N`. For `Q,d=p^o(1)`, this is `p^(-1+o(1))` for
extraction. This theorem concerns equality branching on
low-degree rational functions. It does not cover comparisons of
field-element encodings, branching on roots of auxiliary equations,
or small arithmetic circuits that produce degree `p^Omega(1)`.
[pcc:unverified]

The same equality-tree screen reaches **partial-support selection**.
Use the fixed base above, on which the unique-target density is
`alpha>=1/4-o(1)` and `M/N<=2/3`. Condition a uniform target on
having one representation. For fixed coins, the generic branch of
an equality tree outputs one fixed `a`-subset of anchor indices.
The anchor-count bound above makes its conditional hit probability
at most

`(M/(alpha*N))*binom(m,a)/binom(K,a)
 <= (8/3+o(1))*binom(m,a)/binom(K,a)`.

The exceptional branches occupy at most `O_g(Qd/p)` of all targets,
or `O_g(Qd/(alpha*p))` after conditioning. Averaging the coins,
an `a=floor(c*m)` selector with fixed `0<c<1` therefore hits a
unique witness with probability at most

`O_g(Qd/p)+p^(-c*g+o(1))`.

If `Q,d=p^o(1)`, this is `o(1)`. Hence a constant-success
target-conditioned anchor selector must use a mechanism outside
low-degree equality branching: for example, high-degree small
circuits, auxiliary-root branching, or field-value comparisons.
The bound does not rule out any of those mechanisms, nor does it
bound full symbolic solving. [pcc:unverified]

### Ten further prime-field inversion leads

These are new leads for this investigation, not claims of priority in the
literature. Each must supply a positive-and-empty target algorithm with
`p^o(1)` **total** work before it changes the fixed-genus exponent.
[pcc:unverified]

1. **Tuple-level isolation without leaf thinning.** In the enlarged-base
   Wagner regime, hash complete colored tuples rather than deleting leaves.
   This preserves the `H`-entry lists. A useful hash must be evaluable and
   prunable at internal merges without carrying all its states. The explicit
   state-table version fails the calculation below; compressed hash-state
   propagation is the research question. [pcc:unverified]

2. **Low-degree approximate additive fingerprints.** Search for a rational
   Jacobian coordinate `f` whose addition defect lies in a small, computable
   carry set. The proposition below rules out a single nonconstant
   theta-rational `f` of degree `p^o(1)` with `p^o(1)` defect values on a
   random positive fraction of pairs. Piecewise or high-degree circuits
   are outside that screen. [pcc:unverified]

3. **Piecewise theta addition atlas.** Allow a bounded-degree rational
   fingerprint on each of `p^o(1)` cells, with a small branch state passed
   through Wagner merges. Prove both the cell lookup cost and a
   `p^o(1)` conditional output support per merge. The extension below
   also screens a broad-pair piecewise rational carry rule with
   `p^o(1)` cells. A rule that only holds on correlated selected pairs
   still needs separate analysis. [pcc:unverified]

4. **Kummer differential state reuse.** Differential addition computes a
   Kummer image of `x+y` from images of `x`, `y`, and `x-y`. Construct a
   shared representation of all needed difference states for two lists
   without enumerating their `H^2` pairs. The falsifying cost is `H^2`
   even if each individual differential addition is cheap.
   [pcc:unverified]

5. **Schur complements of the norm-remainder circuit.** Eliminate product
   tree gates block by block while retaining a compact operator for the
   remainder `A mod U_(H,C)`. Bound the ranks of the resulting Schur
   complements on both empty and positive targets by `exp(o(log p))`.
   A small original circuit or final quotient does not imply this bound.
   [pcc:unverified]

6. **Bitwise target-conditioned section splitting.** Partition the
   `m-g` section coefficients by coordinate bit predicates, and use a
   decision oracle to descend only into nonempty cells. The proof
   obligation is a `p^o(1)` decision circuit for all cells, including
   its bit constraints over `F_p`; ordinary degree-`p` interval
   polynomials do not meet the obligation merely because they have
   logarithmic-depth circuits. [pcc:unverified]

7. **Trace extraction through local residues.** At a regular target,
   recover multiplication traces of the small final section quotient
   from multivariate residues of the norm-remainder map, then extract
   a separating section by linear algebra. The required bound covers
   the residue denominator, saturation, and empty calls; evaluating
   residues after constructing the quotient would be circular.
   [pcc:unverified]

8. **Cyclotomic sampled abscissae.** If `K` divides `p-1`, take sampled
   abscissae among roots of `X^K-1`, making the base polynomial sparse.
   Prove the unique-sum moment bounds for this deterministic abscissa
   family and a lower solving degree for its norm-remainder circuit.
   The divisibility condition alone cannot cover all growing primes.
   [pcc:unverified]

9. **Small-isogeny filter cascade.** Try to pass list entries through
   successive computable isogenies and use kernel labels as merge states.
   On a prime-order `J(F_p)`, any rational isogeny kernel intersecting
   that group is either trivial or the whole group; a cascade of small
   rational kernels therefore gives no nontrivial quotient label on
   this hardest component. Geometric kernel data might still yield a
   coordinate filter, but needs a separate composition theorem.
   [pcc:unverified]

10. **Transposed multi-target inversion.** Reuse one factorized
    norm-remainder computation across a `p^o(1)` batch of relation
    targets. To improve the exponent, prove a `p^o(1)` setup plus
    `p^o(1)` total batch cost and return an indexed witness for a
    constant fraction of independent targets. Merely amortizing a
    `p^Omega(1)` setup over a huge batch misses the end-to-end goal.
    [pcc:unverified]

The tuple-isolation state calculation is immediate. In an ideal depth-`a`
Wagner tree with `t=2^a` colors and `H=N^(1/(a+1))` entries per color,
the unfiltered expected target multiplicity is
`R=H^t/N=N^(t/(a+1)-1)`. A uniform tuple hash must use about `log_2 R`
bits to isolate one solution. An explicit dynamic-programming table
indexed by all hash values then has
`2^h=Theta(R)=N^(t/(a+1)-1)` states. Since `t/(a+1)->infinity`
in the subexponential Wagner schedule, that table is much larger than
`p^o(1)`. This rejects the explicit-state implementation only; a
compressed target-aware propagation rule remains open.
[pcc:unverified]

Here is the rational-fingerprint screen used in lead 2. Let `J/F_p` be
a fixed-dimensional principally polarized Jacobian, let `L=3 Theta`,
and let `f=u/v` be a nonconstant rational function where `u,v` are
sections of `L^d` with `d>=1`. For each `c in F_p`, the numerator of
`f(x+y)-f(x)-f(y)-c` on `J x J` is a section of
`m^*L^d tensor pr_1^*L^d tensor pr_2^*L^d`. It is nonzero: an
identity would make a translate of `f` differ from `f` by a constant
for generic translations, forcing its polar divisor to be invariant
under every translation, hence empty; a regular function on the
projective `J` is constant. Relative to the fixed Segre embedding,
this divisor has degree `O_g(d)` by the theorem of the cube and
intersection theory. The projective degree/point bound therefore
gives `O_g(d p^(2g-1))` rational pairs at each defect value. Poles
contribute the same order. For independent uniform `x,y in J(F_p)`
and any `S subset F_p`, using `#J(F_p)=p^g(1+O_g(p^(-1/2)))`,

`Pr[f(x+y)-f(x)-f(y) in S, all values defined]
 <= O_g(|S| d/p)`.

In particular `d,|S|=p^o(1)` gives probability `p^(-1+o(1))`,
far below the density of a useful broad-pair carry rule. This is a
degree screen for one global rational coordinate, not a circuit-size
lower bound, nor a statement about pairs selected by a correlated
Wagner filter. [pcc:unverified]

The same argument covers a simple **piecewise** version. Partition
`J(F_p)` into at most `R` arbitrary cells and attach to each cell a
nonconstant rational function `f_i=u_i/v_i` of theta degree at most
`d`, defined wherever that cell is used. For each triple of cell
indices `(i,j,k)` and each `c`, the function
`f_k(x+y)-f_i(x)-f_j(y)-c` is not identically zero on `J x J`.
Indeed, an identity would make the `x`-translation differences of
`f_k` independent of `x` for all generic `y`; the polar-divisor
argument above would make `f_k` constant, and then the identity
would make `f_i` and `f_j` constant. Taking a union bound over the
`R^3` triples and `|S|` allowed defects gives

`Pr[f_cell(x+y)(x+y)-f_cell(x)(x)-f_cell(y)(y) in S]
 <= O_g(R^3 |S| d/p)`

for independent uniform pairs where all evaluations are defined.
Thus `R,d,|S|=p^o(1)` cannot give a broad-pair small-carry rule.
Constant-valued cells, high-degree circuits, and filters that select
rare correlated pairs are not covered. [pcc:unverified]

### Ten next oracle and relation leads after the split screen

These are research proposals for this investigation, not claims of
priority in the literature. The uniform-section calculation rules out
adaptive class changes as a cure for square-log split sampling, and
the private-point calculation rules out independent uniform split
rows as a complete relation system. Each lead therefore has a
specific missing algorithmic step and a cost gate. [pcc:unverified]

1. **Computable zero-count tilt.** Weight a section by an explicit
   function of how many sampled evaluations vanish, and sample from
   the tilted distribution using a partition-function oracle. In the
   square-log schedule the tilt must reach density ratio
   `p^(g-o(1))` on split sections; evaluating weights on a candidate
   is insufficient without a `p^o(1)` sampler and normalizer.
   The nonnegative factorial-tilt screen above excludes every
   weight `sum_(k<=m-g) a_k*binom(z,k)` with `a_k>=0` on targets
   having `p^o(1)` representations. [pcc:unverified]

2. **Reverse planted-divisor sampler.** Plant a distinct rational
   divisor, construct its section, and condition its class to the
   requested target through a reversible transition kernel. Prove
   `p^o(1)` transition and mixing costs, including the target fiber;
   ordinary rejection of the planted class pays `N=p^(g+o(1))`.
   [pcc:unverified]

3. **Compressed top-tail coefficient.** Use the exact low factorial
   moments of section zero counts to seek a recurrence or circuit for
   the target-dependent tail through `k=m-1`, then recover
   the `k=m` witness term. A useful recurrence must compute the tail
   in `p^o(1)` work on both empty and positive targets; extending
   universal moments alone gives no inverter. [pcc:unverified]

4. **Exterior-power support locator.** The high derivative of the
   Cauchy--Binet polynomial tests a proposed near-complete support.
   Seek a compressed exterior-power operator that finds a nonzero
   derivative without enumerating `binom(K,m-g)=p^(g+o(1))`
   supports. Bound its rank or displacement width for target bundles,
   including negative instances. [pcc:unverified]

5. **Degree-`2g` residual atlas.** The uniform collision screen now
   reaches residual degree `2g+1`, and Parseval controls almost
   every degree-`2g` class. The hyperelliptic class `gH` is
   one explicit exception with controlled point marginals;
   identify the `O_g(1)` possible lower-tail classes that
   escape an ideal accepted-split screen. Charged uniform raw
   draws are screened whenever no old label is a basepoint.
   At degree `2g-1`, the only basepoint locus is `K_C(P)`;
   target-blind old-basepoint choices are rare throughout
   `g<=h<=2g-1`. A useful construction needs a
   target-conditioned anchor selector with `p^o(1)` total
   cost and a relation cycle after its fixed points are removed.
   [pcc:unverified]

6. **Collective old-support locator.** After choosing any forced
   anchors, use one shared evaluation-matrix operator to find a
   split residual section whose entire remaining divisor lies
   in the old point set. The closed-row rank budget shows why
   one old-point hit is insufficient. For `h>=g+1`, uniform
   raw draws have success at most `U^(g+1)/p` when the old set
   has size `U=p^o(1)`; a useful locator must beat that bound
   with `p^o(1)` charged construction, search and verification.
   [pcc:unverified]

7. **Shared-pencil relation cycles.** Generate several split members
   of a target-conditioned pencil while retaining their common
   divisor as a shared point set. Quantify the fresh pivots left
   after subtracting rows; a useful construction must create
   a closed row in `p^o(1)` work instead of only cancelling the
   points forced into every pencil member. [pcc:unverified]

8. **Symbolic elimination of private points.** Rather than waiting
   for point collisions, attach principal-divisor equations to fresh
   points and eliminate their logarithms through a compact
   resultant or trace operator. Measure the operator's intermediate
   degree and rank; merely keeping its input circuit small cannot
   certify `p^o(1)` elimination. [pcc:unverified]

9. **Target-family displacement rank.** Compare evaluation matrices
   for many target line bundles under Picard translation and search
   for a bounded-width update rule for their zero-word locators.
   The near-witness residual-overlap screen rules out simply
   climbing by omitted-witness point overlap after random swaps.
   It must answer an arbitrary target with `p^o(1)` total setup and
   query work; storing one matrix or witness for each of the
   `p^(g+o(1))` classes fails the end-to-end gate.
   [pcc:unverified]

10. **Correlated-pair addition filter.** The broad-pair rational
    fingerprint screen leaves filters valid only on pairs selected
    by a structured merge. Construct such a filter with a provably
    small conditional carry set and retained target coverage at
    every Wagner level. Count all pair examinations and filter
    preparation, not only the surviving list sizes.
    [pcc:unverified]

## Genus-five pencil follow-on

### Genus-five pair-to-pencil finite control and label collision screen

The fixed deterministic control in
`genus5_pair_pencil_protocol.md` and
`genus5_pair_pencil_control.py` uses the diagonal canonical
intersection `Q_k=sum_{i=0}^4 i^k X_i^2=0` for `k=0,1,2`
over `F_31`. The successful v1.2 run, retained in
`genus5_pair_pencil_control.json`, found 48 rational points,
examined the first 300 lexicographic unordered pairs, and produced
1,372 eligible rank-four quadrics. Of their planes, 1,036 had four
distinct rational intersection points and 336 did not. One
certificate has `P=(1,0,5,15,11)`, `Q=(1,7,8,0,14)`,
`lambda=(0,1,21)`, vertex `e_0`, and residual pair
`(1,0,26,16,20)`, `(1,24,23,0,17)`. An independent direct
enumeration checked the rank-four diagonal, line condition, all
four curve equations, and exact four-point plane intersection;
an exact replay matched the JSON bytes. Python was 3.12.14,
and the frozen v1.2 source SHA-256 is
`7c0965b022b2c5f94aad7570d7dc1c84c15879587a68f74feba0f8fbc9f5875b`.
The initial run failed on the zero projective vector; the second
produced an invalid zero-pair output from a wrong kernel equation.
Both are retained in their `run1` and `run2` files with amendments.
This is a supplied-pair algebra check on a special diagonal net
whose determinant splits into five rational lines. The first
300 lexicographic pairs are not a random sample. Its split ratio
cannot estimate a generic net or an end-to-end DLP exponent.
[pcc:unverified]

There is a separate **fresh-pencil-label screen** for a random
subpolynomial base. Let `C/F_p` be a smooth nontrigonal genus-five
canonical complete intersection, and restrict to rational
rank-four quadrics in its net whose vertices miss `C`. There are
`O(p)` such net parameters: they lie on a fixed-degree plane
discriminant curve. If a rational pair line lies on such a quadric,
the quadric is split over `F_p`; each ruling gives a degree-four
map `C -> P^1`. For a fixed quadric and point `P`, at most three
other rational points lie with `P` in a fiber of each ruling.
Consequently the graph of eligible unordered pairs for this
quadric has maximum degree at most six, `O(p)` edges, and `O(p)`
ordered pairs of adjacent edges. [pcc:unverified]

Take `K=p^o(1)` distinct uniform rational points without
replacement, with `K>=2`. A union bound over all net labels and
over pairs of eligible pair-edges gives

`Pr(two different base pairs share a rank-four quadric)
 = O(K^3/p + K^4/p) = p^(-1+o(1))`.

For adjacent edges, the count is `O(p)` per label and the chance
that their three endpoints lie in the base is `O((K/p)^3)`;
for disjoint edges it is `O(p^2)` per label and
`O((K/p)^4)`. The curve has `#C(F_p)=p+O(sqrt(p))` by Weil.
This screens **reuse of the same pencil label across random base
pairs** at subpolynomial base size. It does not screen a structured
base, relations across different quadrics, target-conditioned
selection, or algebraic elimination of private residual points.
The toy control's 300 pairs from 48 points are outside this sparse
base asymptotic. [pcc:unverified]

A stronger **fresh rational residual screen** does not require
the singular quadric parameter to be rational. Assume the net's
discriminant is a smooth plane quintic, every candidate quadric
has rank four with vertex off `C`, and count only residual points
distinct from their input pair. Fix a rational point `R` and
make a graph `G_R` on the other rational curve points: `P,Q`
form an edge when at least one pair-to-pencil candidate has `R`
in its residual degree-two divisor. For fixed `P!=R`, any such
quadric contains the line `PR`. The net quadrics containing `PR`
form a line in the net: this condition cannot vanish on the
whole net, because then `PR` would lie in all three defining
quadrics and hence be a line component of `C`. A line meets
the smooth quintic discriminant in at most five geometric
points. At each rank-four quadric, at most two ruling planes
contain `PR`, and each intersects `C` in degree four. After
`P,R`, each plane has at most two further distinct points.
Thus `G_R` has maximum degree at most `5*2*2=20`, regardless
of whether the quadric or the other residual point is rational.
[pcc:unverified]

Let the initial base be `K=p^o(1)` uniformly sampled distinct
rational points from `C(F_p)`, of size `N=p+O(sqrt(p))`.
There are `O(N)` edges in each `G_R` and `O(N)` pairs of
adjacent edges. Summing over `N` possible `R`, the probability
that some candidate rational residual point already lies in
the base is `O(K^3/p)`. The probability that the same rational
residual point is produced by two **different** input base
pairs is `O(K^3/p+K^4/p)`: adjacent pair-edges use three
sampled endpoints, disjoint pair-edges use four. These bounds
hold even if a later procedure adaptively chooses which of
the base pairs to query, because they union over all pairs
in advance. They do not address duplicate outputs within
one input pair, nonrational residual places, multiple
generation walks that feed new points back as inputs, or
structured bases. [pcc:unverified]

Distinct candidate quadrics for **one fixed pair** cannot share
a geometric residual point outside that pair. Indeed, if
`R` were residual for both `lambda!=mu`, then `P,Q,R` would
lie in both ruling planes. These three points are not collinear:
otherwise each of the three defining quadrics vanishes at three
points of the line `PQR`, hence on the whole line, placing a
line component inside smooth irreducible `C`. Each ruling plane
would therefore equal `Pi=<P,Q,R>`. Both independent net
quadrics would vanish on `Pi`, leaving only one quadric equation
for `C intersect Pi`, a positive-dimensional plane conic.
That again contradicts irreducibility and nondegeneracy of the
canonical complete intersection. This argument works over the
algebraic closure and does not need rational determinant roots.
[pcc:unverified]

Combine that deterministic separation with the random-base
screen. With probability `1-O((K^3+K^4)/p)`, every rational
residual point from all one-round queries is outside the initial
base and occurs in candidates from only one input pair. In
the submatrix of regular split rows whose residual points are
distinct from their input pair, the deterministic separation
makes each private point occur in exactly one row. The
private-column block therefore has a distinct pivot for every row.
No nonzero linear combination of these rows can eliminate all
private rational-point columns, even if the tetragonal pencil
classes on their right sides are known. This is a one-round
obstruction for random `K=p^o(1)` bases, not a lower bound on
feedback walks, nonrational-place factor bases, special
degenerate fibers, or target-conditioned structured bases.
[pcc:unverified]

### Finite feedback graph and ruling audit

The frozen deterministic graph control
`genus5_pair_feedback_protocol.md` examines all 1,128 unordered
pairs of the same 48 `F_31` points on the diagonal curve.
The corrected `genus5_pair_feedback_graph.py` records 4,664
eligible pair-to-quadric candidates, 4,000 directed split
transitions, and 2,000 undirected complementary-pair edges.
Among 1,128 possible pair states, 992 are active. There are
96 components: 40 of size four, eight of size eight, and 48
of size sixteen. The graph cycle rank is 1,104 and its shortest
simple cycle has length three. Raw output is
`genus5_pair_feedback_graph.json`; v1 raw output, both run
status records, and the ruling-label amendment are retained.
Both versions passed exact-byte replay, and the corrected graph
topology matches v1 exactly. These are toy-curve counts; the
diagonal discriminant splits into five rational lines and does
not model a smooth generic plane quintic. [pcc:unverified]

A graph edge must carry an **oriented pencil label**
`(lambda,ruling)`, not merely the singular quadric parameter
`lambda`. A rank-four quadric has two ruling families, giving
degree-four classes `L_(lambda,0)` and `L_(lambda,1)` with
`L_(lambda,0)+L_(lambda,1)=K_C`. The corrected control has
78 distinct quadric parameters and 156 oriented pencil labels.
Its sampled four-cycle alternates two quadrics `A`, `B` and
uses both rulings of each, so the alternating edge relation is

`L_(A,0)+L_(A,1)-L_(B,0)-L_(B,1)=K_C-K_C=0`.

An independent plane-span check verified that the two planes
for each repeated quadric are in opposite rulings. This sampled
four-cycle is a canonical identity, not a new DLP relation.
The graph also has triangles and many other cycles; this check
does not classify their oriented label relations. Any proposed
feedback improvement must charge the growing set of pencil
classes, find genuinely new closed relations, and show positive
target coverage on generic curves. [pcc:unverified]

The exact follow-on
`genus5_feedback_relation_quotient_protocol.md` analyzes **all**
point-free row combinations of this finite graph, rather than
one sampled cycle. Let `B` be the signless pair-state incidence
matrix: each edge column has `+1` at its two endpoint pair states.
For `c in ker_Q(B)`, summing edge rows with coefficients `c`
cancels every pair-state divisor and leaves an oriented-pencil
coefficient vector `z`. The canonical ruling identities span
exactly those `z` for which, for each quadric `lambda`,
`z_(lambda,0)=z_(lambda,1)=t_lambda` and
`sum_lambda t_lambda=0`. The second condition follows from
`Bc=0` but is checked explicitly. [pcc:unverified]

The frozen exact-rational run
`genus5_feedback_relation_quotient.json` found
`dim_Q ker(B)=1048` across the 96 components. Every one of
the 1,048 free-column basis vectors projects to the canonical
subspace, so the formal oriented-label quotient rank is zero.
An exact-byte replay matched the JSON. A separate SymPy 1.14.0
nullspace calculation using the same frozen edge builder also
found 1,048 basis vectors and checked their canonical
coefficients. Thus **every point-free linear combination of
the 2,000 toy graph rows is explained by the two-ruling
canonical identities over `Q`**. This closes the toy
point-free cycle route under the stated quotient test; it
does not classify target-anchored odd-cycle relations,
nonrational-place rows, feedback on a generic smooth
discriminant, or relations from additional algebraic
operations. No end-to-end exponent change follows.
[pcc:unverified]

### Ten follow-on designs for the genus-five oracle

These are proposed designs and falsifiable cost questions, not
claims of priority or of a faster algorithm. Each must handle
uniform positive and empty targets with `p^o(1)` total work.
[pcc:unverified]

1. **Trace all five discriminant intersections.** Work in the
   degree-at-most-five etale algebra of the line-restricted
   determinant, build the residual degree-two divisor there,
   and take its Galois trace. This can remove rational-root and
   split-residual prerequisites per pair. The class-only use of
   this trace is screened below by Albanese rigidity; test whether
   its explicit support admits a useful factor-base reduction.
   [pcc:unverified]

2. **Switch the two rulings.** At one split rank-four quadric, its
   two degree-four pencil classes `L_+`, `L_-` obey
   `L_+ + L_- = K_C`. A ruling-switch operation exposes
   `2L_+ - K_C` as a class varying over the discriminant cover.
   Determine whether its image admits compressed subset-sum
   inversion; counting its `O(p)` labels explicitly fails the
   subpolynomial setup gate. [pcc:unverified]

3. **Target-conditioned discriminant locator.** Seek a circuit
   taking a target class and returning `p^o(1)` net labels whose
   ruling fibers reduce the target to a small residual divisor.
   A single-valued rational output of theta degree `p^o(1)` is
   screened below when the discriminant is smooth; branch/root
   selection remains a possible route. Test positive-target
   coverage and empty-target rejection with degree, output count,
   and all preprocessing charged. [pcc:unverified]

4. **Structured ruling-fiber base.** Build the base as fibers of a
   few known pencils so label collisions are deliberate. Subtract
   forced full-fiber relations and compute the rank of the
   remaining rows. A gain requires target coverage after this
   subtraction, not merely many repeated pencil labels.
   [pcc:unverified]

5. **Cross-label incidence cycles.** Regard points, net labels,
   and split fibers as a three-part incidence hypergraph. Search
   for short cycles whose point columns cancel across distinct
   labels. Charge the discovery of all vertices and quantify the
   surviving row rank; the fresh-label screen only rules out the
   same-label shortcut. [pcc:unverified]

6. **Pencil-assisted AG-code decoding.** Add a known tetragonal
   pencil class as side information to the dual evaluation-code
   shortening test. Check whether its quadratic Schur defect can
   locate two target witness points before a full `k`-column
   circuit is specified. The test must include the cost of
   finding the relevant pencil label. [pcc:unverified]

7. **Discriminant chord walk.** Use low-degree line intersections
   on the plane quintic discriminant to move among singular
   quadrics, then transport their ruling classes in `Pic^4(C)`.
   Measure whether a walk of `p^o(1)` steps revisits point or
   class support at the rate required for a closed relation;
   a cheap local step alone is insufficient. [pcc:unverified]

8. **Orbit-factor-base relations.** Accept a non-split residual
   pair as one rational degree-two place rather than factoring it
   into rational points. Build a factor base of small-degree
   places and count its columns and relation probability together;
   fixed-degree places are abundant, so unrestricted inclusion
   would be polynomial in `p`. [pcc:unverified]

9. **Universal incidence elimination.** Eliminate the net label
   and residual pair from the equations for `P,Q,R,S` while
   retaining a compact target-dependent operator. Bound the
   intermediate degree, rank, and positive/empty decision cost;
   the constant-degree per-pair construction alone does not give
   a compact all-pairs solver. [pcc:unverified]

10. **Higher-genus scroll transfer.** For generic genus six and
    seven, obtain minimal pencils from canonical scroll syzygies
    and formulate the analogous pair or tuple-to-pencil map.
    First apply the existing gonality-fiber incidence bound to
    a random `p^o(1)` base. A viable variant must exploit
    target-conditioned anchors or a structured base without
    losing the relation-rank budget. [pcc:unverified]

### Algebraic trace and rational-locator rigidity

There is a general screen for the **class-only** version of the
discriminant trace. Fix a rational base point `P_0` on a smooth
projective curve `C/F_p`, and write `J=Jac(C)`. Suppose a
Galois-invariant finite algebraic construction assigns an effective
divisor `R(P,Q)` of fixed degree to a generic unordered pair
`{P,Q}`. It gives a rational map
`f:Sym^2(C) --> Pic^d(C)`, hence after translation a rational map
to `J`. A rational map from a smooth projective variety to an
abelian variety extends to a morphism. The Albanese of
`Sym^2(C)` is `J`, with Albanese map
`{P,Q} |-> [P+Q-2P_0]`. Therefore there are an endomorphism
`phi in End(J)` and a constant `c in J` such that

`[R(P,Q)-D_0] = phi([P+Q-2P_0]) + c`

on the construction's open domain, for any fixed rational divisor
`D_0` of degree `d`. For the five-root genus-five construction,
take `R` to be the Galois trace of the five residual degree-two
schemes, of total degree ten. On a geometrically generic curve
with `End(J)=Z`, `phi=[n]` for some integer `n`. This does not
require finding `n` to show that the **traced class** supplies no
new nonlinear class coordinate of the pair. The explicitly
decomposed support can still be useful, and a selected individual
root is a finite correspondence rather than this traced map.
[pcc:unverified]

The same argument includes a target parameter. Any rational map
`J x Sym^r(C) --> J` obtained by tracing all branches of a
finite algebraic correspondence has the form

`F(T,S)=alpha(T)+beta([S-rP_0])+c`

for `alpha,beta in End(J)`. This follows because the Albanese of
`J x Sym^r(C)` is `J x J`. In particular, aggregating every
branch into one Jacobian class cannot by itself implement a
nonlinear target filter. The statement concerns the aggregate
class; branch selection, support smoothness, and the cost of
computing the correspondence remain outside it. [pcc:unverified]

There is also a **single-valued locator screen**. Let `B/F_p`
be a smooth projective curve of genus at least two in a
fixed-degree projective embedding; examples are `C` itself and
a smooth plane-quintic discriminant `D` of the genus-five net.
Any rational map `J --> B` is constant. Compose it with the
Abel embedding of `B` into `Jac(B)`: Weil's extension theorem
extends this rational map into an abelian variety, and the
result is a translate of a homomorphism from `J` into `Jac(B)`
whose image is contained in the embedded curve. A
positive-dimensional abelian subvariety cannot equal that
genus-at-least-two curve. Thus a globally algebraic rational
formula cannot choose a varying point of `B` from an arbitrary
target class. [pcc:unverified]

This geometric statement has a finite-field version for one-shot
formulas. Suppose projective output coordinates are rational
functions of theta degree at most `d`, defined on the queried
targets, and the target is uniform in `J(F_p)`. If their formal
function-field image is not contained in `B`, pull back one
fixed-degree defining equation of `B` that does not vanish
identically. Its nonzero numerator has degree `O_B(d)`, so the
point-degree bound on `J` makes the fraction of valid outputs
`O_B(d/p)`, apart from poles. If all defining equations vanish
identically, the formula is a rational map `J --> B` and hence
constant. For `d=p^o(1)`, a nonconstant one-shot formula cannot
output valid varying `B(F_p)` points on a constant fraction of
targets. A fixed menu of `q=p^o(1)` such formulas has a union
bound `O_B(qd/p)` for its nonconstant candidates. This does not
cover auxiliary-root branching, field-value comparisons,
target-dependent formulas with degree comparable to `p`, or
algorithms whose successful output is an unordered correspondence
rather than one rational point. [pcc:unverified]

For a **rational unordered anchor selector**, there is a related
screen. Assume `J` is geometrically simple and let `gamma` be
the gonality of `C`. For `1<=r<min(gamma,g)`, any rational map
`J --> Sym^r(C)` is constant. Compose it with the Abel map to
`Pic^r(C)`. After translation, it extends to an endomorphism
of `J` plus a constant. A nonzero endomorphism of simple `J`
is surjective, whereas the image lies in `W_r`, of dimension
at most `r<g`. Thus the endomorphism is zero. The remaining
fiber is the complete linear system of a fixed degree-`r`
line bundle; it is a point because `r<gamma` forces `h^0<=1`.
For generic nontrigonal genus five, `gamma=4`, so this covers
rational selection of one, two, or three unordered anchors from
a target class. A low-theta-degree finite-field formula that
outputs valid anchors on a constant fraction must again define
such a map by the point-degree bound. The screen leaves algebraic
correspondences and branch selection open. [pcc:unverified]

## Exact limit for index calculus

The [order-free relation framework](prime_field_subexponential.md) needs an
inverter that finds representations for a non-negligible fraction of uniform
targets on a fixed indexed base. The averaging statement above supplies a
constant fraction of suitable random bases and target classes, but **does
not find the subset or section**. A separate larger indexed base can generate
the near-uniform masks with known coefficient vectors used in relation
collection. Its labels and the thinned oracle base together still have
`p^{o(1)}` size. This only
shows compatibility with the framework conditional on an efficient unique
witness solver, paired-fiber norm-factor solver, or heterogeneous
completed-fiber solver. None of these solvers, nor a complete
`p^{o(1)}` fixed-genus DLP algorithm, is established.
[pcc:unverified]
