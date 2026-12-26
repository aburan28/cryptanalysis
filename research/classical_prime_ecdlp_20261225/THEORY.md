# Classical prime-field ECDLP structural solver: theory and obstruction

**Date:** 2026-12-25  
**Curve family:** ordinary short-Weierstrass `E/F_p: y^2 = x^3 + ax + b`,
`disc != 0`, `r = #E(F_p)` prime, `E(F_p) = <G>` cyclic, target `Q = dG`.  
**Claim status:** no `alpha < 0.50` lead. All empirical numbers are
`[pcc:unverified]`; the SageMath identity checks and external target/solver
verification are pinned in `proof/identity_check.json` and
`data/verification_report.json`.

## 1. Result in one paragraph

Three legitimate non-smoothness, non-birthday directions were formalized:
division-polynomial/elliptic-net recurrence and low-rank tensor contraction,
Kummer/endomorphism/isogeny correspondences, and a `p`-adic lift. Each either
(i) has a rigorous super-`sqrt(r)` structural lower bound, (ii) is exactly
bookkeeping for the unknown scalar with no information gain, or (iii) collapses
to a scalar root-finding/interpolation problem whose optimum is
`O~(sqrt(r))` time and `Omega(sqrt(r))` space, i.e. analytical `alpha = 0.50`
and not `< 0.50`. The allowed direct non-birthday recurrence scan is `O(r)`
(`alpha = 1`). On the frozen 16/20/24/28/32-bit prime-order ladder (five targets
per curve), matched BSGS and Pollard rho recover 25/25 targets each and fit
`alpha = 0.4892` and `0.4559`, consistent with the analytical `1/2` (their 95%
CIs include `0.5`; both are disqualified reference baselines). The low-rank
Hankel/Berlekamp-Massey probe has full rank `L = 255` on all 25 targets, and the
direct scan recovers 11/25 targets before its 2,000,000-point-addition cap.
The exact public-scalar verification against sealed secrets passes on all
commitments, all `Q = dG`, all 61 recovered scalar rows, all 14 censored rows,
and a byte-identical 16-bit repeat. Hence no lead is claimed; the obstruction
collapses to `Omega(r^(1/2))`.

## 2. Charged model and exact operation counts

All field operations in `code/ec_counted.py` are explicit Python `F_p`
operations with counters. For affine `P=(x_1,y_1)`, `Q=(x_2,y_2)`:

- general addition (`x_1 != x_2`):
  `lambda=(y_2-y_1)/(x_2-x_1)`, `x_3=lambda^2-x_1-x_2`,
  `y_3=lambda(x_1-x_3)-y_1`; exactly `2 M + 1 S + 1 I + 4 A` (plus comparisons);
- doubling (`P=Q`):
  `lambda=(3x_1^2+a)/(2y_1)`, same `x_3,y_3`; exactly
  `3 M + 2 S + 1 I + 4 A`;
- scalar multiplication `[k]P` by binary double-and-add: at most
  `2 floor(log2 k)+1` point additions/doublings, each charged above;
- hash/PRNG/table probes are separate counters; peak storage is reported in
  field words and metadata words.

The headline charged work is `C = M + S + 16 I` (sensitivity `w_I in {0,32}`,
i.e. `C_0=M+S`, `C_32=M+S+32I`). No group-op shortcut replaces a field
operation. Inversion is counted raw as `I` and never exponentiation-counted a
second time.

## 3. Direction A: division polynomials, elliptic nets, Dickson-Hankel structure

### 3.1 Exact identities and degree growth

For the short Weierstrass curve, the division polynomials satisfy
`psi_0=0, psi_1=1, psi_2=2y` and for `m >= 1`:

```
psi_{2m+1} = psi_{m+2} psi_m^3 - psi_{m-1} psi_{m+1}^3
psi_{2m}   = (psi_m/(2y)) (psi_{m+2} psi_{m-1}^2 - psi_{m-2} psi_{m+1}^2)
```

and the Kummer identity for `P=(x,y)` with `psi_d(P) != 0` is

```
x([d]P) = x - psi_{d-1}(P) psi_{d+1}(P) / psi_d(P)^2.
```

The exact `x`-degrees are

```
deg_x psi_d = (d^2 - 1)/2              (d odd)
psi_d = 2y * g_d(x), deg_x g_d = (d^2-4)/2   (d even, d>=2; deg g_2=0).
```

`code/identity_check.sage` verifies the recurrence as a symbolic identity `[pcc:unverified]` in
`QQ(x)[y]/(y^2-(x^3+2x+3))` for `n=5..18`, compares the constructed pairs
with Sage's `division_polynomial(..., two_torsion_multiplicity=0)` and the exact
degree formula for `d=1..12`, verifies the Kummer identity over `F_1009` for
`d=2..12`, and verifies the Ward elliptic-net recurrence

```
W_{m+n} W_{m-n} W_1^2 = W_{m+1} W_{m-1} W_n^2 - W_{n+1} W_{n-1} W_m^2
```

on `W_n=psi_n(P)` for all available `1<=m,n<=8` (36 pairs). All checks pass
(`proof/identity_check.json`).

The recurrence is fast for evaluating `[d]P` for a *known* `d` (`O(log d)`
group operations, not `O(d^2)` polynomial work) but it is a recurrence in the
index `d`, not an equation for `d`. The degree grows quadratically in `d`:
representing `x([d]G)` explicitly already has `Omega(d^2)` coefficients, and
[`[r]G = O` means the sequence has period `r`. Interpolating
`f(d)=x([d]G)` on `N` distinct residues of `d` modulo a prime field requires a
polynomial of degree at least `N-1` (a nonzero degree-`D` polynomial has at
most `D` roots); for `N` up to the number of distinct residues of
`d=0..r-1` in `F_p` this is `N=Omega(r)` because `r` and `p` are both
`Theta(2^bits)` by Hasse. Thus there is no low-degree rational/polynomial
representation in the scalar `d` to invert without inspecting `Omega(r)`
values.

### 3.2 Low-rank Hankel/tensor obstruction

Let `a_d = x(Q + [d]G)` over `F_p` (or `x([d]G)`). This sequence has period
exactly `r` (`r` prime; `a_d` is nonconstant and `a_{d+r}=a_d`). Any linear
recurrence over `F_p` satisfied by the whole sequence has characteristic
polynomial dividing `X^r - 1`. Since `r` is prime and `r != p`, every
irreducible factor of `X^r - 1` over `F_p` is a factor of
`(X^r-1)/(X-1) = Phi_r(X)` and has degree `ord_r(p)`. A nonconstant sequence
with period `r` cannot have minimal polynomial `X-1`; therefore its linear
complexity (and the rank of every sufficiently large Hankel matrix of the
sequence) is at least `ord_r(p)`.

For the five frozen curves, `ord_r(p)` is:

| bits | r | ord_r(p) | ord_r(p)/sqrt(r) |
|---:|---:|---:|---:|
| 16 | 65173 | 65172 | 255.3 |
| 20 | 1049941 | 1049940 | 1024.7 |
| 24 | 16777381 | 8388690 | 2048.0 |
| 28 | 268419587 | 268419586 | 16383.5 |
| 32 | 4294965679 | 2147482839 | 32768.0 |

Thus a low-rank Hankel/Dickson-style compression at dimension
`m ~ sqrt(r)` is impossible in principle on these curves: the required
recurrence order is `Omega(r)`, not `O(sqrt(r))`. Empirically, the charged
Berlekamp-Massey probe (`L=255`, `2L=510` values) returns linear complexity
exactly `255` (full `255 x 255` Hankel rank) on every one of the 25 targets;
its cost is `~148,409` charged units and is not a solver.

If one nevertheless uses fast polynomial arithmetic to manipulate a
degree-`D` eliminant/interpolant, then evaluating it at `r/D` giant points
costs `O~(D + r/D)` field operations (the polynomial-evaluation/Strassen
BSGS shape). Minimizing over `D` gives `D=Theta(sqrt(r))` and
`Theta~(sqrt(r))` time, with `Omega(sqrt(r))` stored field elements for a
degree-`sqrt(r)` table/polynomial. This is `alpha=1/2` time and `beta=1/2`
space, not `<0.50`. Any dense bilinear/tensor contraction on `m` coordinates
costs `Omega(m^2)` scalar operations; using fast matrix multiplication
`m^omega` with `omega >= 2` at `m=sqrt(r)` is worse than `sqrt(r)`. A
sub-`sqrt(r)` tensor would require rank/dimension below `ord_r(p)`, which
the periodicity bound excludes. This is the analytical prune required by the
task: disguised Strassen/polynomial-eval BSGS is discarded, not benchmarked
as a lead.

## 4. Direction B: auxiliary correspondences

### 4.1 Kummer fibration

The Kummer quotient `E -> P^1`, `P |-> x(P)`, identifies `P` and `-P` (degree
2, ramified at 2-torsion). It has no rational group law; a "Kummer ladder"
computes `x([d]G)` for a known `d` in `O(log d)` operations. Inverting
`d |-> x([d]G)` gives only `d` up to sign and is exactly ECDLP on the
2-to-1 quotient. There are `(r-1)/2` finite x-values up to sign; no fiber
compression below `Omega(sqrt(r))` follows without an explicit algebraic
inverse. The Kummer/elliptic-net identities checked above confirm that the
quotient recurrence carries no scalar-index equation of low degree.

### 4.2 Endomorphism and isogeny bridges

For any `alpha in End(E)` defined over `F_p` (`[pcc:unverified]`) and restricted to the cyclic
prime-order group `E(F_p) ~= Z/r`, there is a scalar
`lambda_alpha in F_r` such that `alpha(P) = [lambda_alpha]P` for all
`P in E(F_p)`. Hence `alpha(Q) = [lambda_alpha]Q = [d lambda_alpha]G`. This
is a group automorphism/scalar multiple of the same unknown `d`; if
`lambda_alpha != 0`, it is invertible and merely relabels `d`. If
`alpha = pi` (Frobenius), then `pi(P)=P` on `E(F_p)`, so `lambda_pi=1` and
the relation is tautological. An extra CM endomorphism (if any) still acts as
a scalar `lambda` in `F_r`; knowing `lambda` from its characteristic
polynomial and small rational map does not produce an equation separating `d`
from `Q` — it only gives `alpha(Q)=[lambda]Q`, already computable once `Q`
is given. No non-scalar endomorphism can act on the prime-order cyclic
rational subgroup. The identity check verifies `pi(P)=P` and
`#E(F_p)=r` on all five frozen curves.

An `F_p`-rational isogeny `phi:E -> E'` restricts to a homomorphism of
cyclic `r`-order subgroups. If `ker(phi) ∩ E(F_p) = {O}` (the only
possibility for prime order unless `r | deg phi`), it is an isomorphism on
`E(F_p)`; the DLP for `Q=dG` transports to `phi(Q)=d phi(G)` on a curve of
the same prime order. Since `r` is not smooth and we exclude special curves,
this is the same problem, with additional Vélu evaluation cost. If
`deg phi` is a multiple of `r`, the isogeny is not a practical bridge for
`r≈2^16..2^32` and still requires constructing the isogeny. No exponent gain.

### 4.3 `p`-adic lift obstruction

Let `G~, Q~` be arbitrary lifts of `G,Q` to `E(Z_p/p^k)`. Since
`Q = [d]G` modulo `p`, there exists a lift defect `T in E_1` (the kernel of
reduction to `~E(F_p)`) with

```
Q~ = [d] G~ + T.
```

Multiply by `r` to land in the formal group and apply the formal logarithm.
For `T in E_1`, `log([r]T) = r log(T)`. Dividing the logarithmic identity by
`p` modulo `p` gives a single observable `F_p` digit `w` and the relation

```
w = d*u + r*v   (mod p),    where
u = log([r]G~)/p mod p,   v = log(T)/p mod p is unknown.
```

If `r = p` (the anomalous/smart-attack case, explicitly banned), the `r*v`
term vanishes and `d = w/u mod p`, giving a linear-time attack. For every
ordinary prime-order curve here `r != p` and `r mod p != 0`; multiplication by
`r` is a unit on the formal group. For any candidate `d mod p`, one can choose
`v=(w-du)/r mod p`, so the observable digit gives no information about `d`:
the unknown lift defect absorbs it. Increasing precision to `p^k` introduces
one unknown `F_p` digit of `T` at each level while only `log_p r` digits of
`d` are sought, so the underdetermination persists; obtaining a canonical
lift (Teichmüller/Serre-Tate) that kills `T` would require solving the same
ordinary CM/lift problem and is not an efficient generic primitive.

`code/identity_check.sage` checks this numerically over `Q_p` on the small
ordinary prime-order curve `E/F_101: y^2=x^3+3x+17`, `r=107`, `G` a
nonidentity point, `d=37`, `Q=[37]G`. Hensel lifts `G~,Q~` give
`u=32, w=8, v=6` mod `p` with `w = d*u + r*v (mod 101)` (`r mod p=6`), and an
alternative exact lift of the same public `Q` (`x -> x+7p`, Hensel `y`)
changes `w` while satisfying `w2-w = r*v_D (mod p)`: the observable digit is
lift-dependent. On an anomalous curve over the same `F_101` (`a=1, b=32`,
order `101`) one has `r=p`, so the defect term vanishes mod `p` — confirming
why anomalous curves are both a real attack and excluded by the protocol.
The five frozen curves all satisfy `r != p` (listed in §3.2).

## 5. Direction C and exact baseline complexities

### 5.1 Allowed direct recurrence scan (control)

`P_{d+1}=P_d+G` with x-coordinate comparison and independent verification uses
`O(r)` point additions, `O(1)` field memory, no smoothness/factor base and no
birthday walk. Worst case `r-1` additions; average `r/2` for uniform
`d in {1,...,r-1}`. Therefore `C_scan = Theta(r)`, `alpha=1`. Per the frozen
protocol it is capped at 2,000,000 point additions per target, so 16/20-bit
curves complete and 24/28/32-bit cells are mostly censored; it cannot be a
lead.

### 5.2 Matched BSGS (banned baseline)

With `m = ceil(sqrt(r))`, `[pcc:unverified]` the counted implementation builds `[j]G` for
`j=0..m-1` (`m-1` point additions), computes `[m]G` by binary scalar
multiplication (`O(log m)` point ops), scans `R=Q-i[m]G` for at most
`ceil(r/m)` giants (`ceil(r/m)` point additions), and verifies each candidate
by scalar multiplication (`O(log r)` point ops). Thus

```
C_BSGS = (m + ceil(r/m) + O(log r)) * C_add + O(sqrt(r)) table/lookup
       = (2 sqrt(r) + O(log r)) * C_add + O(sqrt(r)),
```

so analytical `alpha=1/2` and `mu=1/2` (x-field words `m`, metadata `m`).

### 5.3 Matched Pollard rho (banned baseline)

The `r`-adding walk uses four public SplitMix64-derived large coefficient
vectors `(a_i,b_i) mod r` (`[pcc:unverified]`) and precomputes `[a_i]G+[b_i]Q` with charged scalar
multiplications (`O(n_rule log r)` point ops), then runs a deterministic
secret-independent PRNG stream choosing a rule per step, with a collision
table keyed by `x`. A collision `x(X_i)=x(X_j)` gives both sign forms
`(a_i-a_j)+(b_i-b_j)d=0` and `(a_i+a_j)+(b_i+b_j)d=0` mod `r`; each candidate
is verified by scalar multiplication. The birthday time is
`E[steps]=Theta(sqrt(r))` (random-walk constant `sqrt(pi r/2)`), so

```
C_rho = (sqrt(pi r/2) + O(log r)) * C_add + O(sqrt(r)) hash/table
      = Theta(sqrt(r)),    alpha=1/2,
```

with table memory `Theta(sqrt(r))` (`mu=1/2` for the matched table variant),
or lower memory in a distinguished-point variant at higher time. Setup cost is
charged once per target.

### 5.4 Generic lower bound

In the generic group model for a cyclic prime-order group of size `r`, after
`q` group queries the probability of solving an arbitrary DLP is at most
`q(q-1)/(2(r-1)) + O(1/r)` (Shoup 1997; sharpened success-probability
bounds by Corrigan-Gibbs and Kogan). Hence any constant-success generic
algorithm needs `q = Omega(sqrt(r))` group operations. Any candidate that
after removing all low-degree structure reduces to the generic group action is
therefore subject to the same exponent `1/2`. The structural bounds above
show our three directions supply no degree/rank `< sqrt(r)` shortcut on the
frozen ordinary prime-order curves.

## 6. Empirical ladder (frozen curves)

Curves and targets are listed in `PROTOCOL.md` and `frozen_instances.json`.
All 25 targets were generated from sealed SHA-256-derived scalars; the solver
runner opened only public `(p,a,b,G,Q,r)`. Full raw rows are in
`data/ladder_raw.json`; external verification is in
`data/verification_report.json` after recording:
`data/ladder_raw.json` SHA-256
`96e5c1c9519584788181dd8687229bb336044184aafcab535cb29760bc44fcb4`.

| arm | verified / 25 | censored | `alpha` (`C` with `w_I=16`) | 95% CI | `R^2` | space slope `mu` |
|---|---:|---:|---:|---|---:|---:|
| BSGS (reference) | 25 | 0 | 0.4892 | [0.4684, 0.5099] | 0.9894 | 0.4998 |
| Pollard rho (reference) | 25 | 0 | 0.4559 | [0.4066, 0.5051] | 0.9347 | 0.5166 |
| direct scan (allowed control) | 11 | 14 | 0.5679 (all complete; noisy) / 0.9699 (16+20 bits only) | wide / [−0.058, 1.998] | 0.186 / 0.300 | O(1) |
| Hankel/BM probe (non-solver) | 0 (does not solve) | 0 | not a solver; LC=255 full on 25/25 | — | — | O(L) |

Notes:

- The BSGS and rho slopes are slightly below `0.50` because of finite-size
  constant/logarithmic setup and inversion pricing; their 95% CIs include
  `0.50`, their analytical exponents are exactly `1/2`, and both mechanisms are
  explicitly disqualified as candidates in `PROTOCOL.md` §1. A slope below
  `0.50` on a banned reference is not a lead.
- `w_I in {0,16,32}` sensitivity: BSGS `0.4864/0.4892/0.4894`, rho
  `0.4413/0.4559/0.4572`, direct `0.5673/0.5679/0.5679`; the qualitative
  conclusion is unchanged.
- Per-size BSGS median charged work is
  `6715, 27969, 140159, 386521, 1484828` at `16/20/24/28/32` bits; rho medians are
  `7561, 22161, 57020, 351003, 1338372`. Paired rho/BSGS median ratios are
  `1.12, 0.87, 0.50, 0.91, 0.90`.
- Direct scan completes all 16- and 20-bit targets (the 20-bit curve has
  `r=1,049,941 < 2,000,000`); at 24/28/32 bits it is censored by the frozen
  2,000,000-point-addition cap for all but one 24-bit target (which happened to
  have a small scalar). Censoring is preserved, not silently resized.
- BM probe returns `LC=255` and `full_rank_L=true` on all 25 targets; no
  low-rank recurrence is present at the `sqrt(r)`-scale test dimension. Its
  fixed-`L` cost (`~148k`) is intentionally not a solver scaling claim.
- External verification: all 25 scalar commitments match, all 25 public
  `Q` satisfy `Q=dG` and lie on the curve, all 61 scalar rows with a claimed
  recovery match the sealed secret and verify `dG=Q`, all 14 censored rows have
  no scalar claim, and the 16-bit repeat is math-byte-identical to the main
  panel.

## 7. Conclusion: exact obstruction and scope

No analytical or empirical `alpha < 0.50` lead was found. The obstruction is
threefold and exact for the tested family:

1. **Index/rank obstruction.** Division-polynomial/elliptic-net recurrences
   have degree `Theta(d^2)` and period `r`; any `F_p`-linear recurrence
   representation has order at least `ord_r(p) = Omega(r)` on the frozen
   curves, so no low-rank Hankel/tensor contraction at scale `sqrt(r)` exists.
   Fast polynomial evaluation/root finding only reproduces the `D + r/D`
   `Theta~(sqrt(r))` time and `Omega(sqrt(r))` space tradeoff, `alpha=0.50`.
2. **Information obstruction.** Kummer quotienting identifies `+/-`, and every
   computable endomorphism/isogeny on the cyclic prime-order subgroup acts by
   a scalar already determined by `Q`; it creates no new equation for `d`.
3. **Lift obstruction.** For ordinary `r != p`, the `p`-adic formal-log digit
   is multiplied by an unknown lift defect `v` with coefficient `r` a unit in
   `F_p`; the digit is absorbed. Only anomalous `r=p` (excluded and disallowed)
   cancels `v`.

Combined with the Shoup generic `Omega(sqrt(r))` lower bound, the tested
classical non-smoothness/non-birthday mechanisms all collapse back to
`Omega(r^(1/2))` (or worse, `O(r)` for direct scanning). This is a toy/small
16–32-bit empirical demonstration plus symbolic/structural derivation, not an
unconditional lower bound against every conceivable non-generic algorithm and
not an extrapolation to cryptographic sizes beyond the stated obstruction.

## 8. Identity-check and artifact index

- `code/freeze_curves.sage` — deterministic curve/target freeze.
- `code/ec_counted.py` — exact charged arithmetic and all arms.
- `code/run_ladder.py`, `code/analyze.py`, `code/verify_targets.py` — ladder,
  OLS/space analysis, external verification.
- `code/identity_check.sage`, `proof/identity_check.json` — SageMath 10.9
  symbolic/numeric identity checks (all pass).
- `frozen_instances.json` / `frozen_secrets.json` — public manifest and
  sealed scalars (commitment hash recorded in public manifest).
- `data/ladder_raw.json`, `data/ladder_repeat16.json`,
  `data/analysis_summary.json`, `data/verification_report.json` — raw ladder,
  repeat, fits, independent verification.
- `logs/` — freeze, ladder, repeat, identity-check, analysis, and verification
  logs; the rejected first rho engineering attempt is retained separately as
  `data/ladder_raw_attempt1_invalid_rho.json` and
  `logs/ladder_main_attempt1_invalid_rho.log` and is excluded from all fits.
- `PROTOCOL.md`, `THEORY.md`, `ARTIFACTS.json` — protocol, this document, and
  byte/SHA-256 manifest uploaded to `gs://clyde-frog/classical-prime-ecdlp-20261225/`.
  `ARTIFACTS.json` lists every uploaded file by relative path, byte count, and
  SHA-256 (excluding itself, since a file cannot contain its own hash).

No `alpha < 0.50` claim is made.
