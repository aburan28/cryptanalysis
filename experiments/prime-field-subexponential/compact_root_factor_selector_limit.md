# A compact factor witness still has a large full factor algebra

Let `G` be a squarefree split polynomial with `s` roots in `F_p`, and let

`U=X^m+c_(m-1)X^(m-1)+...+c_0`.

The condition `U|G` encodes an `m`-subset of the roots with only `m`
coefficients. The coordinate ring defined by the `m` coefficients of
`rem(G,U)=0` has dimension `binom(s,m)` over `F_p`. Indeed, its geometric
points are exactly the monic factors indexed by the subsets. At a factor
`G=UV`, squarefreeness gives `gcd(U,V)=1`. An infinitesimal deformation
`U+epsilon*dU` preserving the factorization satisfies
`V*dU+U*dV=0`; reducing modulo `U` forces `dU=0`, since `V` is invertible
modulo `U` and `deg dU<m`. Thus every point is reduced and the algebra is
finite étale. A solver that explicitly constructs its full normal-form
basis must materialize `binom(s,m)` field coordinates. This bound does not
apply to a targeted circuit or resultant that avoids the full basis.

For a subgroup `H` of order `B|p-1`, `U|X^B-1` is a compact prefilter.
Only roots where the curve has a rational point belong in the exact split
pool, so the true selector is `U|G_split`, where `G_split` is the product
over those roots. The [frozen protocol](compact_root_factor_selector_protocol.md)
and [complete raw rows](compact_root_factor_selector.json.gz) exhaust that
selector on three retained genus-two fields. The frozen command produced a
pretty-printed JSON file; a second run reproduced it byte-for-byte. For PR
reviewability the full raw file was then packaged with deterministic
`gzip -n -9`, shrinking it from 6.0 MiB to 164 KiB without dropping rows.
Decompression compared byte-for-byte with the original before packaging.
Every factor passed both divisibility checks, and every
signing's target was computed by direct Jacobian addition. [pcc:unverified]

| `p` | `B` | split roots `s` | `m` | factors `binom(s,m)` | signings | covered `#J` classes | `#J` | charged additions |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 31 | 15 | 9 | 2 | 36 | 144 | 144 | 1,253 | 288 |
| 31 | 15 | 9 | 3 | 84 | 672 | 600 | 1,253 | 2,016 |
| 31 | 15 | 9 | 4 | 126 | 2,016 | 1,110 | 1,253 | 8,064 |
| 53 | 26 | 11 | 2 | 55 | 220 | 220 | 2,719 | 440 |
| 53 | 26 | 11 | 3 | 165 | 1,320 | 1,100 | 2,719 | 3,960 |
| 53 | 26 | 11 | 4 | 330 | 5,280 | 2,392 | 2,719 | 21,120 |
| 61 | 20 | 10 | 2 | 45 | 162 | 162 | 4,166 | 324 |
| 61 | 20 | 10 | 3 | 120 | 816 | 778 | 4,166 | 2,448 |
| 61 | 20 | 10 | 4 | 210 | 2,688 | 2,100 | 4,166 | 10,752 |

The `p=61` subgroup contains one ramified split abscissa, `x=34`, with
only one signing; this explains its smaller signing counts. Every row also
charges two polynomial divisions per factor. The finite target coverage
shows that the encoding retains the intended relation supply. It does not
measure the cost of finding one factor for an arbitrary target.

For any sourced split pool with `s=Theta(B)` at the long-sum occupancy
scale `B=exp(Theta(sqrt(log p log log p)))` and
`m=(g+o(1))log p/log B`, Stirling gives

`log binom(s,m)=(g+o(1))log p`.

Thus a full factor-coordinate algebra or exhaustive factor scan costs
`p^(g+o(1))` even though the witness uses only `m` coefficients. Random
split-point sampling can construct such a pool in `p^o(1)` work; a
multiplicative subgroup of size `B=p^o(1)` is not guaranteed to have
`Theta(B)` split fibers. The sparse `X^B-1` prefilter is therefore an
extra structure only on fields and subgroups where that supply is proved
or observed. The remaining constructive
question is whether the target Jacobian condition can be solved directly
inside that circuit without expanding the factor algebra. No such solver,
end-to-end exponent improvement, or generic fixed-genus `p^o(1)` DLP
algorithm follows from this control. [pcc:unverified]
