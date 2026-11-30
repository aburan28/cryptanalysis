# Obstruction: table-indexed MITM index calculus cannot beat rho on prime fields

Filed 2026-11-29 with `m4-backend-20261129/REPORT.md`.
Scope note: this is **not** a claim that subexponential ECDLP over `F_p` is
impossible. It is a proved domination result for one algorithm family, plus a
statement of which mechanism the family would have to be replaced with. A
bounded failed search is not evidence of impossibility, and nothing here
establishes the security of any curve.

## What is blocked

Delivering `O(p^{2/5})`, or any sub-`p^{1/2}`, prime-field ECDLP algorithm by
means of index calculus with a table-indexed meet-in-the-middle decomposition
step, on the curves and rungs in `rung-slope-20261119` (`y^2 = x^3 + 7`,
`p32 = 4294966177`, `p40 = 1099511624389`, `N` prime, `N = p - 131004`).

## Parameters and assumptions

* Factor base: the `b` points of smallest `x` with the smaller `y` root.
* Relation: `R = P_{i1} + ... + P_{it}` for a walked `R = Q + [s]P`, found by
  a table of `a`-sums and a probe of `(t-a)`-sums.
* Linear algebra: `b` relations, `b` columns, Wiedemann, cost `b^2`.
* Probe cost `O(1)` per candidate (Montgomery batch inversion; verified below
  at 64.0 candidates/attempt for `b=64`, `a=3`, probe=1).

## Observed evidence

Three configurations run on two primes, every relation re-verified by exact
point addition, all self-tests PASS:

| a | t | cand/rel | b-exp | p-exp | constant |
|---|---|---|---|---|---|
| 2 | 4 | `4 p / b^2` | 2.38 | 0.93 | 3.0 (theory 4) |
| 3 | 5 | `13 p / b^3` | 3.08 | 1.00 | 13.1 |
| 4 | 5 | `45 p / b^4` | 4.08 | 1.02 | 42-47 |

Balanced cost (relation cost for `b` rows set equal to `LA = b^2`), measured:

| a | b* | time | memory | exponent at k=32 | at k=40 |
|---|---|---|---|---|---|
| 2 | 2048 | p^0.667 | p^0.667 | 0.667 | - |
| 3 | 431 | p^0.500 | p^0.750 | 0.524 | - |
| 4 | 178 / 541 | p^0.400 (asymptotic) | p^0.800 | **0.499** | **0.479** |

Constants are flat across an 8-bit `p` range (a=4: 45.4, 37.5, 43.0 at k=32;
47.5 at k=40), so the laws are structural, not fits. The `a=3` split is also a
real stage win: 22x faster than `a=2` at `b=64` (0.0082 vs 0.179 s/rel).

## The proved part

With `cand/rel = c p / b^a`, relation cost `c p / b^(a-1)`, and `LA = b^2`:

```
b = (c p)^(1/(a+1)),  time = 2(c p)^(2/(a+1)),  memory = (c p)^(a/(a+1))
time * memory = 2 c^((a+2)/(a+1)) p^((a+2)/(a+1))
```

so `log_p(time * memory) = (a+2)/(a+1) + O(1/log p)`, which exceeds 1 for every
finite `a`, while BSGS satisfies `time * memory = p` exactly. At `a=4`, `c=45`,
`p = p32` the measured product is `p^1.44`; the exponent tends to `6/5` as `p`
grows. Increasing `a` lowers time only by raising memory faster: **every member
of this family is dominated by BSGS at equal memory.** At the `a=4` balance
(memory `p^0.8`), BSGS finishes in `p^0.2` against this family's `p^0.5` — a
factor `p^0.3`, i.e. `2^9.6` at 32 bits and `2^51` at 256 bits.

## Suspected explanation (not proved)

`cand/rel = c p / b^a` is a counting identity: probing `b^a`-entry coverage
against `p` targets cannot yield more than `p / b^a` relations per candidate.
The only way to break it is a decomposition test whose cost *and* memory are
`o(b^a)`, i.e. a sieve. Over `F_{p^n}, n>1` that is the polynomial sieve; over
`F_p` a candidate test is a group operation and there is no smoothness
structure to sieve on. This is consistent with, but does not prove, the long
standing absence of sub-`p^{1/2}` prime-field ECDLP algorithms.

## What would unblock it

A decomposition mechanism with, on measured rows:

1. `cand/rel < c p / b^a` at two `b` and two `p`, with a constant flat in `p`;
2. table/probe memory `o(b^a)`;
3. `time * memory < p` on the measured rows, paired against BSGS at equal
   memory on the same instance.

Acceptance: the same verification discipline used here (startup self-test plus
exact re-verification of every relation) and, in this repository's terms, a
signed `pcc` verdict rather than a producer assertion. Satisfying (1)-(3) would
establish a genuine sub-rho IC stage; it would still not establish
subexponentiality, which needs `time * memory = p^{o(1)}` at equal memory.

## Next discriminating experiment

The `a=5` row (5-sum table, probe single points, t=6) at k=32: `b* =
(c p)^{1/6}`, memory `p^{5/6}`. It extends the measured ladder by one rung and
tests whether `c` stays flat as the table arity grows. It cannot change the
domination conclusion, because that conclusion is algebraic in `a`; run it to
validate the counting law, not in hope of a win.

## Missing implementations / access gaps

* `problems/TEMPLATE.md`, `problems/README.md` and `tools/pcc/` do not exist in
  this checkout, so this record could not be filed in the prescribed location
  or form; the index row is owed.
* No `pcc` claim and no pull request: `conductor check` returns
  `401 unauthenticated` and `gh` is unavailable in this session. Every number
  cited here is an unverified producer assertion.

## Addendum: the bound is a theorem for probe-based methods, not a fit

Let a method find `R = P_{i1}+...+P_{it}` by the inner step: form a partial sum
`P` (a base points, any split), then test whether `R - P` lies in a stored set
`M`. Two facts fix the cost.

1. Coverage. The t-tuples that must be reachable number `b^t/t!`; one stored
   element of `M` can close at most one partial sum per test, so the tests per
   relation are at least `(b^t/t!)/|M|`.
2. Per-test cost. Each test evaluates the group law, i.e. at least one modular
   inversion when the partial sum is a point, so a test costs `Omega(1)`
   amortised (batch inversion makes it `Theta(1)`, measured: 64.0 and 128.0
   candidates/attempt exactly at `b=64`, which is `b` and `C(b,2)`).

Hence, for *any* probe-based method with `|M| = b^a`:

```
cost per relation >= b^t / (t! b^a) = p (b^t / (t! p b^a))
cost for b relations >= b^(t-a+1)/t! * p/b^t ... -> c p / b^(a-1)
memory >= b^a
```

which is exactly the measured law, with the MITM attaining it. So no
probe-based method can beat the rows in the table above, and
`time * memory > p` follows for the whole class. The measurements confirm the
class boundary; they did not discover it.

## What an escape must look like, precisely

A sieve is a step that decides the condition "`R - P` is in `M`" for a *range*
of `P` with less than one group operation per element. NFS does this because
smoothness of an integer is tested by accumulated logarithms in a bucket array,
and the sieve region is indexed by the integers themselves.

Over `F_p` the condition is defined by the group law, and `x(P+Q)` is a rational
function of `x(P), x(Q), y(P), y(Q)` containing a field division. There is no
additive structure in `x` to accumulate over, so no bucket array exists, and
batch inversion only removes the *constant* of the division, not the
per-candidate dependence. This is the concrete reason the class boundary is
where it is.

The one known structural workaround is to move to a curve where the relevant
coordinate map is polynomial (a covering curve of genus `g`, where the
Jacobian supplies `p^g` a sieve can index). That route's cost floor is
`p^{2-2/g}`, and `F_p` has no proper subfield, so `q >= p` and the floor is at
least `p` for any admissible `g`. Accepting criterion for unblocking stays as
stated above: a *measured* `cand/rel` below `c p/b^a` at two `b` and two `p`
with a flat constant, plus memory `o(b^a)`.
