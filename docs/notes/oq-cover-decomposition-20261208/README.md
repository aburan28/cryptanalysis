# The Õ(q) story of the cover-and-decomposition deck: a source-linked cost-model note

**Status (2026-12-08).** A technical note, not a study and not an experiment.
It derives and quotes the asymptotic cost models of the genus-3 index-calculus
methods in the Vitse–Joux cover-and-decomposition deck, and sets them beside
the scaling this repository has actually measured. It introduces no engine
code and runs nothing. Every formula is labelled **quoted-from-source** (with
the paper) or **derived-here** (with the derivation); every measured number
links to the evidence README and table it is read from.

**What this note says:** what each method in the deck is *expected* to cost as
a function of the ground-field size `q` (for a fixed genus `g`), and how that
compares, size for size, with the log-log slopes this repository has fitted on
toy instances.

**What this note does not say:** it makes no claim that any method here beats
Pollard rho, and no claim about any exponent of this repository's engine.
**Documentation does not establish a speedup** (owner success criterion; see
[AGENTS.md](../../../AGENTS.md), "Success criterion"). A measured, verified
improvement over the index-calculus baseline is established only by a
pre-registered A/B with receipts, of which the three studies cited in §6 are
the record. `[pcc:unverified]`

**Scope.** Public, textbook complexity theory and published challenge
parameters only. No operational target.

**Prior art / novelty.** The shared `research-kb` server was unreachable from
the authoring session (no MCP endpoint, no CLI executable), so this note makes
**no novelty or "first/not-known" claim**; it only collates published results,
each cited inline and in §8, and derivations marked as such. (AGENTS.md,
"Shared knowledge base".)

---

## 1. Notation and the one picture to keep

Let `C` be a curve of genus `g` over a finite field `F_q`, and let `J = Jac(C)`
be its degree-0 class group (the Jacobian), with `#J ≈ q^g` by the Hasse–Weil
estimate `|#J − q^g| = O(q^{g−1/2})`. The discrete-logarithm problem (DLP) is:
given `D1, D2 ∈ J` with `D2 ∈ ⟨D1⟩`, find `k` with `D2 = [k]D1`. Write `r` for
the (prime) order of the subgroup, `r ≈ q^g` in the cryptographic case.

Two cost regimes bound the whole deck:

* **Generic (Pollard rho):** `Õ(q^{g/2})` group operations — it does not read
  the curve's geometry.
* **Index calculus (decomposition):** a factor base of `≈ q` degree-1 places,
  relations found by decomposing random group elements into factor-base
  points, then sparse linear algebra. For fixed `g` this is sub-`q^{g/2}` once
  `g ≥ 3`, and the deck's refinements push the exponent down further.

The crossover at `g = 3` is the reason the deck exists: rho costs `q^{3/2}`,
plain decomposition costs `q^2` (worse), but the large-prime and plane-quartic
refinements reach `q^{4/3}` and `q^1` (better). Everything below is a
derivation or a quotation of one of those exponents, and then a measurement.

`Õ(·)` suppresses factors polynomial in `log q`; for a **fixed** genus `g` it
also suppresses factors depending only on `g` (e.g. `g!`). This note is
explicit about which cost sits in the `Õ` and which is the exponent of `q`,
because at the field sizes this repository measures (§6) the suppressed factors
dominate.

---

## 2. Pollard rho at the same group order (the reference)

**Cost (quoted-from-source, constant):** the expected number of group
operations for Pollard rho on a cyclic group of prime order `r` is
`√(πr/2) · (1 + o(1))` ([Pollard 1978]; [Teske 1998] for the additive-walk
constant). **Derived-here (exponent):** with `r ≈ q^g`,

> `T_rho = √(πr/2) ≈ (√(π/2)) · q^{g/2}`   group operations.

For `g = 3`, `T_rho = Õ(q^{3/2})`. **Automorphisms (quoted-from-source):** an
automorphism group of order `m` acting on `J` (including the hyperelliptic
involution `[−1]`) speeds rho by a factor `√m`, giving `√(πr/(2m))`
([Duursma–Gaudry–Morain 1999]; [Gallant–Lambert–Vanstone 2000] for `[−1]`).
The exponent `q^{g/2}` is unchanged; `m` enters the constant.

This is the matched reference on every row of §6. The repository implements two
rho cost models: `rhop` (hyperelliptic involution only, `m = 2`) and `rhopa`
(the order-`m` automorphism of the special family, used as the stricter
model). Their fitted total slope is `1.500 (1.498–1.503)`, i.e. `q^{3/2}`
exactly, which is the internal check that the measured abscissa is `q`
([hec-profile README, H4](../../../suite/docs/highgenus/evidence/hec-profile-20261208/README.md#h4---scaling)).

---

## 3. Point decomposition in genus `g` (Nagao / Gaudry / Semaev)

The method of the deck's relation stage. Sources: [Gaudry 2009] (abelian
varieties / ECDLP over extensions, summation-polynomial decomposition),
[Nagao 2007] (decomposed attack for hyperelliptic Jacobians over extension
fields), [Semaev 2004] (summation polynomials), with the hyperelliptic
small-genus analysis in [Gaudry–Thériault–Thomé–Diem 2007].

### 3.1 Factor base (derived-here)

Take the factor base `F` to be the degree-1 places of `C`, i.e. the points of
`C(F_q)`. By Hasse–Weil `#C(F_q) = q + 1 − t` with `|t| ≤ 2g√q`, so

> `|F| ≈ q`   (degree-1 places).

The hyperelliptic involution identifies `P` and its conjugate `P̄`
(`log P̄ = −log P`), which halves the number of *columns* to `≈ q/2` — a
constant factor, not an exponent change (derived-here; this is the repository's
"± fold", §6). A larger automorphism of order `m` divides the columns by `≈ m`
(again a constant factor).

### 3.2 Relation probability (derived-here, with the quoted constant)

A uniformly random element of `J` is represented by a reduced divisor of degree
`g`; in Mumford form its first coordinate `u(x)` is a degree-`g` polynomial
over `F_q`. The element is a **relation** (decomposes over `F`) exactly when
`u(x)` splits into `g` distinct degree-1 factors over `F_q`. The proportion of
monic degree-`g` polynomials that split into distinct linear factors over
`F_q` tends to `1/g!` as `q → ∞` (the number of unordered `g`-subsets of roots,
`C(q, g) ≈ q^g/g!`, against the `≈ q^g` monic degree-`g` polynomials). Hence

> `Pr[random element decomposes] ≈ 1/g!`   (quoted constant `1/g!`;
> [Gaudry–Thériault–Thomé–Diem 2007, §2]).

Each candidate is a random walk element `R = a·D1 + b·D2`; testing it costs one
Jacobian reduction plus a smoothness test (factoring `u(x)` over `F_q`), both
`poly(log q)` for fixed `g`. So the expected cost of **one relation** is
`g! · poly(log q) = Õ(1)` for fixed `g`.

### 3.3 Plain decomposition is `Õ(q²)` (derived-here)

To solve the sparse system we need about `|F| ≈ q` relations (one more than the
number of unknowns). Collecting them costs `q · Õ(1) = Õ(q)`. The relation
matrix is `q × q` with `O(g)` non-zeros per row; a sparse solver
(Lanczos/Wiedemann) over `F_r` costs `Õ(|F|^2) = Õ(q^2)` field operations. The
linear algebra dominates:

> `T_plain = Õ(q) + Õ(q^2) = Õ(q^2)`   (derived-here; matches [Gaudry 2009]).

For `g = 3` this is `q^2`, which is **above** rho's `q^{3/2}`: plain
degree-1 decomposition does not fall below rho's cost at genus 3. The repository's "Arm 1"
measured a log-log slope `1.98 (1.96–2.01)`, read as matching `q^2`
([hec-decomposition README, D4 / §scaling](../../../suite/docs/highgenus/evidence/hec-decomposition-20261204/README.md)).
The deck's job is to remove the `q^2` linear-algebra wall.

---

## 4. Large-prime variations (balancing the two stages)

The `q^2` wall comes from a factor base as large as the relation count. The
large-prime variations shrink the *reduced* factor base and recover the missing
relations by combining ones that share "large prime" places outside the base.

### 4.1 The balancing argument (derived-here)

Let the reduced factor base have size `B = q^{α}` with `0 < α < 1`. A relation
with one place outside the base ("single large prime") is kept and later
matched; two such relations sharing the same large prime combine into one full
relation (derived-here, standard graph/elimination step). The number of
distinct large primes is `≈ q`, so by a birthday argument `≈ B^2/q` combined
relations arise from `B`-many singles with large primes — and the system needs
`≈ B` relations. Collection cost scales like `q/B · B = q` per useful relation
family and linear algebra like `B^2`; balancing collection against linear
algebra (`q^{2−α}` vs `q^{2α}`, the standard two-stage balance for the
double-prime graph) gives the optimum near `α = 1 − 1/g`, i.e.
`B ≈ q^{1−1/g}` and total `≈ q^{2−2/g}`. The exact exponents below are quoted
from the sources; the balance above is the derived-here sketch of why `α`
lands near `1 − 1/g`.

### 4.2 Single large prime (quoted-from-source)

[Thériault 2003] gives, for a hyperelliptic Jacobian of genus `g` in imaginary
quadratic representation,

> `T_single = Õ(q^{2 − 4/(2g+1)})`   (quoted; [Thériault 2003]).

For `g = 3`: `2 − 4/7 = 10/7 ≈ 1.428`. (The 2007 double-prime paper restates
this single-prime genus-3 exponent as `q^{1.428…}`;
[Gaudry–Thériault–Thomé–Diem 2007].) This is **below** rho's `q^{3/2}` at
`g = 3`, and it lowers both the constant and the exponent of plain decomposition.

### 4.3 Double large prime (quoted-from-source)

[Gaudry–Thériault–Thomé–Diem 2007] give the double-large-prime variation with

> `T_double = Õ(q^{2 − 2/g})`   (quoted; heuristic in 2007,
> proven for every fixed `g ≥ 2` by [Diem 2011]).

For `g = 3`: `2 − 2/3 = 4/3 ≈ 1.333`. This is the deck's headline
hyperelliptic exponent and the target of the repository's "Arm 2". What the
double-prime variation changes relative to single-prime: a smaller reduced base
(`q^{1−1/g}` vs `q^{1−2/(2g+1)}`) and a larger-prime *graph* (two large primes
per relation), lowering the exponent from `2 − 4/(2g+1)` to `2 − 2/g` and
raising the constant (the graph/merge bookkeeping). [Gaudry–Thériault–Thomé–Diem
2007] report it surpasses rho at genus 3 even at small field sizes.

---

## 5. Diem plane-curve line relations, and the cover chain over `F_{q^6}`

### 5.1 Plane quartics: `Õ(q)` from line relations (quoted-from-source + mechanism)

A non-hyperelliptic genus-3 curve is a smooth **plane quartic** `C ⊂ P^2`,
degree `d = 4`. [Diem 2006] collects relations geometrically: a line `ℓ ⊂ P^2`
meets `C` in `d = 4` points (by Bézout), and the four intersection points sum
to the hyperplane (canonical) class in `J` — one relation per line, among
factor-base points, with the hyperplane class as an extra column (the "line
relations" the repository's plane-quartic model implements; see
[`ic hec --model plane-quartic`](../../../suite/docs/highgenus/RESULTS.md)).
Lines through a fixed rational point give relations cheaply. [Diem 2006] gives
the heuristic cost for a plane model of fixed degree `d ≥ 4`:

> `T_plane = Õ(q^{2 − 2/(d−2)})`   (quoted; [Diem 2006]).

For `d = 4` (plane quartic, genus 3): `2 − 2/2 = 1`, i.e.

> `T_quartic = Õ(q)`   (quoted; [Diem 2005/2006]).

This is the deck's lowest genus-3 exponent and is **below** both rho (`q^{3/2}`)
and the hyperelliptic double-prime arm (`q^{4/3}`). It is why non-hyperelliptic
genus-3 curves are considered weak for DLP ([Diem 2006]; [Smith 2009] transfers
many hyperelliptic genus-3 instances to this case by isogeny). For `d = 5`
(plane quintic): `2 − 2/3 = 4/3`.

### 5.2 Cover and decomposition over `F_{q^6}` (quoted-from-source, chain)

[Joux–Vitse 2012] attack `E / F_{q^6}` (an elliptic curve over a degree-6
extension) by chaining a cover step with a decomposition step:

1. **GHS cover (Weil descent):** build a cover `H → E` so that the DLP on
   `E(F_{q^6})` transfers to the Jacobian of a curve `H` of genus 3 defined
   over the subfield `F_{q^2}` ([Gaudry–Hess–Smart 2002] for the GHS
   construction; [Joux–Vitse 2012] for the genus-3 target over `F_{q^2}`). The
   transfer is a one-time setup: constructing the cover and transporting
   `D1, D2` costs `poly(log q)` for fixed degrees, not a power of `q`.
2. **Decomposition over `F_{q^2}`:** run point decomposition (Nagao-style,
   §3) with sieving on `Jac(H)(F_{q^2})`, whose size is `≈ (q^2)^3 = q^6`,
   matching `#E(F_{q^6})`. The decomposition cost is governed by the subfield
   `q' = q^2` and the genus-3 exponents of §3–§4.

**Derived-here, the exponent bookkeeping.** With `q' = q^2` the genus-3
decomposition over `F_{q'}` costs, per §4.3, `Õ((q')^{4/3}) = Õ(q^{8/3})` in the
double-prime regime, against generic rho on the `q^6`-size group at
`Õ((q^6)^{1/2}) = Õ(q^3)`. So the cover-and-decomposition chain is expected
below rho on `F_{q^6}` by an exponent gap `q^3 → q^{8/3}` (the exact constants
and the realised regime are in [Joux–Vitse 2012], which reports a DLP computation completed on
a curve over a 130-bit degree-6 field that prior algorithms could not reach).
The quoted part is the chain and the record; the `q^{8/3}`-vs-`q^3` arithmetic
is the derived-here consequence of substituting `q' = q^2` into §4.3, stated as
an exponent comparison only, not a claim about this repository.

---

## 6. This repository's measured scaling, and why it differs

The repository has three pre-registered, receipt-backed A/B studies on the
hyperelliptic family `y² = c(x⁷ + a)` (genus 3) and the decomposition arms.
Their fitted **log-log slope of a cost metric on `log q`** is the measured
analogue of the exponents of §2–§4. All numbers below are read from the cited
tables; none is recomputed here.

| arm / method | measured total-cost slope (95% boot.) | source table | §-derived exponent for `g=3` |
|:--|:--|:--|:--|
| Pollard rho models (`rhop`, `rhopa`) | `1.500 (1.498–1.503)` | [hec-profile H4](../../../suite/docs/highgenus/evidence/hec-profile-20261208/README.md#h4---scaling) | `3/2 = 1.5` (§2) |
| plain decomposition, full base ("Arm 1") | `1.98 (1.96–2.01)` | [hec-decomposition](../../../suite/docs/highgenus/evidence/hec-decomposition-20261204/README.md) | `2` (§3.3) |
| double-large-prime, reduced base ("Arm 2") | `1.66 (1.64–1.68)` vs realised `q`; `1.57` vs `q=2^{nb/3}` | [hec-decomposition D4](../../../suite/docs/highgenus/evidence/hec-decomposition-20261204/README.md) | `4/3 = 1.333` (§4.3) |
| order-14 automorphism fold (comb + fast-places) | `1.134 (1.111–1.157)` off / `1.149 (1.131–1.165)` on | [hec-profile H4](../../../suite/docs/highgenus/evidence/hec-profile-20261208/README.md#h4---scaling); [hec-restart H4](../../../suite/docs/highgenus/evidence/hec-restart-20261207/README.md) `1.119 (1.094–1.144)` | — (no matching asymptotic; see below) |
| ± fold (hyperelliptic involution only) | `1.601 (1.586–1.617)` off / `1.613` on | [hec-profile H4](../../../suite/docs/highgenus/evidence/hec-profile-20261208/README.md#h4---scaling); [hec-restart H4](../../../suite/docs/highgenus/evidence/hec-restart-20261207/README.md) `1.600` | — |

**Reading the agreements first.** The rho models fit `1.50` exactly (`q^{3/2}`,
§2), and plain decomposition fits `≈ 1.98`, i.e. `q^2` (§3.3). These two
confirm the abscissa is `q` and the engine's accounting behaves as the theory
predicts where the theory is clean. `[pcc:unverified]`

**Why the double-prime arm reads `1.57–1.66`, not `1.333`.** The measured Arm 2
slope sits above the `4/3` exponent of §4.3, and the hec-decomposition study
registered `1.40` as the threshold for "support" and recorded that the fit
**does not reach it** at the sizes measured
([hec-decomposition D4](../../../suite/docs/highgenus/evidence/hec-decomposition-20261204/README.md)).
The study attributes this to toy sizes (`nb 34–44`, `q ≈ 10^3–10^4`), a
pilot-chosen `α` path, and lower-order terms; the `q^{4/3}` balance of §4.1 is
asymptotic and the `B^2`-vs-`q^{2−α}` crossover is not yet in force at these
sizes. This is reported there as a measured negative for the sub-rho exponent
claim, not as a refutation of §4.3. `[pcc:unverified]`

**Why the order-14 arm reads `≈ 1.13`, below *every* exponent in §2–§4.** This
is the point where the measurement must **not** be read as an exponent. The
order-14 fold's low slope is a toy-size and constant-factor artifact, for four
reasons, all documented in the cited studies:

1. **The metric at these sizes is dominated by near-linear stages, not the
   `q^2` linear algebra.** At `nb 52` the relation stage is `74 %` of the
   order-14 arm's end-to-end seconds (`74–86 %` across `nb 40–52`) and the
   linear algebra is `≈ 15 %`
   ([hec-profile H5 / "what remains"](../../../suite/docs/highgenus/evidence/hec-profile-20261208/README.md#h5---where-the-saving-comes-from)).
   The `q^2` term (which would push the slope up) has not yet overtaken the
   `≈ q` relation term, so the fitted slope reflects the sub-dominant stages,
   not the asymptotic exponent.
2. **The factor-base enumeration is `Θ(p log p)` field operations, not a power
   of `q`** — a near-linear stage with a `log` factor, explicitly a constant/
   log effect and "not an exponent change"
   ([hec-profile verdict & Disclosure](../../../suite/docs/highgenus/evidence/hec-profile-20261208/README.md#verdict-the-prereg-outcome-wording-with-the-deviations-listed-in-disclosure-20)).
3. **The order-14 automorphism fold is a constant `≈ 14×` on columns and
   `≈ 196×` on the linear algebra** — a family-specific constant factor (§3.1),
   which suppresses the `q^2` LA term by a constant and so flattens the fitted
   slope over the narrow range, while rho gains only `√14` in its *constant*
   (§2), exponent unchanged.
4. **Four sizes, three seeds, OLS with a seed-bootstrap** is a descriptive fit
   over `nb 40–52`, not an asymptotic measurement; the studies state this each
   time ("not an asymptotic claim";
   [hec-restart](../../../suite/docs/highgenus/evidence/hec-restart-20261207/README.md)).

The ± fold reads `≈ 1.60` (above rho's `1.50`) for the mirror reason: it folds
only by the constant `2` (§3.1), so the `q^2` linear-algebra term shows through
and the fitted slope sits between `3/2` and `2` at these sizes; the study
reports its total slope grows **more steeply** than the rho models and that the fold
is a constant-factor change
([hec-profile H4](../../../suite/docs/highgenus/evidence/hec-profile-20261208/README.md#h4---scaling)).

**Distance remaining to rho (measured, as the repository reports it).** On the
order-14 family the folded arm's counted `total` is `0.084` of the matched
automorphism rho model `rhopa` at `nb 52`, and `0.056` end-to-end
([hec-profile H3](../../../suite/docs/highgenus/evidence/hec-profile-20261208/README.md#h3---distance-to-the-matched-rho-models));
the ± fold is `1.513 × rhopa` in total (above the matched model) but below its
like-for-like `rhop`. These are ratios at one size on one toy family with a
special order-14 automorphism, reported as distance remaining, **not** as a
beat-rho claim or an exponent. `[pcc:unverified]`

### 6.1 A sub-1 distance-to-rho cell is an artifact of the planted subgroup order `N`, not the method (cross-lever)

A caution that applies to every distance-to-rho column in this programme, not
just this note's. **Derived-here:** the matched-rho cost is `√(πN/2)` in the
prime subgroup of order `N` that the instance plants (§2), so it scales as
`√N`. The index-calculus `total` (factor base `≈ q`, relations, and the sparse
linear algebra) depends on `q` and the genus, and is **essentially independent
of which prime subgroup of that fixed `#J` is targeted** — at fixed `q` it does
not move with `N`. Hence the ratio

> `total / rho_model ≈ IC(q) / (c · √N)`

rises and falls with `√N` at fixed `q`. On a toy instance whose planted prime
subgroup happens to be small, index calculus can read **below** the rho model
for a reason that has nothing to do with the method — it is an instance
artifact of a small `N`, not a measured sub-rho exponent.

**Evidence (cross-lever, `[pcc:unverified]`).** Two sibling levers show the
ratio tracking `N`, not the lever and not `q`:

* **Lever 7** (`hec-fq2-20261208`, checked against its README here): at a single
  `p = 197` (fixed `q = p² `), the `total`/`rhop`-model ratio is `79.70`, (mid),
  `0.873` for the three sub-instances with `N = 31, 41, 44` bits
  ([table](../../../suite/docs/highgenus/evidence/hec-fq2-20261208/README.md)) —
  a ~90× swing driven only by `N`, with the `N = 44`-bit (near-`q³`) cell the
  only one below 1.
* **Lever 5** (plane-quartic / Picard folded arm, study `pq-fold-20261209`;
  checked here against that study's own tree, which is reachable from `origin`
  through its checkpoint branch bundle under
  `refs/heads/checkpoints/cryptanalysis/claude__pq-diem-lines-20261208`
  — its latest snapshot carries `./branch.bundle`, restored and read here): the
  study's H2 table gives `total`/rho-model `4.66, 0.346, 0.492, 0.163, 11.5` at
  the Picard cells `p = 1009, 2011, 4021, 6007, 8011` (its table is ordered by
  `nb`, not `p`) — non-monotone in `p`, tracking the planted `N`, with three
  cells below 1.

**A second, path-dependent caveat: the negation-map class-walk factor.** The
`hec rho --rho-predict-only` model applies the negation-map class walk (the
`√2` from identifying `P` with `−P`) on some paths and not others, and the rho
JSON reports which through its `class_size` field — **not** through
`automorphism`, which reads `none` either way. Read here from the lever-7 raw
archive on `main` (`hec-fq2-20261208/fq2-runs.tar.gz`, merged in #2544): every
`rhop` JSON has `class_size = 2.0` and `expected_group_ops / √(πN/2) = 0.70711`
(= `1/√2` to five places), so the hyperelliptic `F_{p²}` path **does** apply
the class walk; lever 7's `79.70 … 0.873` ratios already include the `√2` and
need no adjustment. Lever 5's plane-quartic / Picard line path is the opposite,
and checked here the same way from its restored raw archive
(`pq-fold-20261209/raw/fold-measured-raw.tar.gz`): its `rhop` cells carry
`class_size = 1.0` and `expected_group_ops / √(πN/2) = 1.00000` (no class walk,
plain `√(πN/2)`), as that study's own README also states. So lever 5's own
ratios are about `√2 ≈ 1.41×` more favourable to the index calculus than its
PREREG's stated "negation map" design, and a corrected denominator would move
most of its sub-1 cells to or above `1` (that study's own estimate). The `√2`
is therefore **path-dependent, not a general defect**: both studies report
`automorphism = 'none'`, so that field does not distinguish them — only
`class_size` does, and anyone comparing to matched rho should read it out of the
rho JSON rather than assume. `[pcc:unverified]`

**Therefore:** any distance-to-rho cell below `1` is an instance artifact (of a
small `N`, and on some paths of a `class_size = 1` denominator); cells at
different `nb` (different `N`) are not comparable; and **no beats-rho claim
follows from any of them.** This note's own below-1 cells in §6 (the order-14
arm vs `rhopa`) are reported under exactly this caveat; their `rhopa` model is
the automorphism-matched one, distinct from the `√2`-only `rhop` discussed
here. `[pcc:unverified]`

---

## 7. Summary: derived exponents for `g = 3`

| method | exponent of `q` (total cost) | label | source |
|:--|:--|:--|:--|
| Pollard rho | `q^{3/2} = q^{1.5}` | derived-here (quoted constant) | [Pollard 1978], [Teske 1998] |
| plain degree-1 decomposition | `q^{2}` | derived-here | [Gaudry 2009] |
| single large prime | `q^{2−4/(2g+1)} = q^{10/7} ≈ q^{1.428}` | quoted | [Thériault 2003] |
| double large prime | `q^{2−2/g} = q^{4/3} ≈ q^{1.333}` | quoted (proven [Diem 2011]) | [Gaudry–Thériault–Thomé–Diem 2007] |
| plane quartic (line relations, `d=4`) | `q^{2−2/(d−2)} = q^{1}` | quoted | [Diem 2006] |
| cover + decomposition over `F_{q^6}` | `q^{8/3}` vs rho `q^{3}` (subfield `q'=q^2`) | quoted chain, derived exponent | [Joux–Vitse 2012], [Gaudry–Hess–Smart 2002] |

The figure [`oq-scaling.svg`](oq-scaling.svg) plots this repository's measured
points (from the tables above) against these reference exponents on one
log-log axis; the one-page PDF [`oq-cover-decomposition.pdf`](oq-cover-decomposition.pdf)
carries the figure, this summary table and the caveats. Both are regenerated by
[`make_figure.py`](make_figure.py), which embeds only the numbers read from the
cited READMEs (each with its source in a comment).

---

## 8. Sources

Quoted formulas and the cover chain, with the claim each supports:

- **[Pollard 1978]** J. M. Pollard, "Monte Carlo methods for index computation
  (mod p)", *Math. Comp.* 32 (1978) 918–924. — rho cost `√(πr/2)` (§2).
- **[Teske 1998]** E. Teske, "Speeding up Pollard's rho method…", ANTS-III,
  LNCS 1423 (1998). — additive-walk constant (§2).
- **[Duursma–Gaudry–Morain 1999]** "Speeding up the discrete log computation on
  curves with automorphisms", ASIACRYPT 1999, LNCS 1716. — `√m` automorphism
  factor (§2).
- **[Semaev 2004]** I. Semaev, "Summation polynomials and the discrete
  logarithm problem on elliptic curves", eprint 2004/031. — summation
  polynomials (§3).
- **[Nagao 2007]** K. Nagao, "Decomposed attack for the Jacobian of a
  hyperelliptic curve over an extension field", ANTS 2007 / eprint. — point
  decomposition (§3, §5.2).
- **[Gaudry 2009]** P. Gaudry, "Index calculus for abelian varieties of small
  dimension and the elliptic curve discrete logarithm problem", *J. Symbolic
  Comput.* 44 (2009) 1690–1702 (eprint 2004/073). — decomposition, `q^2` plain
  (§3.3).
- **[Thériault 2003]** N. Thériault, "Index calculus attack for hyperelliptic
  curves of small genus", ASIACRYPT 2003, LNCS 2894. — single large prime
  `q^{2−4/(2g+1)}` (§4.2). <https://www.iacr.org/archive/asiacrypt2003/02_Session02/19_056/28940307.pdf>
- **[Gaudry–Thériault–Thomé–Diem 2007]** P. Gaudry, N. Thériault, E. Thomé,
  C. Diem, "A double large prime variation for small genus hyperelliptic index
  calculus", *Math. Comp.* 76 (2007) 475–492 (eprint 2004/153). — double large
  prime `q^{2−2/g}`, genus-3 `q^{4/3}`; genus-3 surpasses rho at small sizes (§4.3).
  <https://eprint.iacr.org/2004/153.pdf>
- **[Diem 2006]** C. Diem, "An index calculus algorithm for plane curves of
  small degree", ANTS-VII 2006, LNCS 4076, 543–557 (eprint 2005/119). — plane
  curves `q^{2−2/(d−2)}`, plane quartic `Õ(q)` (§5.1).
  <https://eprint.iacr.org/2005/119>
- **[Diem 2011]** C. Diem, "On the discrete logarithm problem in class groups
  of curves", *Math. Comp.* 80 (2011) 443–475. — proof of `Õ(q^{2−2/g})` for
  every fixed `g ≥ 2` (§4.3).
- **[Gaudry–Hess–Smart 2002]** P. Gaudry, F. Hess, N. P. Smart, "Constructive
  and destructive facets of Weil descent on elliptic curves", *J. Cryptology*
  15 (2002) 19–46. — the GHS cover (§5.2).
- **[Joux–Vitse 2012]** A. Joux, V. Vitse, "Cover and decomposition index
  calculus on elliptic curves made practical. Application to a seemingly secure
  curve over `F_{p^6}`", EUROCRYPT 2012, LNCS 7237, 9–26 (eprint 2011/020). —
  the cover-and-decomposition chain and the `F_{p^6}` record (§5.2); the word
  "secure" here is the paper's own title, not a claim of this note. `[pcc:unverified]`
  <https://eprint.iacr.org/2011/020.pdf>
- **[Smith 2009]** B. Smith, "Isogenies and the discrete logarithm problem in
  Jacobians of genus 3 hyperelliptic curves", *J. Cryptology* 22 (2009) 505–529
  (arXiv:0806.2995). — isogeny transfer hyperelliptic g=3 → plane quartic (§5.1).

This repository's measured evidence (every number in §6 links to a row):

- [`suite/docs/highgenus/evidence/hec-profile-20261208/`](../../../suite/docs/highgenus/evidence/hec-profile-20261208/README.md)
  — order-14 fold + fast-places A/B, H4 slopes (PR #2435).
- [`suite/docs/highgenus/evidence/hec-restart-20261207/`](../../../suite/docs/highgenus/evidence/hec-restart-20261207/README.md)
  — comb (cheap restarts) A/B, H4 slopes (PR #2373).
- [`suite/docs/highgenus/evidence/hec-decomposition-20261204/`](../../../suite/docs/highgenus/evidence/hec-decomposition-20261204/README.md)
  — plain (Arm 1) vs double-large-prime (Arm 2) decomposition A/B, D4 scaling.

---

*This note is presentation and collation only. It establishes no speedup and no
exponent for this repository's engine; the measured record is the three studies
above. `[pcc:unverified]`*
