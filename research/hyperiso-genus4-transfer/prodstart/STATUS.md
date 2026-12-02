# STATUS — production F_q-native start: feasibility study and prototype

Curve 1: `y^2 = prod_{i=1..9}(x - a_i)`, `a = [-13,-9,-4,-1,2,5,11,14,20]` (10th branch point = inf),
over `F_19` (and `F_59` where cheap).  All work is in `hyperiso/prodstart/`; no existing project file
was modified.

---

## 0. Bottom line

1. **Q1 — phase recovery from the quartic relations with the known dictionary: NOT feasible.**
   The solution set is the expected `1024 = 4 * 256` level-4 coset (verified: all 1024 pass a
   326-instance certificate; 2000/2000 random phase vectors fail).  But the search space is
   `4^126 = 2^252 = 7.2e75`, so random search succeeds with probability `<= 2^-242`, and both
   coordinate descent and simulated annealing **stall at the random-state energy level**
   (213–216 of 326 violated instances, versus 0 for a solution), i.e. there is no usable gradient.
   Measured timings below.
2. **Q2 — random affine dictionary: rejected, and for a structural reason.**  The achievable
   dictionaries form a single `Sp_8(2)`-orbit (at most `4.74e10` distinct assignments) inside the `1.37e21` affine
   dictionaries (probability `3.5e-11`); measured, every random relabelling of the transported
   state violates ~70% of the relation instances, and the optimiser on a permuted magnitude
   assignment also stalls (best 148/226).  **Caveat:** the certificate cannot be used to *scan*
   dictionaries, because testing a dictionary requires a candidate state, which requires solving
   the (infeasible) phase system first.  This contradicts the last bullet of the "Feasibility risks" section of
   `PRODUCTION_START.md` ("the relation certificate rejects a wrong one immediately").
3. **Q3 — pair-product linearisation: fails, and the obstruction is precise.**  The relations are
   *bilinear* (products of two linear forms) in `Z_ab = Q_a Q_b`, not linear.  The only linear
   relations come from degenerate instances and give at most **3840** independent conditions on the
   65536 values `Z_ab` (nullity >= 61696, measured).  The known data fix only the diagonal
   `Z_aa^2 = theta_a^4`; each `Z_ab` is known only up to `mu_4`; and selecting the rank-1 point is
   the Plücker (quadratic) problem, i.e. exactly as hard as the original.
4. **Correction to the design document (important).**  For curve 1 the Thomae fourth powers are
   **not** `c * W_S`.  They are `c * s_c * W_S` with a **sign character**
   `s_c = (-1)^{<c,v>}`, `v = 2` (i.e. `s_c = -1` iff coordinate 1 of `alpha` is set), **60 of the 126
   negative**.  This was verified independently over C from the period matrix (theta series,
   `N = 6, 8, 10`) and over `F_19` (the transported state).  For other curves in the project the
   same character occurs with `v = 0` (`g4b`, all 126 signs +) or `v = 2` (`g4c`, `g4d`).  Since a
   level-2 structure change permutes `v` to `A^T v != 0`, **no level-2 structure of curve 1 has
   `theta_c^4 = c W_S` for all `c`** — the literal production-start problem of
   `PRODUCTION_START.md` has no solution for curve 1.
5. **Recommendation (Sec. 6).**  Do not build the production start on "solve the phases from the
   magnitudes + the relations".  Keep transport for experiments; for genuine F_q-nativeness the
   missing datum is the level-4 structure (a transcendental/analytic datum, not a Thomae
   magnitude), and the only known routes are the period matrix or a genus-4 moduli↔theta map
   (research-level), not a search.

---

## 1. What was built (setup and data)

`setup_data.py` (pure Python, uses `impl_fq/core`) builds, for `P in {19, 59}`:

* the 126 partitions `S` (4-subsets of the 9 finite branch points, 0-based labels as in
  `impl_m3/transport_pairs.json`) and the exact integers `W_S = V(S) V(S^c)`;
* the transported state `V16` over `F_{P^2}` exactly as `impl_fq/transport_start.py` does
  (prime-factorisation place, `rho_p` 4th roots, `zeta8` for `-1`), re-certified against the
  relation checker (`0/76` violations, 126 nonzero, 10 vanishing even — Mumford–Poor).

`fastrel.py` (plus the loaders in the scripts): state parametrisation `V16[al][be] = t[al][be] * i^{k[al][be]}`
(`t` = fixed 4th root of the known `theta^4`, `k in Z/4`), `Q = D2(V16) = sum_c i^{k_c} Q_c`
with precomputed `Q_c`, and a vectorised (numpy) evaluator of the C-R relation instances
("`S_chi(i,j) S_chi(k,l) = S_chi(i',j') S_chi(k',l')`", correct `{0,2}^4` character embedding).
Cross-checked against `impl_fq/core/riemann.py` (`fast == reference` on the truth and on random
states).

**Certificate cost:** ~40 ms per state on 326 instances (76 fixed+random from `riemann.py`, 250
extra random instances, seeds 11/12); 326 instances are far more than needed (a single wrong phase
is already caught by ~15% of instances).

Note on the phases: once the **exact** fourth powers are fixed, the unknown is one `mu_4` phase per
characteristic (126 of them).  The `mu_8` exponents in `transport_pairs.json` are an artefact of the
complex principal-branch 4th root; over `F_q` (`q = 3 mod 4`) every element of `F_q` is a 4th power
in `F_{q^2}`, so `F_{q^2}` always suffices for the roots themselves.

---

## 2. Q1 — phase recovery with the KNOWN dictionary and KNOWN fourth powers

Script: `q1_phases.py` (log `logs/q1_phases_p19.log`).  Data: exact `theta_c^4` of the transported
state (i.e. the phases are the only unknown).

### 2.1 The solution set

The relations are invariant under the group
`H = Z/4 (global mu_4) x (Z/2)^8 (row x column signs)`:
`V16[al][be] -> zeta * (-1)^{<al,b1> + <be,b2>} V16[al][be]`.

* all **1024** elements of the coset were enumerated and all pass the 326-instance certificate;
* 2000 random phase vectors: **2000/2000 violate**, mean 214.4 of 326 instances violated;
* hence the solution set contains (at least) one `H`-coset of 1024 elements, in agreement with the
  independent gauge analysis of `RESEARCH_NOTE.md` §28 ("the start's solution set is a torsor under
  the same structure group `2^10 x global`").  No other solution was found by any probe.

So the solution set is `V = zeta * D1 * V_true * D2` with `D1, D2` diagonal sign matrices — a
needle of 1024 points in a space of `4^126 = 2^252 = 7.2e75`.

### 2.2 Search / optimisation (measured)

| probe | result |
|---|---|
| random phase vectors (2000) | 0 solutions, mean 214/326 violations |
| single phase flipped | ~50/326 instances violated (15%) |
| k = 2, 4, 8, 16, 32, 64, 126 flips | 85, 135, 180, 207, 214, 213, 214 violations (saturates) |
| coordinate descent, 6 restarts x <= 12 sweeps (58 s) | best **213/326** = random level |
| simulated annealing, 3 x 4000 steps, T: 4 -> 0.02 (83 s) | best **214/326** = random level |

The energy landscape is flat: from a random state every single-coordinate move is (almost) never
accepted, and the descent immediately sticks at the random-state value.  There is no gradual path
to the solution set.  (Over a finite field there is also no notion of "near zero"; cf. §27.)

**No row-by-row decomposition.**  A natural hope is that some instances involve only one row
`bpr = const` of `V16`, which would split the problem into 16 independent `4^16` subproblems.
`row_relations.py` enumerates all 65536 instances whose four pairs lie in a single row: **all of
them are identities** (0 violations on the truth *and* 0 violations on random `Q`), i.e. they carry
no information.  So there is no triangular/row-decomposition either.

**Feasibility accounting.** `|Z/4|^126 = 2^252`; solution set `>= 2^10`; random-search success
probability `<= 2^-242`.  At 10^6 certificate evaluations per second an exhaustive search would take
`~2e62` years.  The system is 0-dimensional of degree >= 1024 in 126 variables with degree-4
equations whose supports are ~64 characteristics each — there is no triangular/backtracking
structure, and generic Groebner/resultant methods are hopeless at this size.

**Answer to Q1: no — the phase vector cannot be recovered by search/optimisation in practice.**
What is missing is *any* additional input that fixes the level-4 structure (the phases are the
level-4 datum; Thomae magnitudes fix only their fourth powers).

### 2.3 F_59

`q1_phases.py 59` (log `logs/q1_phases_p59.log`) reproduces the same picture over `F_59`:
1024-element coset certified (0 violations), 2000/2000 random phase vectors fail (mean 217.9/326),
a single flip is caught by 44–55/326 instances, coordinate descent stalls at 216/326 (36 s) and
annealing at 216/326 (47 s).  The prime only changes arithmetic speed (~23 ms per certificate vs
~39 ms at `P = 19`), not the combinatorics.

---

## 3. Q2 — a RANDOM AFFINE DICTIONARY

Script: `q2_dict.py` (log `logs/q2_dict_p19.log`).

**Structural facts.**  `|Sp_8(2)| = 47 377 612 800 = 4.74e10`, `|GL(8,2)| = 5.348e18`,
`|AGL(8,2)| = 1.369e21`.  A level-2 structure change `g` acts on theta constants by
`theta_c -> eps(c) theta_{g c}`, so the **fourth-power functions** transform by the permutation
`c -> g c`; the achievable fourth-power assignments are therefore exactly the `Sp_8(2)`-orbit of
the true one.  A random affine dictionary is in that orbit with probability `3.5e-11`.

**Measured.**
* random affine permutations of the characteristics applied to the transported state: 157–162 of
  226 instances violated (12/12 trials) — the dictionary is rejected by the certificate;
* random *symplectic* permutations of the characteristics also fail (157–162/226): a pure
  relabelling is missing the `eps(c)` sign factors of the level-2 action, so the relations pin the
  exact characteristic labelling, not just the symplectic class;
* optimiser on a randomly permuted magnitude assignment (the "wrong dictionary" phase problem):
  best 148/226 after 4 restarts — no solution.

**Answer to Q2: yes, the relations reject a random affine dictionary** (and even a random
symplectic one unless the `eps(c)` signs are included).  But see the caveat in Sec. 5.3: the
rejection is only observable once a candidate *state* exists, and producing one for a wrong
dictionary means solving the same infeasible phase problem.

---

## 4. Q3 — the pair-product idea

Scripts: `q3_pairproducts.py`, `linear_relations.py` (logs in `logs/`).

Setup: `Z[a][b] = Q[a] Q[b]`, `Q` the level-4 null point (`256 x 256`, 32896 symmetric entries).

1. **The relations are bilinear, not linear, in Z.**
   `S_chi(i,j) = sum_t chi(t) Z[i+t,j+t]` is a linear form in `Z`; the relation is a **product of two
   such forms**, hence quadratic in `Z`.  Measured: 0 of 2000 random instances have an expansion
   without cross terms; a generic instance has 256 terms, **0** of which are "aligned" (`Z^2`-type)
   — all 256 are cross products `Z_ab Z_cd` with `{a,b} != {c,d}`.
   A factor cancels only when `(i',j') = (i,j)`, i.e. `m = 2i = 2j`; the resulting linear family is
   `S(k,l) = S(2i-k, 2i-l)` for `k+l = -(i+j)` (verified on the true state, 889 sampled instances,
   0 violations).
2. **That linear subsystem is weak.**  Union-find over its 3840 edges on the 65536
   `S`-positions: at most **3840** independent linear conditions on the 65536 values `Z[a][b]`,
   nullity **>= 61696**.  The relations cannot pin `Z` linearly.
3. **The known data are weaker still.**  `theta_a^4 = Z_aa^2` fixes only the *diagonal of the
   symmetric square* (126 values, up to the global `c`), and at level 2 each `Z_ab = theta_a
   theta_b` is determined only up to a factor in `mu_4`.  The pair-product unknown space is
   `4^7875 = 2^15750`, *larger* than the `2^252` phase space it was meant to replace.
4. **What is missing is rank-1.**  The 1024 true solutions are exactly the rank-1 points
   (`Z = Q Q^T`, Plücker `Z_ab Z_cd = Z_ad Z_cb`) of the solution set of the quadratic system.
   Imposing Plücker is quadratic, i.e. as hard as the original problem; and any linearisation of a
   quadratic system in 32896 variables needs `N(N+1)/2 = 5.4e8` auxiliaries.

**Answer to Q3: no — the pair products cannot be solved linearly.**  Precise obstruction: the
relations are equations in `Sym^2(Z)`, not in `Z`; the known data sit in the diagonal of `Sym^2(Z)`;
and the information that selects the true point (rank-one-ness) is itself quadratic and equivalent
to the phase problem.

---

## 5. Corrections to `PRODUCTION_START.md`

### 5.1 The fourth powers are `c * s_c * W_S` with a sign **character**

Measured over C (theta series from `impl_m3/g4_data.json`, `N = 6, 8, 10`, `sign_check.py`,
`sign_check2.py`) and over `F_19` (`sign_character.py`):

| curve | negative signs / 126 | sign character `v` |
|---|---|---|
| g4 = curve 1 (`[-13..20]`) | 60 | 2 |
| g4c | 60 | 2 |
| g4d | 60 | 2 |
| g4b | **0** | 0 |

i.e. `theta_c^4 = C * (-1)^{<c,v>} * W_{S(c)}` with `v` a single 8-bit vector (for curve 1,
`s_c = -1` iff coordinate 1 (0-indexed bit 1) of `alpha` is set: 60 of the 126).  The sign is a genuine character, not an
arbitrary ±1 function (the quadratic-form test has 0 violations on 254976 triples; exactly one of
the 256 characters fits).  It is *curve-dependent* (`v = 0` for g4b).

Consequence: a level-2 structure change `A in Sp_8(2)` sends `v -> A^T v != 0`, so **no level-2
structure of curve 1 has all 126 signs positive**: the literal problem "`theta_c^4 = c W_S`"
stated in `PRODUCTION_START.md` is unsolvable for curve 1.  Since `Sp_8(2)` is transitive on
nonzero `v`, the character can be normalised to any *nonzero* `v` by choosing the structure — so it
is an 8-bit convention, not the bottleneck; but it must be part of the statement.

### 5.2 The dictionary space is the `Sp_8(2)`-orbit, not all affine maps

Achievable fourth-power assignments = `Sp_8(2)`-orbit (`4.74e10`) out of `1.37e21` affine
dictionaries.  Note that a dictionary change also moves the 10 vanishing characteristics, so the
support of the 126 unknowns is part of the dictionary datum.

### 5.3 "The relation certificate rejects a wrong dictionary immediately" is misleading

The certificate is a test on a *state*.  For a wrong dictionary the phase system has no solution, so
no candidate state can be produced without solving an infeasible system; testing random phase
vectors is uninformative (they fail for every dictionary).  The certificate is an excellent
**verifier** (~40 ms per state; a single wrong phase is caught by ~15% of instances) but it is not a
**dictionary filter**.

### 5.4 The phases do not look combinatorial either

Relative to the canonical 4th roots of the known fourth powers, the true phase matrix
`k[al][be] in Z/4` is not of any of the simple forms tested (`scratch/phase_structure.py`):
not `r[al] + c[be]` (66/126 mismatches), not a translation character `2(<al,A>+<be,B>) + z`, and
not `2<al,be>` times one (0 matches).  Caveat: phases are only defined up to the 1024-element
coset, so this is evidence, not proof, that no closed form exists.

---

## 6. Recommendation for the production start

1. **Do not pursue "solve the phases from Thomae magnitudes + quartic relations".**  It is a
   needle-in-a-haystack (`2^-242` random success), the landscape is flat (local search stuck at the
   random energy), and the only linear relaxation is 16x too weak (`nullity >= 61696` of 65536).
   This holds for both q = 19 and q = 59.
2. **Fix the design statement first**: replace `theta_c^4 = c W_S` by
   `theta_c^4 = c (-1)^{<c,v>} W_{S(c)}` (Sec. 5.1), and record that the dictionary is an
   `Sp_8(2)`-orbit (Sec. 5.2).  For curve 1 the literal formulation is unsolvable, so any future
   "phase search" experiment must at least use the correct sign character.
3. **Keep the transported start** (period matrix over C, exact place reduction to `F_{q^2}`) for the
   experiment programme: it is certified, cheap, and the only *currently working* construction.
   The production push should then target the genuinely F_q-native datum that is missing — the
   level-4 structure — not the magnitudes.
4. **Viable F_q-native routes** (in decreasing order of expected cost):
   * a genus-4 Thomae-with-signs formula in a canonically defined combinatorial structure.  The
     classical fully-signed formula determines the theta constants *including the phases* up to one
     global constant, so it would solve the start outright; the catch is that its structure is the
     period-matrix one (branch-point ordering), and no F_q-native version is known.  This is the R1
     route of `RESEARCH_NOTE.md` §28; the present study shows why the magnitude-only version cannot
     work (the sign character is only 8 bits; the 126 phases are the hard part).  For genus 2 explicit
     Rosenhain↔Igusa maps exist; genus 4 is research-level;
   * 8-torsion / Dartois Alg. 4: obtain the level-4 structure from torsion points.  This is the only
     known F_q-native mechanism, but it requires `J[8]` over an extension of degree `~2^k`
     (`RESEARCH_NOTE.md` §29(b): `#J(F_{19^k})` has 2-adic valuation 9,10,11,... for k = 1,2,4,...),
     so it is expensive; it also needs the theta coordinates of the torsion points, i.e. again a null
     point (the usual formulation uses it to *resolve* signs of an already-known null point);
   * a **hybrid** that is cheap and rigorous: keep transport for the start, and use the odd-ℓ step
     formulas (no square roots, no field growth, §29(b)) for the walk itself.  If the goal is the
     hitting-time experiment rather than a cryptographic deployment, this is the pragmatic choice.
5. **If a start must be produced natively, the honest statement is**: the obstruction is
   computational, not information-theoretic — the curve does determine its null point — but the
   Thomae *magnitudes* determine the level-2 point only up to a 1024-element coset, and the quartic
   relations cannot select the right element without a search over `2^252`.  Extra data (a period
   matrix, a classical structure convention, or level-4/torsion data) is unavoidable.

---

## 7. Files and reproduction

```
prodstart/
  setup_data.py         build W_S, transported V16 over F_{P^2}, certificate   (P = 19, 59)
  fastrel.py            vectorised C-R relation evaluator (numpy, F_{q^2} = F_q[i])
  q1_phases.py          Q1: solution set, landscape, coordinate descent, annealing
  q2_dict.py            Q2: random affine dictionaries, group sizes, optimiser
  q3_pairproducts.py    Q3: bilinearity, linear subsystem nullity, mu_4 ambiguity, obstruction
  linear_relations.py   the complete linear subsystem via union-find (measured nullity)
  row_relations.py      single-row instances are identities (no row-by-row decomposition)
  sign_check.py         independent C-side theta series -> sign character (curve 1)
  sign_check2.py        same for g4/g4b/g4c/g4d
  sign_character.py     F_q vs C sign character, identification of v
  data_p19.json, data_p59.json, truths_p19.pkl, truths_p59.pkl
  logs/                 recorded runs (P = 19 and 59)
  scratch/              abandoned probes (superseded, kept for the record)
```

Reproduce: `python3 setup_data.py 19 59` then `python3 q1_phases.py 19`, `python3 q2_dict.py 19`,
`python3 q3_pairproducts.py 19`, `python3 linear_relations.py 19`,
`python3 sign_check.py`, `python3 sign_check2.py g4b` (or g4/g4c/g4d), `python3 sign_character.py 19`.
(Sage is not needed; everything is exact arithmetic over `F_{q^2}` in pure Python/numpy.)

Timings (2.4 GHz laptop, single core): setup + certificate 2 s; 1024-coset verification ~40 s;
coordinate descent 58 s; annealing 83 s; Q2 26 s; Q3 3 s; C-side sign check 4 s per curve.
