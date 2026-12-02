# HPS genus-4 reconstruction: Magma -> Python/Sage port

Status of the port of Hanselman–Pieper–Schiavone, *Equations of genus 4 curves
from their theta constants* (arXiv:2402.03160), sources from
<https://github.com/JHanselman/reconstructing-g4>.

Everything lives under `/Volumes/SSD990/llm/tmp/opencode/hyperiso/hps/`.

```
hps/
  magma_src/     fetched Magma sources + sijsling_rosenhain.m (upstream)
  data/          Example-Modular.m, modular_Pi.txt (300-digit period matrix),
                 hps_paper.pdf/txt, g3_relation_coeffs.json (calibrated theta
                 relations), acb_theta docs
  vendor/        python-flint 0.9.0 (installed with --target, FLINT acb_theta)
  port/          the Python/Sage port (see below)
```

Python: `/Users/adamburan/.local/bin/sage` (Sage 10.10, Python 3.14).
FLINT's `acb_theta` (python-flint 0.9.0 in `hps/vendor`) replaces Magma's
`ThetaFlint` and the repo's `Cext/acb_theta_cli.c`.

## Validated

**End-to-end reconstruction: DONE** — `port/run_full_reconstruction.py` produces
the quadric (10 terms, rank 4) and cubic (20 terms) for the modular example;
Milne rank 9 with a 3.3e-118 gap and 20/20 tritangent planes tangent (see D).

### 1. Theta constants — `port/g4theta.py`
`theta_constants(tau, dps)` / `theta_jets(tau, z, ord)` in exactly Magma's
`TCharToIndex` indexing (all-zero characteristic at index 2^(2g)).
`port/test_theta_order.py` against a brute-force Riemann sum over Z^g at 40
digits: **g=1: 4.245e-43, g=2: 1.254e-41**. 256 theta constants of the
300-digit modular example at 300 digits in ~0.13 s.
`acb_theta` needs an exactly symmetric tau (we symmetrise; without it the output
is all-NaN for Sage period matrices, whose asymmetry is ~1e-45).

### 2. Rosenhain invariants — `port/rosenhain.py` (port of `rosenhain.m`)
Ported: `IsEvenVector`, `ComputeGamma`, `EtaFunction0`, `EtaFunction`,
`EtaValue`, `UFromEtaFunction`, `EtaInnerproduct`, `LogEpsilon`, `EpsilonKLM`,
`TakaseQuotient`, `FindDelta`, `RosenhainInvariantsFromThetaSquares`.

```
cd hps/port && sage test_rosenhain_hyp.sage
```
For `y^2=x^9-x+1` and `y^2=prod_{i=1..9}(x-i)+x^8`:
* `FindDelta` finds exactly **10** vanishing even theta constants;
* `ComputeGamma` gives a **symplectic** 8x8 matrix over GF(2);
* the model `y^2=x(x-1)prod(x-lambda_i)` is PGL_2-equivalent to the input:
  **max cross-ratio deviation 0.000e+00 over all 210 quadruples** (both curves).

**Transcription finding.** The literal reading of `EtaFunction0` in
`rosenhain.m` (`[N_i, M_i]` with `N=[id|0;0|triang]`, `M=[id|0;triang|0]`)
gives the same U but fails the Takase parity test (20/28 odd characteristics).
The normalisation that works and reproduces Sijsling's hard-coded genus-3 eta:

```
eta_{2i-1} = (e_i, P_{i-1}),  eta_{2i} = (e_i, P_i),  i=1..g
eta_{2g+1} = (0, P_g),        eta_{2g+2} = 0,         P_i = e_1+...+e_i
```

### 3. Tritangent planes from theta derivatives — `port/reconstruction.py`
Instead of `ComputeTritangents` (Jacobi derivative formula + `signs.m` +
`azygetic.m`), planes are computed as in `auxiliary.m:TritangentPlanes`:
`plane(chi) = (d/dz_0 theta_chi, ..., d/dz_3 theta_chi)(0,tau) * Pi1^{-1}`.
* FLINT jets match finite differences to 1e-86 (40 dps).
* With the 10 hard-coded pairs of odd characteristics from
  `reconstruction.m:ComputeTritangents`, the 10x10 matrix `Xnew` of
  upper-triangular parts has **rank 7, kernel dimension 3** — exactly what
  `ComputeCurve`'s `Nrows(vi)` = 3 requires. This confirms the derivative
  planes are the same objects as Magma's tritangent data.
* `sage test_quadric_modular.py` (all three basis quadrics of the kernel are
  smooth, rank 4).

### 4. Aronhold–Weber bitangents — `port/curve.py` (28/28 with the numerical alpha_67)
`moduli_from_theta`, `riemann_model_from_moduli`, `bitangents_from_moduli`.
Validated with `port/test_bitangents_g3.sage` on a genuine genus-3 curve
(`x^4+y^4+1-3x^2y^2+xy`, period matrix from Sage): the Riemann model quartic is
correct (restriction to t0=0 is a perfect square to 1e-31) and **25 of the 28
bitangents are tangent**; the 3 failures are exactly block "(6)".

### 5. Riemann quartic relations for genus-3 thetas — `port/relations.py`
For every 2-dim totally singular subspace (105 blocks) the products over the
three cosets satisfy `sum_j c_j P_j = 0` with universal `c_j = +-1`.
* The coefficients are **universal**: calibrated on one genus-3 curve they hold
  on a second, unrelated genus-3 curve (0/105 violations, worst residual 3e-30).
* The sign system has **rank 29** on the 36 even theta constants, i.e. the
  solution space is **7-dimensional = the Heisenberg group**; the moduli ratios
  of `ModuliFromTheta` are invariant under it.
* On genuine theta constants the system is consistent and the solution is
  x = 0 (validated).
* Caveat: the *carry* coefficients of `signs.m` only partially reproduce the
  calibrated coefficients (240/630 for floor division, 312/630 for truncation),
  so `signs.py`/the carry route is not usable as is.

## Resolved during the port (with numbers)

### A. Block "(6)" of ComputeBitangents (alpha_67 family) — resolved numerically
The paper's formula (eq. (2.4)) for the alpha_67 family
`u0/(1-k a_i1 a_i2) + u1/(1-k a_i0 a_i2) + u2/(1-k a_i0 a_i1)`
does not reproduce a tangent line under any of 48 permutation/sign variants,
and Magma's own transposed-theta-structure construction fails under all
conventions tried.

**Resolution**: the three missing bitangents were computed numerically by
solving the *perfect-square* system for the restricted binary quartic

    F|_l = (a s^2 + b s t + c t^2)^2  <=>  c4 = a^2, c3 = 2ab,
                                           c2 = b^2+2ac, c1 = 2bc, c0 = c^2

(five complex equations in the five unknowns a,b,c and the line l in P^2),
with scipy `least_squares` from 400 random starts (~3.5 min).  This found 26 of
the 28 bitangents, among them exactly the 3 missing ones (the alpha_67 family).
The correct alpha_67 line was identified by the Milne criterion: substituting
each candidate at index 22 of the ten bitangents drops the last Milne singular
value from 1.3e-2 to **3.8e-9** (float64) / **3.3e-118** (after refinement).
It was refined to residual 1e-140 in mpmath and is stored in
`data/alpha67_bitangent.json`.

### B. Correspondence bitangent <-> tritangent pair — DERIVED and MATCHES Magma
`port/correspondence.py` derives the correspondence from the paper's Aronhold
system (alpha_1..alpha_7, alpha_ij = sum alpha - alpha_i - alpha_j):

* for each of the 28 bitangents, take its paper label, compute the genus-3
  characteristic, lift it by Farkas' lemma to the genus-4 pair
  ((0,da;0,db),(0,da;1,db)) and match with the ten tritangent pairs of
  `reconstruction.m`;
* result: the ten list indices are **exactly** [9, 22, 3, 19, 16, 8, 11, 0, 4, 10]
  — Magma's hardcoded list.  Also verified: all 28 characteristics are odd and
  distinct.

So the correspondence was never the problem, and the sigma search of the
previous round was unnecessary: the raw Farkas theta constants (identity sigma,
principal square-root branches) are correct.

### C. ComputeCurve porting bug found and fixed
In `curve.py:compute_curve` the matrix `N` was built with

    for row in fsq_mat:
        N.append([vi[k][i] * row[j] ...])          # i was a leftover loop variable (=3)!

so every row used `vi[k][3]` instead of `vi[k][i]`.  This made `N` have rank 4-6
instead of 9 and was the actual cause of the `gammaiinv` failures (all the
rank-9 discussions of the earlier rounds were about a *correct* expected rank
that this bug prevented).  Fixed to `for i, row in enumerate(fsq_mat)`.
Also, `left_kernel` now row-normalises before the RREF (badly scaled matrices
gave a wrong numerical rank), and the relative tolerance is 1e-40.

### D. End-to-end reconstruction: **WORKS**
`port/run_full_reconstruction.py` (sage --python) reproduces:

    Milne singular values (normalised):
      1.00e+00 2.36e-01 1.90e-01 1.21e-01 1.02e-01 6.15e-02 3.05e-02
      2.62e-02 2.44e-02 3.30e-118
    quadric: 10 terms, rank 4, det (-4.80782e+13 + 3.4282e+13j)
    cubic: 20 terms
    tritangent planes that are tangent to the curve: 20 / 20

i.e. rank(N) = 9 with a **3.3e-118** gap, a smooth quadric, a cubic, and all
twenty input tritangent planes are *genuinely* tritangent to the reconstructed
curve (the restriction of the cubic to the conic Q cap H is a perfect square of
a binary cubic to 1e-15).

## Two smaller port issues found and fixed

* `gf2.solve` used to pivot on the augmented column of an underdetermined
  system (returned None); rewritten with pivoting restricted to the
  coefficient columns.
* `numeric.svd/kernel`: mpmath returns thin SVDs (`U` m x k, `V` k x n); the
  kernel is now computed by high-precision RREF (`numeric.rref_hp`) instead,
  which is exact-rank based and works for m < n.

## Exact commands

```bash
cd /Volumes/SSD990/llm/tmp/opencode/hyperiso/hps/port

/Users/adamburan/.local/bin/sage test_theta_order.py          # theta indexing
/Users/adamburan/.local/bin/sage test_rosenhain_hyp.sage      # Rosenhain (0.0e+00)
/Users/adamburan/.local/bin/sage test_thetas_modular.py       # 300-digit thetas
/Users/adamburan/.local/bin/sage test_quadric_modular.py      # tritangents, Xnew rank 7
/Users/adamburan/.local/bin/sage test_bitangents_g3.sage      # 25/28 tangent
/Users/adamburan/.local/bin/sage test_g3_signs.sage          # relations on genuine data
/Users/adamburan/.local/bin/sage --python test_tritangent_formula.py  # azygetic formula test
/Users/adamburan/.local/bin/sage --python run_full_reconstruction.py  # END-TO-END (works)
/Users/adamburan/.local/bin/sage --python correspondence.py              # bitangent/tritangent pairing
```

`data/g3_relation_coeffs.json` is produced by `relations.load_coeffs()` on
first use (it builds the calibration curve with Sage's RiemannSurface).

## Next steps (ordered, minimal)

1. **Closed formula for the alpha_67 family** (block (6) of ComputeBitangents):
   the three lines are currently obtained numerically
   (`port/bitangents_numeric.py`, stored in `data/alpha67_bitangent.json`).
   Re-derive from Dolgachev Thm 6.1.9 (the paper notes typos) or fit the
   closed form to the numerical line
   (-0.05157250714 - 0.03677865445j, -1.11494755552 - 0.02769509538j) in the
   chart (a,b,1), e.g. by matching it to the 48 permutation/sign variants of
   the paper's formula composed with the transposed model.
2. **Rational reconstruction** (as in `RationalReconstructCurveG4`): compute the
   five tritangent planes from the big period matrix, build the coordinate
   change M, rescale the equations, and recognise the coefficients over Q with
   `BestApproximation`.  Then compare `#C(F_p)` with the Hecke eigenvalues of
   778.2.a.a (`tests/run_example_modular.m` logic).  This is now the only
   missing step for the paper's headline example.
3. Re-run the whole pipeline at 300 digits (currently 120) for a final
   precision check of the coefficients.
