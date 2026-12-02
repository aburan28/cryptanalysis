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

### 4. Aronhold–Weber bitangents — `port/curve.py` (25 of 28 validated)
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

## Not working yet

### A. Block "(6)" of `ComputeBitangents` (3 of 28 bitangents)
The three bitangents of indices 22–24 (0-based; Magma's 23,24,25) are wrong.
Everything tried fails the tangency oracle:
* the paper's eq. (2.4) alpha_67 family
  `u0/(1-k a_i1 a_i2) + u1/(1-k a_i0 a_i2) + u2/(1-k a_i0 a_i1)`,
  with all 6 permutations x 8 sign patterns (48 combinations);
* the Magma source's own "transposed theta structure" construction
  (`modsinv`, `D`, `modstra`, `Atra`, `lambdastra`, `Btra`, `kstra`, `u1tra..`)
  under 16 conventions (Solution row/column, M/Mb rows/columns) and 64 variants
  including transposed `modsinv` and column sums;
* the u-forms of the transposed-moduli model;
* the alpha_67 family with transposed moduli and with permuted/signed u's.
Bitangents 13–21 and 25–27 (blocks (3),(4),(5),(7)) are all tangent
(3/3 each), as are the 4 basic ones, the 3 moduli rows, the 3 u's and the 3
`y_i+y_j+u_k`.
A numerical fallback (Newton on the singular points of the dual curve) was
started but is slow (~5 min/run, with duplicates); not finished.

### B. Farkas labelling twist sigma (searched exhaustively: not the obstruction)
The genus-3 theta constants of the Prym are `theta3[c] = sqrt(theta4[c1] theta4[c2])`
(Farkas' lemma); the square-root branch is wrong, and the *labelling* is twisted.

* `port/sigma_group.py` enumerates the group generated by explicit
  parity-preserving symplectic generators by BFS: **orbit 40320 elements**
  (matrices as 6 row-bitmasks; characteristics are (a1,a2,a3,b1,b2,b3) with
  coordinate k = bit k).
* `port/sigma_pin.py` tests **all 40320 elements**: permute the Farkas values,
  check the 105 universal relations (vectorised), then the GF(2) sign system,
  then the downstream Milne gap s10/s9 of the 10x18 matrix N.
  Result: **only 24 elements pass the theta-relation/sign test**, and **none
  shows a rank-9 gap** (best s10/s9 = **2.85e-2**, expected ~1e-100).
* The best candidate (sigma = rows (24,16,40,5,7,4)) gives a *valid* theta
  structure (relation residual **5.18e-116**, trivial sign solution) yet Milne
  singular values that decay smoothly (1, 0.21, 0.15, ..., 5.8e-3, 8.1e-4).
* **Free-bitangent test**: for that sigma, treat the unknown block-(6)
  bitangent (index 22 in the paper's choice [9,22,3,19,16,8,11,0,4,10]) as a
  free normalised line in P^2 and minimise s10/s0 over it (Nelder-Mead,
  30 random starts, ~4 min): best **s10/s0 = 2.95e-3** — still no gap.
  So even a perfectly chosen missing bitangent does not produce rank 9.

**Conclusion: sigma is not the obstruction.** The Milne relation fails by O(1)
for every parity-preserving relabelling and every tested bitangent choice.

### C. Tritangent formula route (signs.m + azygetic.m) — implemented, comparison inconclusive

`port/azygetic.py` now has a working port of:
* `hyperbolic_splitting`, `Add1at2`, `map_orthogonal`, `map_azygetic`
  (with a search over the 8x8 free fourth rows; Magma's literal check —
  "all four rows of azy1*S - azy2 are equal" — is used);
* `special_fundamental_system`: validated — for random azygetic systems the
  returned S1, S2 consist of **6 even characteristics** each and both
  `{azy} u S1` and `{azy} u S2` are **azygetic**; S is symplectic.

`port/test_tritangent_formula.py` tests the Jacobi derivative formula itself:
for each of the 20 tritangent characteristics and each position k it builds the
fundamental system, computes the products T1, T2 over S1, S2 and compares
(s1*T1+s2*T2)/constant[k] with the FLINT derivative vector (in coordinates and
in the tritangent basis).  **Result: no proportionality** (relative spread
0.8-2.8), so my S1/S2 sets are not the ones Magma's formula uses (the azygetic
property alone does not pin them down), and `signs_in_derivative_formula`
(needs `decompose_symplectic`/`liftSLN`) is still unimplemented.

**However the tritangent normalisation is ruled out as the bug:** the rank(N)=9
condition is numerically **invariant** under arbitrary GL_4 changes of the
plane coordinates (the gap is *identical*, 1.393e-01, under 4 random
transformations M in GL_4(C), planes -> M*planes) and under diagonal
rescalings.  Since the derivative planes are the actual tritangent planes, any
normalisation difference cannot explain the failure.

### D. End-to-end ComputeCurve: blocked
`ComputeCurve` stops at `gammaiinv` (rank(N)=10 instead of 9).  Evidence:
* all **40320** elements of the parity-preserving symplectic group tested:
  24 give valid theta structures (relations at 1e-116), **none** gives rank 9
  (best s10/s9 = 2.85e-2);
* for the best sigma a **free block-(6) bitangent** (normalised line, 30 starts)
  still cannot reach rank 9 (best s10/s0 = 2.95e-3);
* 3000 random 10-subsets of the 25 validated bitangents: best s10/s9 = 2.9e-2;
* plane normalisation: see C (invariant).

Remaining suspects: (i) the bitangent **indexing/correspondence** with the
tritangent pairs (the paper's 10 indices [10,23,4,20,17,9,12,1,5,11] pair each
bitangent with one tritangent pair through Milne's theorem; one of them,
index 22, is from the broken block (6)); (ii) the equality of my Aronhold-Weber
list order with the paper's (the list is ordered by the formula, but the
characteristic labels alpha_i, alpha_ij are fixed only up to the Aronhold
system).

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
/Users/adamburan/.local/bin/sage run_reconstruct.sage --dps 120   # blocked (see C)
```

`data/g3_relation_coeffs.json` is produced by `relations.load_coeffs()` on
first use (it builds the calibration curve with Sage's RiemannSurface).

## Next steps (ordered, minimal)

1. **Derive the bitangent/tritangent correspondence instead of hardcoding it.**
   The paper (Section 2.1) indexes the 28 Aronhold-Weber bitangents by the odd
   theta characteristics alpha_i (i=1..7) and alpha_ij; Magma's
   [10,23,4,20,17,9,12,1,5,11] is the list of positions matching the ten
   tritangent pairs in the order of `tritangentsys`.  A robust port should
   compute the characteristic attached to each bitangent (from the Aronhold
   system used by `ComputeBitangents`) and pick the ten whose pairs are the
   tritangent pairs, rather than relying on Magma's ordering.  This is the most
   likely remaining obstruction, because rank(N) is invariant under all plane
   normalisations (verified) and no sigma in the full 40320-element group works.
2. **Block (6)**: still 25/28 (paper's alpha_67 formula and Magma's transposed
   construction both fail the tangency oracle).  Re-derive from Dolgachev
   Thm 6.1.9 (the paper notes typos) or fit the three lines numerically
   (Newton on the singular points of the dual curve).
3. `signs_in_derivative_formula` (needs `decompose_symplectic` + `liftSLN`):
   implement to close the formula comparison; not believed to be the blocker.
