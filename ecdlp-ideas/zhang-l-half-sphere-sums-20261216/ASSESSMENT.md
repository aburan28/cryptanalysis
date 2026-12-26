# Can the lab repositories host a GPU implementation of Zhang's L[1/2] sphere-sum ECDLP algorithm?

Assessment, 2026-12-16. Claude Code, branch `feat/upbeat-dirac-429syq`, PR #2962.
Assessment only: no code beyond `cost_table.py` (documentation arithmetic), no
experiment, nothing claimed as a result. Every statement about the paper is a
reading of a primarily AI-generated, unreviewed preprint; every statement about
the repositories is from the checkouts at the commits named at the end.
`[pcc:unverified]` throughout.

Subject: Kaiyi Zhang, *Elliptic Curve Discrete Logarithms in L[1/2] Time*,
research preprint, 16 December 2026, Version 1, 31 pages plus appendix,
<https://github.com/kzoacn/math/tree/main/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026>
(`paper.pdf`, 421,050 bytes; text extracted locally with `pdftotext`).

## 1. Verdict in one paragraph

The paper is not an index-calculus method and shares no stage with anything the
lab has built. It is a deterministic worst-case algorithm that turns the search
for `i` with `[i]P = Q` into weighted sums over spheres of digit vectors, with
weights from Stange's elliptic nets, and evaluates those sums through a
degeneration to a nodal curve, theta-type expansions and lattice Gaussian sums.
Its own bound is `T <= D* (Y^10 + Y^6 n^{d/2})` with `log2 Y ~ X_n / sqrt(12)`,
`X_n = sqrt(n log2 n)`, `n = 3 + ceil(log2 q)`, and `D* = 2^{O(sqrt n)}` with
no stated constant. With `D* = 1` the bound first drops below Pollard rho at
**488-bit** fields; at 256 bits it is `2^168` against rho's `2^128`; at a
32-bit toy it is `2^60` against `2^16`. The repositories have excellent GPU
infrastructure for exactly the workload this algorithm does **not** have
(fixed-width group operations in independent walks) and nothing for the ones it
does have (truncated series over lifted rings, theta expansions, interpolation,
high-precision complex lattice Gaussian sums). A GPU implementation is
feasible as an engineering project but cannot produce an ECDLP improvement at
any size the lab measures, and a faithful implementation would need six new
subsystems before the first GPU kernel. The recommended route is a small,
CPU-only Rust falsification test of the paper's core identity (Sections 3 and
4) by brute-force sphere sums at 16 to 24 bits, with GPU work deferred until
that test passes and the hidden `D*` constant has been measured. [pcc:unverified]

## 2. What the paper claims, and what it does not

Facts from the text (page and section references are to the PDF).

- **Claim.** Theorem 1.2: a fixed deterministic single-tape machine solves
  ECDLP on every nonsingular long Weierstrass curve over every explicitly
  presented `F_q` (all characteristics, 2 and 3 included) in worst-case bit
  time `L_q[1/2, sqrt12] = exp((sqrt12 + o(1)) sqrt(ln q ln ln q))`. Output is
  the least `i >= 0` with `[i]P = Q` or an absence word; a second format also
  returns `ord(P)`. No order, factorisation or membership promise is given. [pcc:unverified]
- **Companion result.** Theorem 1.1: a *different* algorithm, machine-checked
  in Lean 4 (release `ec-dlog-lean-v1`), runs in `L_q[1/2, c]` for some
  unspecified `c > 0`. The crypto repository already replayed that export
  (`crypto/docs/zhang-proof-replay.md`: con-leche accepted 78,383
  declarations). That note is about the existence theorem; it does not touch
  the `sqrt12` algorithm assessed here.
- **No heuristic.** Section 1.3 states that Theorem 1.2 needs no first-fall-
  degree or similar assumption. The bound is a worst-case upper bound by
  operation counting.
- **Provenance.** Section 10.5, "Provenance": "The manuscript is primarily
  AI-generated. As of this version, no part of the work has been both checked
  and understood by a human." Section 1: "Neither time bound predicts a
  practical crossover."
- **No implementation, no measurements, no GPU.** The repository's README says
  the seven groups of finite checks "do not constitute a working implementation
  of the full algorithm". The paper contains no bit sizes, timings or code for
  the algorithm, and no mention of GPUs or parallelism; the cost model is a
  single tape head.
- **Verification scope.** "The explicit constant for this algorithm has no
  end-to-end formal verification" (Section 10.5). Two Lean supplements take
  confinement and stage-cost bounds as hypotheses.

## 3. The algorithm as a pipeline

Read as stages, each with the primitive it needs. This is the map used in
Section 5 to score the repositories.

| # | Stage (paper section) | What it computes | Primitives needed |
|---|---|---|---|
| S0 | Preprocessing (4.1, 4.2, 10.1) | `#E(k)`, primary decomposition of the group, removal of 2- and 3-primary parts, small-order scan up to `8aB`, parameter choice `a, d, g, B, Y` from (4.1) | point counting (polynomial time: SEA/Schoof), integer factoring of a `< 2n`-bit `M`, scalar multiplication |
| S1 | Weights (3) | elliptic-net value `W_v` on the lattice generated by `P, Q`, and its regularised quotient `X_v` nonzero exactly where `[x]P = Q` (Prop. 3.2); telescoping without dividing at zeros (3.3) | Stange net recurrences over `k` and over a lifted ring `R`; division polynomials; rational weights with denominators bounded by `D*` (Lemma 6.1) |
| S2 | Sphere search (4) | digit vectors `x in Z^{k0}`, radix `B`, `i = C + sum B^j x_j`, sums over spheres `||x||^2 = J <= J* = a(B-1)^2/4`; isolation Lemma 4.1 (balanced expansion is the unique shortest); digit-by-digit recovery, `a(2 floor(sqrt J*) + 1)` extra queries | search driver only; each query is one weighted sum |
| S3 | Common degeneration (5) | all points moved to a nodal curve over one family; integral Tate formulas (5.2); the net and its regular quotient on every branch (5.3); three indices and one signed difference (5.4) | truncated power series over `k` and over `R` to degree `K <= D* Y^2`; five implicit series solved coefficient by coefficient (10.1) |
| S4 | Theta-type expansion and cone splitting (6) | identity on simultaneous residue classes (Lemma 6.1, Weil representation of a finite quadratic module); signed cones split by slope (6.2); one common ball (6.3) | modular-form coefficient tables up to `H_h = floor(h N0^2/12)`, exact rationals |
| S5 | Interpolation before division (7) | truncated unit powers `U, U'`; `N <= D* Y^2` interpolation nodes; recover low coefficients in `k` after evaluating at every node | series multiplication, inversion, Horner composition `O(K^2)` to `O(K^3)` coefficient operations per group; interpolation over `R` |
| S6 | Scalar to Gaussian sums (8, 9, A) | integer reconstruction (8.1), damped congruences (8.2), joint evaluation of up to `d` affine intervals (Thm 9.1), dyadic scales, half-integer frequencies, and the lattice Gaussian sum `sum_{z in Z^s} exp(-pi ||z - a||_A^2) e(Q(z))` to absolute error `2^{-P}` in time `2^{O(s)} (N + P)^{O(1)}` (Thm A.1) | high-precision real and complex arithmetic (hundreds to thousands of bits), rational positive-definite forms, a recursive `2^{O(s)}` dimension-reduction with `s = O(d)` |
| S7 | Schedule (10) | `D* Y^2` node calls, `D* Y^8` outer record operations, `D* Y^4` frequency tuples per node, each handled in `D* n^{d/2}` steps | the two cost rows of the table in Section 1.1 |

The two dominant terms are `Y^10` (outer array-access operations) and
`Y^6 n^{d/2}` (local node evaluations). Space is `D* Y^2` bits. For the
Turing-machine bound the author adds the rows because one head cannot do both;
on a parallel machine they would overlap, which does not change the exponent.

## 4. Concrete cost against matched rho

Computed by `cost_table.py` in this directory from (4.1) and (10.5) with
`D* = 1` and the `o(1)` terms dropped, so every entry below is a **lower**
bound on what the paper's own analysis allows. Rho is `sqrt(pi N / 4)` group
operations with `N ~ q`, i.e. about `2^{bits/2 - 0.17}`.

| field bits | `n` | `d` | `log2 Y` | `log2 T` from (4.1)+(10.5), `D*=1` | `sqrt12 X_n` (asymptotic form) | `log2` space (bits) | `log2` rho ops |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 19 | 6 | 4.1 | 41.0 | 31.1 | 8.2 | 7.8 |
| 24 | 27 | 8 | 6.0 | 60.3 | 39.3 | 12.0 | 11.8 |
| 32 | 35 | 8 | 6.0 | 60.3 | 46.4 | 12.0 | 15.8 |
| 48 | 51 | 10 | 8.0 | 80.2 | 58.9 | 16.0 | 23.8 |
| 64 | 67 | 10 | 8.0 | 80.4 | 69.8 | 16.0 | 31.8 |
| 128 | 131 | 14 | 12.0 | 121.7 | 105.2 | 24.0 | 63.8 |
| 256 | 259 | 18 | 16.0 | 168.2 | 157.8 | 32.0 | 127.8 |
| 384 | 387 | 22 | 20.0 | 214.6 | 199.8 | 40.0 | 191.8 |
| 512 | 515 | 24 | 24.0 | 252.1 | 235.9 | 48.0 | 255.8 |
| 1024 | 1027 | 33 | 32.0 | 357.1 | 351.1 | 64.0 | 511.8 |

- **Crossover.** The integer-parameter bound with `D* = 1` first falls below
  rho at **488 bits**; the smoothed asymptotic form at **423 bits**. No lab
  target (Certicom 131-bit challenges, ECC2K-130, the 19- to 83-bit
  index-calculus ratchet, P-256) is near either.
- **The hidden factor.** `D*` collects at least the following multiplicative
  factors, each `2^{O(sqrt n)}`: the small-order scan and all centres and
  squared lengths, branch choices and slope partitions (Lemma 10.1 proof), the
  weight-table denominators (Lemma 6.1), the per-node record copy (Lemma 10.2)
  and the `2^{O(s)}` of Theorem A.1 with `s = O(d) = O(sqrt(n / log n))`. At
  256 bits `sqrt n = 16`, so a combined constant of 5 in the exponent is
  already `2^80`. Nothing in the paper bounds it, and the author says the
  bound "gives no lower bound for other implementations".
- **What this means for a toy demonstration.** At 16 bits the paper's own
  bound is `2^41` elementary operations before `D*`, against `2^8` for rho. A
  GPU that sustains `10^10` such operations per second needs about four
  minutes at `D* = 1`; at 24 bits (`2^60`) it needs decades. Any end-to-end
  demonstration is therefore confined to roughly 16 to 20 bits even on a
  GPU, and only if `D*` is small, which is unknown.
- **Space is not the obstacle.** `D* Y^2` bits is `2^32` bits at 256 bits.
  The algorithm is time-bound, not memory-bound.

## 5. What the repositories already have, stage by stage

Surveyed: `cryptanalysis` at `b9ba6fe26`, `crypto` at `b1f74febd1`,
`workspace` at `354a056b` (all `main` merged into the task branch). Paths are
repository-relative.

### 5.1 Directly reusable

| Stage | Repository asset | Fit |
|---|---|---|
| S0 point counting | `crypto/ecdb/src/import/schoof.rs` (Schoof import for the curve database); `ecdb` MCP server for known curves | usable for toy and catalogued curves; a general SEA for 256-bit prime fields is not in the Rust trees |
| S0 scalar multiplication, `F_p` arithmetic | `cryptanalysis/suite/src/highgenus/fp.rs` (`F_q`, `q < 2^256`, prime, binary, odd extension `F_{p^k}`), `src/wide_int.c`/`ca_wide.h` (4x64 Montgomery), `crypto/src/ecc/{mont_vt,mont_ifma,p256_field,secp256k1_field,p521_field,f25519}.rs`, `crypto/src/cryptanalysis/prime_fast.rs` (`Fp64`) | complete for every field the toy and mid-range stages need |
| S0 characteristic 2 and 3 | `cryptanalysis/suite/src/binary_ecc/f2m.rs`, `gf3m.rs`; `crypto/src/binary_ecc/`, `wide_gf2m.rs` | present; the paper's long Weierstrass form in char 2 and 3 needs the general addition law, which the binary-curve code has |
| S1 elliptic nets (toy) | `cryptanalysis/suite/src/cryptanalysis/eds_net.rs` (534 lines: canonical rank-2 net over `F_p` from the `x(aP+bQ)` recurrences, validated against the net recurrence), `eds_residue.rs` (1,769 lines: EDS `W(n)`, rank of apparition, Legendre character, `recover_dl_from_net_zeros`), `eds_tate.rs` (Miller / self-Tate pairing); identical modules in `crypto/src/cryptanalysis/eds_*.rs` | the mathematics of Prop. 3.2's support set is already exercised, but only for `u64` primes `p < 2^32`, with the gauge `W(1,0)=W(0,1)=W(1,1)=1`, without Stange's seed formulas, and without the regularised quotient `X_v` or the lifted ring |
| S1 division polynomials | `eds_residue.rs`, `curve_traits/torsion.rs` (crypto), `koblitz_isogeny_cost.rs` | present at toy scale |
| S3 power series over `p`-adic / lifted rings | `cryptanalysis/suite/src/cryptanalysis/mazur_tate_sigma.rs` (`p`-adic Mazur-Tate sigma function), `canonical_lift.rs`, `coleman_integration.rs`; `crypto/src/cryptanalysis/isogeny_eval/poly.rs` | truncated-series arithmetic exists in isolated modules; none is a general series ring over `k` or `R` with Horner composition and inversion at degree `K ~ Y^2` |
| S5 interpolation, exact rationals | `num-rational`, `num-bigint` in `suite/Cargo.toml`; F4 engines (`f4_fp.rs`, `groebner_f4.rs`) have polynomial arithmetic over small `F_p` | sufficient for a CPU toy; no fast (NTT) multiplication for `F_p` or `R` |
| S6 lattice tooling | `crypto/src/cryptanalysis/lattice.rs` (LLL on `BigInt` basis), `fplll` behind a feature in the suite; `highgenus/cm_jacobi.rs` (LLL search in `Z[zeta]`) | reduction only; nothing evaluates a Gaussian sum |

### 5.2 Missing entirely

Repository-wide greps for "theta function", "Gaussian sum", "lattice sum",
"Tate normal form", "nodal curve", "sphere", "digit vector", "Kaiyi Zhang"
found no algorithmic code for any of these in any of the three repositories.
The hits are unrelated: EFD theta-coordinate formulas in
`crypto/src/prime_ecc/efd/catalogue.json`, a discrete 2-D Gaussian-sum Lean
audit of Hildebrand's mixing argument (`crypto/research/support_gaussian_audit_20261114/`),
kissing-number work under "sphere" (`workspace/research_notes/kissing-search-20261125/`),
Xedni cubic pencils under "nodal" (`cryptanalysis/crates/xedni-phase2/src/nodal_bezout.rs`),
and base-`p` digit vectors of `F_{p^k}` elements in `coordinate_search.rs`.

Missing primitives, in the order an implementation would need them:

1. **Stange's general elliptic net** with explicit seeds and the regularised
   quotient `X_v = W_v^2 x(R_v)` continued through zeros (Prop. 3.2,
   Lemma 3.1), over `k` of any characteristic and over the lifted ring `R`.
2. **Truncated-series ring** over `k` and `R` to degree `K <= D* Y^2`:
   addition, multiplication, inversion of unit series, signed integer powers,
   Horner composition, implicit-series solving by constant-Jacobian correction
   (Section 10.1). The present `O(K^2)` convolution is what the paper assumes;
   an NTT would be an improvement over the paper, not a requirement. [pcc:unverified]
3. **Nodal degeneration and integral Tate formulas** (Section 5): the family,
   the five implicit series, the net on every branch.
4. **Weight tables from the Weil representation** of a finite quadratic module
   (Lemma 6.1) and the slope cone splitting (6.2, 6.3).
5. **Interpolation over `R`** at `N <= D* Y^2` nodes and integer
   reconstruction with damped congruences (Sections 7, 8).
6. **Lattice Gaussian sums** (Theorem A.1): arbitrary-precision real and
   complex arithmetic (the only multiprecision crate in any lockfile is
   `num-bigint`; there is no `rug`, `mpfr`, `arb`, `astro-float` or `dashu`
   in `cryptanalysis/suite/Cargo.lock`, `cryptanalysis/bindings/rust/Cargo.lock`
   or `crypto/Cargo.lock`), completing the square, the `2^{O(s)}` recursion
   on linear phases and half translates (A.1 onward).

### 5.3 GPU infrastructure, and why it does not transfer

What exists is substantial and well documented:

- `cryptanalysis/cuda/{ca_device.cuh,rho_kernel.cu,gpu_cuda.c}`: 64-bit
  Montgomery Pollard rho, eight walks per thread sharing one inversion, valid
  as both CUDA C++ and C11 so `src/gpu_emulate.c` runs the identical code;
  `bindings/rust/cryptanalysis-cuda` drives it through `cudarc` 0.19 (PTX
  embed or NVRTC). `docs/GPU.md` records that this kernel has been compiled
  to cubin and emulator-checked but never executed on a device in the CMake
  build.
- `cryptanalysis/ecc2k130/`: the most mature GPU code, GF(2^131) Koblitz rho
  on CUDA and Metal with packed normal-basis Frobenius networks, Modal/Runpod
  fan-out, roofline scoring in `gpueff/`.
- `cryptanalysis/gpu/certicom/`: ECC2-131 and ECCp-131 rho, BSGS and
  index-calculus query workers on CUDA and Metal, 5x32-bit limbs, declared a
  correctness reference with no speedup claimed.
- `cryptanalysis/suite/cuda/`: F_2 Macaulay/F4 elimination kernels (measured
  on an RTX 5090: a 168,363 x 188,203 degree-6 matrix from 426 s on a Xeon to
  5.7 s) and an uncompiled PS-5 point-decomposition kernel. [pcc:unverified]
- `crypto/gpu/`: secp256k1 256-bit rho and BSGS (`gpu/ecc`), P-256/P-384
  Solinas and PTX arithmetic with rho (`gpu/nist`, measured on an RTX PRO
  6000 Blackwell via Modal), ECC2K-95 Koblitz (`gpu/ecc2k`), the Semaev
  root-finding decomposition oracle (`gpu/rootfind`, emulator-validated, never
  run on a device per `RESEARCH_GPU_ROOTFIND_DECOMPOSITION.md`), explicit
  relation search (`gpu/explicit-relations`, validated on Runpod), batched F_p
  row reduction (`gpu/macaulay`), FES (`gpu/fes`), Vélu (`gpu/large_isogeny`),
  SpMV workers (`gpu/spmv`).
- Operations: `workspace/.agents/skills/{runpod*,flash,isolab-eks,profile,optlevel}`;
  `crypto/src/cryptanalysis/ecbench/gpu.rs` as a bounded GPU stage runner.
- No multi-GPU in process, no MPI, no NCCL anywhere; fleets are one process
  per GPU.

Every one of these kernels is the same shape: a fixed-width field element
(64 to 521 bits), a group operation, tens of thousands of independent
threads, communication only at distinguished points or at row-reduction
barriers. Zhang's algorithm has none of that shape in its dominant stages.
The `Y^10` term is sequential record traffic in the single-tape model, which
on a parallel machine becomes dense series arithmetic to degree `~Y^2` and
interpolation over `~Y^2` nodes (a GPU FFT/NTT workload, absent here). The
`Y^6 n^{d/2}` term is `~Y^2` independent nodes times `~Y^4` frequency tuples,
each a `2^{O(s)}` recursive Gaussian sum in `s ~ d` dimensions at precision
`P` bits. That part is embarrassingly parallel across nodes and tuples, so a
GPU fits in principle, but each work item is a branchy, recursive,
multiprecision complex computation: the opposite of the register-resident
Montgomery loops the lab's kernels are built from. Nothing in `ca_device.cuh`,
`arithmetic.h` or `fp256.cuh` is reusable beyond the field-element layer that
S0 and S1 need.

### 5.4 Accounting and gates

- **Counted unit.** ecbench charges every method through `CountedGroup`
  group additions (crypto `docs/ecbench/README.md` §7, `methods.rs`). Zhang's
  algorithm performs almost no group additions after S0; its cost is series,
  rational and complex arithmetic. Under the current unit it would appear
  nearly free, with everything in `_uncharged`, which the record rules then
  treat as a lower bound. A faithful comparison needs the `bitop/v1` unit
  (`docs/units/BITOPS.md`) or a new per-stage pricing, agreed before any run
  (AGENTS.md §5a band 0, 0.1 and 1 GAE per unpriced operation). [pcc:unverified]
- **Success criterion.** The owner's criterion is iterative improvement over
  the index-calculus baseline (T0) or below matched rho at a stated size
  (T1, `crypto/docs/ic/SUCCESS_CRITERIA.md`). This algorithm cannot reach
  either: it is not index calculus, so T0 does not apply, and Section 4
  places it above rho by a factor of at least `2^40` at 256 bits and
  `2^44` at 32 bits. [pcc:unverified]
- **Validation gate, benchmark records, resume checkpoints.** All apply to a
  run but not to this assessment. The checkout notes standing blockers:
  checkpoint S3 upload has been failing (`docs/ACTIVE.md`, "Blocked /
  questions": no token, `AllAccessDisabled`), which would stop any run
  launcher until restored.

## 6. Prior art inside the lab, and what is new in the paper

- `crypto/docs/zhang-proof-replay.md` (commits `fc74dba754`, `f0ca4b9054`):
  replay of the Lean export for Theorem 1.1; explicitly states that the
  release gives no finite resource bound and no P-256 measurement, and that
  the `sqrt12` paper's supplements assume stage costs and tape confinement.
  Consistent with this assessment.
- `workspace/docs/notes/prime-ecdlp-obstructions-20261128/B4-elliptic-nets.md`:
  verdict `FAIL_SCREEN` for elliptic nets and EDS as a **relation supply**
  (Somos sieve, short annihilators, net-zero collisions below birthday); cites
  `crypto-autoresearcher:knowledge/leads/ecdlp/exotic/LEAD-EXO-elliptic-net-eds.yaml`
  (`source:f0f0be76…`). Zhang's use is different in kind: the net is a
  *weight* whose support is the solution set, summed over an exponentially
  large sphere without enumerating terms. B4's obstruction (nets give no
  sub-birthday relation advantage) does not speak to that construction, and
  that construction does not rescue B4's leads.
- `workspace/docs/notes/subexp-algo-20261121/{E_STAR_EDS.md,E_STAR_EDS_RESULTS.md,NET_REPRESENTATION_PROTOCOL.md}`:
  EDS representation experiments for a subexponential-algorithm search; not
  read in detail here.
- `cryptanalysis/research/cm_joint_s4_20261123/EDS_SMOOTH_SCALAR_GATE.md`:
  Lauter-Stange EDS-residue reduction, point-dependent one-bit problem; notes
  the theorem does not provide the evaluator.

The paper's genuinely new ingredients relative to the lab's corpus are the
sphere-sum isolation (Lemma 4.1), the regularised quotient supported exactly
on solutions (Prop. 3.2), the common nodal degeneration with integral Tate
formulas, and the `2^{O(s)}` lattice Gaussian sum (Theorem A.1). None has
been tried here.

## 7. Feasibility and recommendation

### 7.1 As an ECDLP advance

Not feasible at any lab size. With the paper's own bound and the most
favourable `D* = 1`, the algorithm is `2^44` times rho at 32 bits and `2^40`
times rho at 256 bits, and first wins at 488 bits. A GPU changes the constant
by at most `10^4` to `10^5`, which is `2^13` to `2^17`. This is not a
candidate for the index-calculus baseline, the leaderboard or any T-tier.

### 7.2 As a research implementation

Feasible but large, and only worth it as a falsification instrument. A
faithful end-to-end implementation needs the six missing primitives of 5.2,
of which the series ring (2), the nodal family (3) and the Gaussian-sum
evaluator (6) are each a multi-week Rust project with their own unit
controls; the GPU kernel comes last and only for the node evaluations.
Because the paper is unreviewed and primarily AI-generated, the valuable
question is not "how fast on a GPU" but "is Prop. 3.2 plus Lemma 4.1 correct",
and that can be tested far more cheaply than the full machinery.

### 7.3 Recommended route, under the lab's rules

**Stage A, CPU, Rust, no GPU (the cheapest discriminating test).** In
`cryptanalysis/suite/src/cryptanalysis/`, extend `eds_net.rs` to Stange's
general net with the regularised quotient `X_v` of Section 3 over `F_p` for
`p < 2^32`, and implement the sphere search of Section 4 with the sums
evaluated by **brute-force enumeration** of the `O(B^{k0})` digit vectors.
This bypasses Sections 5 to 10 and Appendix A entirely and costs about
`q^{1/2}` to `q` toy operations, so 16- to 24-bit curves run in seconds.
Preregistered predictions: (P1) `X_v != 0` exactly on `{x : [x]P = Q}` for
every `v` in the search columns, on 200 random curves per bit size including
characteristic 2 and 3 toys and `j = 0, 1728`; (P2) for every instance some
sphere `(C, J)` has a nonzero sum and digit recovery returns the least `i`;
(P3) the number of queries is within the bound `D* Y^2` of Lemma 10.1 with
the measured `D*` recorded. A failure of P1 or P2 falsifies the paper's
search layer without ever building the evaluator. Positive control: rho on
the same instances; negative control: random weights of the same support
size. Rust-first rule, unit tests, clippy gate, `docs/experiment-seeds.md`
seed panel, bench record, checkpoint. Reuse: `eds_net.rs`, `eds_tate.rs`,
`highgenus/fp.rs`, `pollard_rho.rs` as the control arm.

**Stage B, CPU, Rust: measure `D*`.** Implement the series ring over `k`
and the interpolation of Section 7 at toy degrees, and record the actual `K`,
`N` and weight-table denominators against `Y^2`. This turns the unknown
`D*` into a measured constant and either kills or qualifies any later
investment. No GPU.

**Stage C, GPU, only if A and B pass.** Port the per-node evaluation (S6:
Gaussian sums at fixed precision) as a `cudarc`-driven kernel in
`bindings/rust/cryptanalysis-cuda`, one node per block, using fixed-point
multi-limb arithmetic in the style of `gpu/certicom/arithmetic.h`; keep the
host emulator pattern of `ca_device.cuh` so the kernel body runs on the CPU
for parity. Run on Runpod or Modal through the existing skills. Expected
scope: 16- to 20-bit curves end to end, no comparison claim beyond "matches
the brute-force sums of Stage A".

**Do not** start with a GPU port of anything, and do not wrap this algorithm
in ecbench's counted unit without a pricing decision first (5.4).

## 8. Scope, blockers and sources

- **Authorized scope.** Public preprint; toy and synthetic parameters only.
  No production target is involved and none is proposed.
- **Blockers recorded.** The `research-kb` MCP server and the
  `scripts/research-kb` CLI fallback are unavailable in this session (the
  sibling `crypto-autoresearcher` and `research-kb` checkouts are absent, so
  the catalog cannot be opened), and the lead atlas is not cloned. Prior art
  was checked against the in-scope corpus of the three checkouts instead
  (Section 6). The `ecdb` MCP server was not needed (no curve fact computed).
- **Sources checked.** Preprint `paper.pdf` (Sections 1, 2, 4.1, 10.1, 10.5,
  Appendix A read in full; 3, 5 to 9 skimmed for structure), `README.md`,
  `build/{main,abstract,introduction}.tex` of the kzoacn/math directory;
  `crypto/docs/zhang-proof-replay.md`;
  `workspace/docs/notes/prime-ecdlp-obstructions-20261128/B4-elliptic-nets.md`;
  `cryptanalysis/docs/GPU.md`, `gpu/certicom/README.md`, `suite/Cargo.toml`,
  `suite/src/cryptanalysis/eds_net.rs`;
  `crypto/RESEARCH_GPU_ROOTFIND_DECOMPOSITION.md`; repository-wide greps
  listed in 5.2; two Explore subagent surveys of the three checkouts whose
  file-level findings are reproduced in Section 5.
- **Not done.** No code of the algorithm was written or run; no GPU was
  used; the paper's Sections 3 and 5 to 9 were not checked line by line for
  mathematical correctness, and this document makes no claim that the
  theorem is true or false.
