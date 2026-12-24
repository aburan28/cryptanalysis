# ECC2K-130 L[1/2] real prefix recovery blocked by explicit System height

- **Status:** `open`
- **Kind:** implementation gap; resource limit (explicit-matrix infeasibility)
- **Affected work:** PR #2959 (`opencode/ecdlp-l12-rust-20261215`), the
  `docs/ACTIVE.md` task "Implement the elliptic-net/theta L[1/2] ECDLP
  approach (Zhang 2026 preprint)", and the loop state at
  `/tmp/opencode/ecdlp-l12-loop/STATE.md`. Lean side:
  `certified/ECSolve/HeightControl.lean` (`Degree.netBudget`),
  `certified/ECSolve/DegreeFamily.lean` (`Degree.order`), and the Rust mirror
  `ecc2k130_degree_order_bound` in `suite/src/cryptanalysis/ecc2k130_l12_cost.rs`.
- **Next action owner:** OpenCode loop (this branch)
- **Last updated:** 2026-12-22

## Problem

We cannot yet recover the order and least discrete logarithm for the real
ECC2K-130 instance (`F_{2^131}`, subgroup order
`r = 680564733841876926932320129493409985129`) through the Section 5.3/6/7
prefix-oracle path, because the explicit `Degree.System.evaluate` recovery
matrix demanded by the Lean height bound is astronomically large at the real
profile parameters.

The Lean bound `Degree.order B d L = (L + 1) * (4*d + d*B^2)` with the net
budget `Degree.netBudget B d = cap(4*(3*d-1)+6)`, `cap n = 16^(n+1)`, at
`d = 4`, `B = 2^34 + 1` gives a 391-bit net budget and a 461-bit order
bound (exact values pinned by `ecc2k130_degree_order_bound`). Evaluating the
explicit System would need roughly `2^s0*(2k+1)` rows and `2*(k+1)*2^s0`
columns with `k ~ order_bound` (461-bit), which no current code path can
allocate or solve. Scaled Section 5.3 order-5 edge boxes additionally need
large rational height (degree >= 35 at length 50 for `n = 2`; >= 49 for
`n = 3`), while small truncation heights give insufficient precision.

This blocks only the *real-instance* recovery claim. The full driver, oracle,
CRT/Section 6/7 bridge, and coordinate-only recovery machinery are implemented
and verified on scaled and Koblitz controls (see the verified state list).

## Evidence and uncertainty

- **Observed:**
  - Scaled order-1 edge boxes: System matches Project at `(n,k) = (2,3)`,
    `(3,5)`, `(4,9)`; order-5 edge box `n = 2` agrees with
    `project_recover_at_one` at degree 35, length 71 (diagnostic ~100 s
    debug, reverted); order-5 `n = 3` degree >= 49 at length 50.
  - Low-truncation order-5 point evaluations at indices `0..5` gave
    arbitrary nonzero values `89,95,7,184,218,107`; low-length point
    evaluation is not sufficient.
  - Real-profile resource accounting (`profile_box_resource`): real `N = 1`
    box volumes `min = 1048576`, `max = 45671925834283717188679288422016086387458048000`,
    max axis `17179869185`; `RealProfilePrefixEvaluator::try_prefix`
    explicitly rejects oversized real boxes.
  - **CRT-layer cost analysis (added 2026-12-21, diagnostic
    `real_profile_first_term_crt_layer_cost_analysis`, commit
    `5d581505d1`, 148 s debug):** the real `N = 1` packed terms have axes
    `[1, 4 x9, 2, 2, 12487490323]` (worst axis `17179869185`), so the
    Section 6 `eval_signed_form_rows` Cartesian enumeration needs volume
    `>= 1.3e16` (worst term saturates `u128`). But the exponent height is
    *small*: corner lower bounds `89-106` and triangle-inequality upper
    bounds `262-265` on the first terms give degree bound `~13,886`, i.e.
    a required auxiliary prime `ell ~ 14K-35K` (15-16 bits) and a Fourier
    node table of `~14K-35K` nodes per term. So the CRT path is blocked
    first by the full box enumeration, not by the prime size: replacing
    `eval_signed_form_rows` with analytic corner/interval shift and
    height computation would leave `~14K-35K` Section 7 phase evaluations
    per term (344 terms), whose feasibility hinges on per-phase cost.
   - **Analytic exponent bounds (added 2026-12-21, commit `76ee6d90ea`):**
     `analytic_exponent_bounds` in `ecc2k130_l12_scalar_crt.rs` computes a
     valid `(shift_upper, height_upper)` pair via the per-form triangle
     inequality, verified against explicit `eval_signed_form_rows`
     enumeration on four scaled term shapes (identity/zero-map/unit-map/
     quotient-Gb). The bounds are valid but loose (identity: shift 7 vs
     exact 4; h_bound ceiling 116 vs exact 84), so they remove the
     enumeration wall but not yet the node-count wall.
   - **Plan-explosion bottleneck (added 2026-12-21, diagnostic
     `real_profile_first_term_phase_bottleneck_diagnosis`, commit
     `ee6c394c9f`):** timing the Section 7 stages on the first real `N = 1`
     term separately shows phase construction takes 4.1 s and
     `contract_linear_phase_axes` removes **0** axes (the `12487490323` axis
     appears quadratically, so linear contraction keeps it; reduced dim stays
     13). The smoothing-plan Cartesian product is then the wall: with
     per-axis choice counts `[9, 17 x9, 13, 13, 145]` for axes
     `[1, 4 x9, 2, 2, 12487490323]`, `smoothing_plans` would materialize
     `9 * 17^9 * 13^2 * 145 ~= 2.6e16` plans (~2.6 exabytes), and the
     diagnosis hung there (SIGTERM). `Section7ProductionRunner::new_with_config`
     calls the same `smoothing_plans`, so **every** Section 7 evaluator
     (fast, certified, all-plan) shares this wall on many-axis real phases.
     Even dropping the huge axis leaves `9 * 17^9 * 13^2 ~= 1.8e14` plans.
     The fix requires a structural redesign of plan evaluation, not a
     constant-factor tweak. The sparsity diagnostic
     (`real_profile_first_term_phase_bottleneck_diagnosis`, extended in
     commit `0fee5ebc56`) rules out the diagonal factorization route: the
     real phase's quadratic form has `diagonal_nonzero=12`,
     `off_diagonal_nonzero=26` (dim=13, `diagonal=false`), so the all-plan
     sum does **not** factorize into per-axis sums. The remaining routes are
     a streaming/budgeted plan iterator with an explicit error bound, a
     tensor-product decomposition of the near-diagonal form, or a direct
     Gauss-sum evaluation of the box sum that bypasses plans entirely.
   - **Phase-cost measurement (added 2026-12-21, diagnostic
     `real_profile_first_term_phase_cost_measurement`, commit
     `0bcb6fb657`):** running the Section 7 path on the first real `N = 1`
     term with `ell = 101` (100 phases) and a bounded rectangle limit did
     **not** complete within the 40-minute cap (SIGTERM at 2400 s, ~9.5 min
     CPU at ~36% utilization), so the per-phase cost after linear-axis
     contraction exceeds ~24 s. Extrapolating: at `ell ~ 14K-35K` the
     per-term cost exceeds ~93 hours, and the 344-term box exceeds ~3
     weeks per prime. The real `N = 1` box is therefore infeasible on the
     Section 6/7 CRT route both from the enumeration volume and from the
     per-phase cost; the bottleneck is the post-contraction plan/cell
     evaluation (plan enumeration is not rectangle-limited), not the
     enumeration itself.
   - **Symbolic net evaluator (added 2026-12-21, commits `7b5a11e35f`,
     `27bdedd4e0`, `1c842b1b95`):** the new module
     `ecc2k130_l12_symbolic_net.rs` mirrors the concrete `Ecc2k130Net2`
     recurrence (parity reduction + confluent determinant, formula 3.2) over
     the rational-function field `F2(x1,y1,x2,y2)` with the Stange
     normalization `Z(P)=x1`, `Z(Q)=x2` aliased. Cross-checks PASS on the
     scaled Koblitz curve (`a=0`) and the `a=1` curve: symbolic `W(a,b)`
     evaluated at concrete `F2m` points equals `Ecc2k130Net2::w` for all
     indices with base determinant `|a|+|b| <= 5` plus parity indices
     (pole-aware evaluation points — the unreduced determinant
     representation carries removable singularities). The ignored release
     probe extends agreement to `(3,3)` [199 ms] and `(4,3)` [36.7 s]. The
     structural denominator bound `struct_den_bound` (read off formula 3.2 +
     the parity recursion WITHOUT computing determinants) shows
     `den(W(a,b)) | prod_e z_e^(m_e(m_e-1)) * prod_(same-sign) (x_i+x_j)^(m_i
     m_j)`: hand-pinned `(4,4)->40`, `(3,3)->21`, `(2,2)->8`, `(4,3)->30`,
     `(6,1)->64`; max over all 78 rank-2 shorts `< 1000` — chart-type,
     versus the ~2^224 worst-case cap bound. The unreduced elimination
     representation overestimates by ~50-65x (`W(4,3)`: `den_deg 1955` vs
     structural bound 30). Scope: the Lean certificate `shorts o` is a
     rank-`|iota|=11` lattice of the abstract `FullIdentity` frame net
     (`Lifted.lean`: `P.net h = seriesNet ...`, a theta-series net whose
     pair units carry constant term `1 - z_i z_j` and whose polar identity
     `W(u+v)W(u-v) = gamma^2 (Y-X) W(u)^2 W(v)^2` carries the chart-type
     `(Y-X)` factors explicitly); the rank-2 probe validates the building
     block and the chart-type denominator mechanism, not the rank-11 `D0`
     directly. The Lean mirror of `struct_den_bound` (formalizing the
     confluent determinant formula 3.2 with the denominator divisibility) is
     not yet in the repo — recorded as a follow-up; the Rust test pins the
     computation.
    - **ACTUAL edge-box recovery-degree growth measured (added 2026-12-21,
      commits `c216c7ce1d`, `d98fe31db1`, diagnostics
      `edge_box_height_growth_measurement`,
      `edge_box_height_reference_measurement`, `edge_box_height_min_degree_search`
      in `ecc2k130_l12_profile_provider.rs`, all ignored, release):** the Lean
      certificate's worst-case cap bound (~2^224) obscures the ACTUAL recovery
      degrees, measured on the scaled `F_{2^8}` (`b=2`) curve, order-5 point
      `P`, `s0=2` columns. (1) **order-1 true minimum degrees vs the converged
      reference `V*`: `n=5->13, n=6->18, n=7->7`** — the `k = 2^(n-1)+1`
      pattern is DEFINITIVELY BROKEN (`n=7` is LOWER than `n=5,6`, not
      `17/33/65`); the first-agreement criterion (`system_evaluate(k) ==
      project_recover_at_one` at `len=2k+1`) overestimated `n=7` (said `22`,
      true `7`) but matched at `n=5,6`. (2) **Order-5 `n=2`:** converged
      reference `V*` at `len 151` (checked at `121`); TRUE minimum system
      degree = **11** (the agreement value `18` and the reverted diagnostic's
      "35" both overestimate — the agreement criterion lags because Project
      converges ~3 degrees later than System). (3) **Order-5 `n=3`:** `V*`
      converged at `len 161` (checked at `131`); **NO system degree in
      `[15,85]` equals `V*`** (the `[46,75]` and `[76,85]` window searches both
      came back empty) — since Project converges at `len 161` (degree `<= ~80`),
      `system_evaluate` is **systematically off for `n=3`** (it never recovers
      the prefix at any degree `<= 85`); the reverted ">= 49" figure is
      superseded. (4) **Order-5 `n=4`:** `V*(181)` did NOT converge
      (`project(151) != project(181)`), and NO system degree in `[15,50]`
      equals it — the `n=4` true degree needs `len > 181` (degree `> ~90`),
      censored. **Conclusion:** the actual recovery degrees are far below the
      ~2^224 cap and do NOT grow exponentially in the box side. Open questions:
      the `n=3` system failure (System recovery is unusable for `n=3` order-5 —
      the route must use Project or fix `system_evaluate`), the `s0` scaling
      (real scale `s0=11` vs scaled `s0=2`), and multi-axis box behavior.
  - **Large-N digit boxes hit a quadratic-exponential-sum wall (added
    2026-12-22, diagnostics `real_profile_multidigit_hub_cost` and
    `real_profile_radix_selfquad_coefficients`, logs `/tmp/opencode/mdd.log`,
    `/tmp/opencode/selfquad.log`):** the factorized box-sum path above is
    complete for the real `N = 1` box, but the order/log bisection needs
    prefixes at `N ~ 2^129` (`r ~ 2^129`, 4 base-`b` digits, `b = 2^34+1`),
    and those digit boxes are a different object. Surveying every `ell >= 1`
    box across `N = b+1, 2b, 2b+1, b^2+1, b^2+b+1, r-1, r/2`: the radix axis
    (length `b`) is **self-quadratic in all 344 packed terms**
    (`radix-self-quad=344/344`), so its contribution is a quadratic
    exponential sum `Sum_{z in [0,b)} G^(z^2) H^z` in `F_{2^131}` with generic
    large coefficients (`q[0][0] ~ 2^70`, rationals with denominator 1 or 2
    pairing to integral exponents via `z^2 = z mod 2`; `25/146` forms have a
    nonzero `q[0][0]`). There is **no geometric-series closed form**
    (self-quad `!= 0`), and direct enumeration is `O(b) ~ 1.7e10 ~ 3 days` per
    axis even with `G, H` precomputed. Consequently `ell >= 1` boxes have
    **no single-hub decoupling** (`hub-none = 340-344/344`), and even the
    `ell = 0` boxes at `N = r-1, r/2` carry digit axes of length
    `1.2e10-1.5e10`, so a star hub-sum is `~ 140 days`. This blocks `N ~ 2^129`
    prefix evaluation, hence real order/log recovery, and is **distinct from**
    the `N = 1` height barrier resolved by the factorized path.
  - **Field-structure shortcut for the quadratic sum ruled out (added
    2026-12-22, diagnostic `real_profile_base_order_probe`, log
    `/tmp/opencode/order-probe.log`):** `2^131-1 = 263 *
    10350794431055162386718619237468234569` is **composite** with both factors
    prime (sympy `factorint`), so `F_{2^131}^*` has order `263 * N` with `N`
    prime and every element's order lies in `{1, 263, N, 263*N}`. The probe
    tests all 146 real guarded bases and the first four integer-`q[0][0]`
    self-quad forms' bases `G = base^{q[0][0]}` against `ord | 263` / `ord | N`
    (with the Fermat sanity `base^|F*| = 1`): **all 150 elements have full
    order `263*N`**, zero small-order collapses. Since the axis runs over
    `z < b = 2^34+1 < N`, `z^2 < 2^68 < N` gives no exponent wraparound, so
    only `ord | 263` would make `G^(z^2)` periodic in `z` (period 263) and the
    sum fast-evaluable; the measurement rules that out. The recursive-halving
    identity `z = 2w+epsilon` gives subsums with bases `G^(4^j) =` Frobenius
    to the `2j`, whose orbit period is the field degree `131 > 34 = log2(b)`,
    so no Frobenius collapse either. Conclusion: the field-structure route
    (candidate (a) below) is measured-infeasible for these bases; a table
    (candidate (d)) would have to be rebuilt per `(G, H)` pair and the bases
    change with `N`, so amortization is doubtful. Candidates (b) transfer
    matrix / digit-DP and (c) arbitrary-shift decomposition remain.
  - Full audit logs: `/tmp/lean-check-hasse.log` (Lean, 2026-12-20) and the
    mini-harness sweeps (157 passed, 1 known harness-stub failure) in
    `/tmp/full-sweep2.log`.
- **Derived or proved:** the 391/461-bit figures are exact (Rust mirror of
  the Lean definitions, `ecc2k130_degree_order_bound`, covered by the cost
  module test). The Lean cut-quotient and Hasse-bound lemmas
  (`cut_quotient_eq_zero_iff`, `cut_quotient_eq_iff`, `hasse_two_pow`) are
  audited with no extra axioms.
  **Certificate decomposition (added 2026-12-20):** by
  `ECSolve.QuotientHalve.common`/`common_powers`, the recovered denominator
  is `D = D0^(8*H^2)` where `D0` is the common denominator of the
  `13 * 3^(r-1) = 767637` *short* net values (one axis in `[-6, 6]`, the
  others in `[-1, 1]`, `r = 3*d - 1 = 11`), whose degree bound
  `2 * cap(4*r+6) * 13 * 3^(r-1)` (≈ 2^224 bits) is independent of the
  radius `H = radius(B,d)+1`. The flat bound factors as
  `net_budget == d0_degree_bound * (8*H^2)`; the Rust mirror
  `ecc2k130_degree_budget_structure` in `ecc2k130_l12_cost.rs`
  (commit `924491fe34`) pins the decomposition and the identity. So the
  wall is the explicit construction of `D0` over 767,637 short entries at
  degree bound ≈ 2^224, not the 461-bit order figure alone.
- **Suspected explanation:** the barrier is the *explicit dense matrix*
  realization of the System, not the mathematics: the exponent forms have
  structured (digit-chain) support, so a sparse or streamed realization might
  reduce the feasible height even though the dense bound stays the same.
- **Missing capability:** an explicit construction of the short-entry common
  denominator `D0` (degree bound ≈ 2^224 over 767,637 entries), e.g. via a
  structured factorization of `D0` into low-degree chart-type factors instead
  of generic degree-2^224 polynomials; or an alternative verified edge-term
  recovery that avoids the explicit height matrix. On the Section 6/7 CRT
  route the first concrete gap is the full `eval_signed_form_rows` box
  enumeration (volume ≥ 1.3e16 on real terms): an analytic corner/interval
  computation of the exponent shift and height would remove that wall and
  leave only `~14K-35K` Section 7 phase evaluations per term.
- **What this evidence does not establish:** that real recovery is impossible.
  Only the explicit dense-matrix path is infeasible at current scale; a
  sparse realization, a height-reducing reformulation, or a different
  verified recovery route remains open.

## What would unblock it

- [ ] A sparse or streamed realization of the System solve that recovers
      order + least log on a scaled instance whose height exceeds the current
      order-1 boxes (`(n,k) = (4,9)`), verified against the Project reference,
      with exact rational arithmetic and a replayable receipt.
- [ ] Alternatively, a verified edge-term recovery route (e.g. the
      Section 6/7 certified box path) that produces the real-profile prefix
      values for at least one real `N = 1` box within the
      `profile_box_resource` envelope, checked against an independent direct
      evaluation on a scaled analogue.
- [ ] **For the `N ~ 2^129` bisection (added 2026-12-22):** a fast evaluation
      of the radix-axis quadratic exponential sum
      `Sum_{z in [0,b)} G^(z^2) H^z` in `F_{2^131}` (`b = 2^34+1`), or a
      prefix decomposition whose digit boxes avoid a long self-quadratic radix
      axis. Candidate routes, in order of promise (updated 2026-12-22 after the
      order probe): (a) a closed form or `O(polylog b)` algorithm exploiting
      field structure -- **measured-infeasible for the real bases** (all 146
      guarded bases and the probed `G = base^{q[0][0]}` have full order
      `263*N`, so no small-order periodicity and no Frobenius collapse at
      depth `34 < 131`; see the evidence bullet above); (b) a transfer-matrix /
      digit-DP over the digit ladder if the leading quadratic term can be
      peeled per digit -- **the naive per-bit peel is obstructed (analyzed
      2026-12-23):** the summand exponent is the INTEGER square `z^2` (axis
      index, not a field element), reduced mod the ODD `2^131-1`, so `2 != 0`
      in the exponent ring `Z/(2^131-1)Z` and the char-2 Frobenius additivity
      `(a+b)^2 = a^2+b^2` does not apply to it; the binary expansion
      `z^2 = Σ_j z_j 4^j + 2·Σ_{j<k} z_j z_k 2^{j+k}` has a nonzero pairwise
      cross term (verified z=3,5,6,7,12 -> cross 4,8,16,28,64) and
      `max z^2 = (b-1)^2 ≈ 2^68 < 2^131-1` so no `2^131 ≡ 1` folding helps;
      a per-bit DP would have to carry the ~2^68 cross-term accumulator
      (pairwise couplings don't factor), so the transfer-matrix must use a
      different decomposition; (c) an arbitrary-shift prefix decomposition
      (today only `PrefixShift::Zero/MinusE2`) that keeps every digit axis
      linear-only; (d) a precomputed radix-sum table amortized over the
      `~2 j*` bisection queries -- doubtful, since the `(G, H)` pairs change
      with `N`. Acceptance: one `ell >= 1` real digit-box evaluated exactly in
      `< 10^4 s` and matched against a small-`b` brute-force reference.

- [ ] **Sub-volume algorithm for the `ell >= 2` coupled multi-radix sums
      (added 2026-12-23):** the `ell = 1` radix-axis case above is now served
      end-to-end by the two-hub factored evaluator (`6866c37a2b`,
      oracle-dispatched, term-parallel; feasible, ~2 days for a full N=b+1 box
      on 64 threads).  The open wall is the **coupled** case: the ell+1 digit
      axes form a clique under strong-Toeplitz cross-coupling (fingerprint
      depends only on |i-j|) over a *shifted* self-quadratic diagonal — no DFT
      diagonalization, no shared bases, no product-of-1-D-sums factorization
      (study report `ell_ge1_findings_report.md`).  Nested streaming costs
      O(b^ell·L) per term.  **Prior-art check (research-kb catalog rev
      `60cbb2d6`, 252,733 docs / 1.8M passages, 2026-12-23): no direct prior
      art** for this coupled char-2 quadratic exponential sum — a successful
      sub-volume algorithm would be novel.  A research subagent is investigating
      candidate routes (difference/correlation variables, bounded-state transfer
      matrix, generating functions, completing the square, meet-in-the-middle)
      on a deg_8/b=97 prototype.

Meeting the first two conditions would establish a real-instance `N = 1`
prefix evaluation; full order/log recovery would still require the complete
digit-box partition, the order/log drivers over it, and the third condition's
`N ~ 2^129` radix-axis evaluation. None is necessary for the scaled controls
already verified.

## Next discriminating step

- **Action or proof obligation (primary, updated 2026-12-21, later):** the
  direct Gauss-sum route (candidate (c) below) is now implemented and
  verified: `gauss_box_sum_via_peeling` in the new module
  `ecc2k130_l12_gaussbox.rs` (commit `b9d3f82ac6`) evaluates the Section 7
  box sum `S = Σ_{z∈box} exp(2πi·Q(z)/m)` by peeling the largest axis
  analytically (incomplete quadratic Gauss sum `q·T[B] + Ψ[B]`, full-period
  and incomplete tables built per phase by a Bluestein chirp-z FFT in
  `O(m log m)`) and enumerating the remaining axes directly (each point
  `O(1)`). This replaces the `~2.6e16`-plan Cartesian product with
  `O(m log m)` table construction plus `O(small_vol)` enumeration. Verified
  by 5 unit tests (Bluestein table vs naive DFT on random/constant/step
  inputs; peel vs direct enumeration across 8 box shapes × 4 trials covering
  `q=0`, `q≥1`, `r=0`, `r>0`, `A∈{0,1,m-1,random}`, off-diagonal coupling,
  nonzero lows, dim 1-3; linear-only peel vs per-axis geometric product;
  zero-phase peel vs box volume) and by a real-phase check (commit
  `f7ab920f5b`): on the first real `N = 1` term at `ell = 101` the `u = 0`
  phase is identically zero so `S` must equal the box volume — peel returns
  `1.3094082652602768e16` vs volume `1.3094082652930048e16` (relative error
  `2.5e-11`). Per-frequency cost on the real term (debug) is phase build
  `~3.6 s` + box-sum eval `~3.2 s`. The primary step is now to make this
   tractable end-to-end. Step (a) is **done** (commit `db7d8ad440`):
   `packed_term_to_phase` was split into `packed_term_phase_expansion` (the
   `u`-independent `v0/vei/v2ei/init` unit-form evaluations, built once per
   `(term, ell, bases)`) and `packed_term_phase_at_u` (the `O(dim^2)` scalar
   recombination `c0=2uV0`, `v_i=u(2(V(ei)-V0)-D_ii)`, `f_ij=uD_ij` mod
   `2m'`), with `packed_term_to_phase` kept as a wrapper; both CRT frequency
   sweeps (`scalar_box_sum_mod_ell_with`, `scalar_box_sum_mod_ell_certified`)
   now build the expansion once. Measured on the real term at `ell = 101`
   (debug): per-frequency phase construction `3.64 s -> 5.85 us` (expansion
   `3.66 s` once; 100 recombinations `585 us` total; hoisted phases equal the
   monolithic construction for `u in {0,1,7,50}`), so for `ell-1 ~ 35000`
   frequencies per `(term, ell)` phase construction drops from `~35 h` to
   `~4 s`. Step (b) is **done** (commit `180e5130b7`): the peel evaluator now
   maintains `C(z)` and `B(z)` modulo `m` incrementally (on an axis change by
   `d`: `dC = d(L[s]+M[s]) + F[s][s]d²`, `M[t] += G[t][s]d`, `dB = W[s]d`,
   with `G` the symmetrized coupling and `M` the running gradient; sequential
   single-axis updates compose to the exact simultaneous delta so carries are
   correct). The inner loop is `O(ds)` multiplications + 3 `i128` divisions per
   point instead of `O(ds^2)` + ~27 divisions; exact integer arithmetic mod `m`
   (no roundoff accumulates). The 5 gaussbox unit tests pass unchanged, the
   real-phase `u=0` check still returns the volume, and the box-sum eval drops
   `3.2 s -> 0.66 s` per phase on the real term (debug, 4.8x). Step (c) is partially
   done (commit `81c4b1a81f`): `scalar_box_sum_mod_ell_peeled` (+ `_default`)
   now runs the Fourier reconstruction with the peel evaluator as the
   per-frequency box sum, passing an unbounded `max_volume` to the shared
   `scalar_box_sum_mod_ell_with` (the full-volume guard does not apply — the
   peel evaluator enforces its own budget on the post-peel remainder). Test
   `scalar_box_sum_peeled_matches_naive_on_small_term` verifies the wiring on
   box `[2,2,4]`: the default budget (direct fallback) and budget 4 (which
   forces the analytic Gauss-table peel path, volume 16 > 4 with the `[2,2]`
   remainder 4 <= 4) both reproduce the naive reconstruction's `z mod ell`.
   **Superseded by a stronger result (2026-12-21, commits `6ecc1dbd5d`,
   `6fae19f5c4`):** a three-way cross-check on the first real `N = 1` term
   (axes `[1, 4x9, 2, 2, 12487490323]`) at `ell = 101` gives
   **factorized = 68, independent-exact = 68, peel-Fourier = 69**. The
   factorized path `factorized_packed_box_sum_mod_ell` (boxfactor.rs) is the
   **correct and ~46x faster** production box-sum evaluator for real-scale
   boxes: it decomposes the free axes into connected components of the
   coupling graph, evaluates linear-only single axes by closed-form geometric
   series (the huge `12487490323` axis is exactly such a component), and
   enumerates only the small coupled components (here nine independent
   volume-4 components plus one coupled volume-4 component; 2 coupling
   entries total) — exact integer arithmetic mod `ell` throughout, no `f64`.
   The peel Fourier reconstruction is off by one because it accumulates
   `sum_u wu*S(u)` in `f64` and the `u = 0` frequency alone contributes
   `wu(0)*S(0) = (sum_j g^j mod ell)*volume ~ 5050*1.3e16 ~ 6.6e19`, beyond
   `f64`'s ~15-digit mantissa, so the low bits determining the residue mod
   `ell` are lost. The independent-exact computation (full `BigInt` exponents,
   square-and-multiply without the `ell-1` reduction, huge-axis geometric sum
   via recursive len-splitting `G(2k)=G(k)(1+R^k)`) confirms 68. Landed
   `scalar_box_sum_crt_factorized` (scalarbox.rs): centered CRT over
   auxiliary primes using the factorized evaluator per prime, with
   `scalar_box_sum_crt_factorized_matches_naive_on_small_term` verifying
   against the Fourier reference across four primes. A completeness check
   (`real_profile_factorized_completeness_check`, ignored diagnostic, commit
   `62eb7ceba9`) builds every real N=1 packed term (both prefix shifts, all
   digit boxes = 688 terms) and inspects the coupling-graph components:
   **would-error=0, linear-only-huge-components=1252, max-nonlinear-component-
   volume=4**. So the factorized path handles EVERY real N=1 term — all B-scale
   Gb axes are linear-only single-axis components (geometric series) and the
   largest coupled component has volume 4. **The box-sum evaluator obstacle for
   real-scale boxes is resolved** (factorized path correct + fast + complete);
   the Fourier/peel path remains the certified reference for small boxes. The
   primary blocker is now solely the height barrier (`D0` construction),
   tracked below.
- **Action or proof obligation (parallel, updated 2026-12-21):** investigate
  the factorization structure of the short-entry common denominator `D0`.
  The rank-2 building block is now verified (see evidence above): Stange net
  denominators are chart-type with degree bound `< 1000` over the rank-2
  shorts, versus the ~2^224 worst-case cap. The remaining step for the
  rank-11 certificate is either (a) a symbolic theta-net evaluator mirroring
  `seriesNet` (theta-series coefficients `th n t z` over the chart variables,
  unit-scaled by `thetaScale`), or (b) a Lean-side structural theorem that
  the theta-net short denominators are chart-type, via `series_polar` +
  Ward propagation tracking the explicit `(Y-X)`/`z_e` factors instead of
  the worst-case cap. A product of low-degree chart-type factors would make
  the real construction tractable; a generic irreducible degree-≈2^224
  factor would confirm the barrier is intrinsic to this certificate route.
- **Action or proof obligation (secondary):** measure the cost of a
  sparse/streamed System solve at the scaled order-5 height (`degree 35`,
  `length 71`, `n = 2`) and determine whether streamed row/column generation
  keeps memory under the `experiments-compute` cap.
- **Inputs and controls:** the existing order-5 edge-box construction in
  `suite/src/cryptanalysis/ecc2k130_l12_edges.rs`; control against the
  reverted ~100 s diagnostic agreement with `project_recover_at_one`; the
  Rust structural mirror `ecc2k130_degree_budget_structure`
  (`ecc2k130_l12_cost.rs`, commit `924491fe34`) for the exact degree
  bounds.
- **Execution limits and stop condition:** `exp compute` envelope (44 G RAM
  cap, CPUs 4-31,36-63); stop if a single row/column generation exceeds
  10^7 rational operations in debug.
- **Outcomes and next actions:** success -> port to `n = 3` and re-estimate
  the real profile within resource; bounded negative -> record the per-row
  cost and reconsider the Section 6/7 direct-box route; inconclusive ->
  keep the barrier open with the new measurement.
- **Recheck trigger:** any change to `Degree.order`/`Degree.netBudget`, a new
  Lean height-reduction lemma, or completion of the sparse solver above.

## Resolution and history

- 2026-12-20: record created from the loop's repeated blocker evidence
  (STATE.md "Exact scalable-recovery blocker evidence"). Real-instance
  recovery remains unclaimed; scaled and Koblitz coordinate-only recovery
  controls verified through commit `66f215e4fd`.
- 2026-12-20 (update): refined the obstruction via the Lean
  `QuotientHalve.common` certificate decomposition `D = D0^(8*H^2)`; the
  wall is the explicit construction of the short-entry common denominator
  `D0` (degree bound ≈ 2^224 over 767,637 entries), pinned in Rust by
  `ecc2k130_degree_budget_structure` (commit `924491fe34`). Added the D0
  factorization investigation as the primary next step.
- 2026-12-21 (update, latest): factorized box-sum completeness verified on all
  688 real N=1 terms (commit `62eb7ceba9`). would-error=0, 1252 linear-only
  huge components, max non-linear component volume 4. The factorized path is
  correct, fast, and complete for the real N=1 box. Primary blocker now solely
  the height barrier (D0 construction).
- 2026-12-21 (update): factorized box-sum path verified correct and
  fast; peel-Fourier f64 precision limit found (commits `6ecc1dbd5d`,
  `6fae19f5c4`). Three-way cross-check on the first real N=1 term at ell=101:
  factorized=68, independent-exact=68, peel-Fourier=69. The factorized path
  (connected-component decomposition; linear-only axes via geometric series)
  is exact integer arithmetic and ~46x faster (1.5 s vs 69 s debug). The peel
  Fourier reconstruction is off by one: the u=0 frequency contributes
  wu(0)*S(0) ~ 5050*1.3e16 ~ 6.6e19, beyond f64's ~15-digit mantissa. Landed
  scalar_box_sum_crt_factorized (centered CRT over the factorized evaluator).
  The box-sum evaluator obstacle for real-scale boxes is resolved; the primary
  blocker is now solely the height barrier (D0 construction).
- 2026-12-21 (update): CRT peel entry point
  (commit `81c4b1a81f`). `scalar_box_sum_mod_ell_peeled` runs the Fourier
  reconstruction with the peel evaluator as the box sum (unbounded
  max_volume; peel budget governs). Wiring test on box [2,2,4] verifies both
  the direct fallback and the forced Gauss-table peel path reproduce the
  naive z mod ell. Remaining: point production recovery at the peel entry,
  re-run e2e controls, re-measure the real N=1 term.
- 2026-12-21 (update): incremental peel enumeration
  (commit `180e5130b7`). C(z)/B(z) maintained modulo m incrementally along
  the odometer (O(ds) + 3 divisions per point, was O(ds^2) + ~27); exact mod-m
  arithmetic. 5 gaussbox tests pass, u=0 = volume, box-sum eval 3.2 s ->
  0.66 s per phase (debug, 4.8x). Next: wire into the CRT path.
- 2026-12-21 (update): phase-construction hoisting
  (commit `db7d8ad440`). `packed_term_to_phase` split into
  `packed_term_phase_expansion` (u-independent, once per (term, ell,
  bases)) + `packed_term_phase_at_u` (O(dim^2) recombination per
  frequency); both CRT sweeps hoist the expansion. Per-frequency phase
  construction on the real term: 3.64 s -> 5.85 us (debug); ~35 h -> ~4 s
  per (term, ell) at ell-1 ~ 35000 frequencies. Remaining bottleneck:
  O(ds^2)-per-point box-sum enumeration (~3.2 s debug).
- 2026-12-21 (update): axis-peeling Gauss box evaluator
  (`ecc2k130_l12_gaussbox.rs`, commit `b9d3f82ac6`) implements the direct
  Gauss-sum route: the largest axis is peeled analytically (incomplete
  quadratic Gauss sum `q·T[B]+Ψ[B]`, tables via Bluestein chirp-z FFT in
  `O(m log m)`) and the remaining axes enumerated directly (`O(1)` per
  point), replacing the `~2.6e16`-plan Cartesian product. Verified by 5 unit
  tests and a real-phase `u=0` closed-form check (peel = box volume within
  `2.5e-11` relative, commit `f7ab920f5b`). Per-frequency cost on the real
  term (debug): phase build `~3.6 s` + eval `~3.2 s`. Primary next step is
  hoisting the `u`-independent phase expansion, reducing the per-point
  enumeration cost, and wiring into the CRT path.
- 2026-12-21 (update): sparsity diagnostic (commit `0fee5ebc56`)
  shows the real phase's quadratic form is NOT diagonal (12 diagonal vs 26
  off-diagonal nonzeros, dim=13), ruling out per-axis factorization of the
  all-plan sum. Remaining redesign candidates: streaming/budgeted plan
  iterator, tensor-product decomposition of the near-diagonal form, or a
  direct Gauss-sum evaluation bypassing plans.
- 2026-12-21 (update): bottleneck diagnosis
  (`real_profile_first_term_phase_bottleneck_diagnosis`, commit
  `ee6c394c9f`) located the decisive Section 7 wall: linear-axis contraction
  removes 0 axes on the real 13-axis phase, and the smoothing-plan Cartesian
  product is `~2.6e16` plans (~2.6 exabytes), shared by every Section 7
  evaluator. Primary next step is now the structural plan-evaluation
  redesign (diagonal factorization / streaming budgeted plans / quadratic
  contraction), verified against the all-plan reference on scaled boxes.
- 2026-12-21 (update, later): analytic exponent bounds
  (`analytic_exponent_bounds`, commit `76ee6d90ea`) verified against explicit
  enumeration on scaled terms; phase-cost measurement
  (`real_profile_first_term_phase_cost_measurement`, commit `0bcb6fb657`)
  showed the post-contraction Section 7 per-phase cost exceeds ~24 s on the
  first real `N = 1` term (40-min SIGTERM before 100 phases completed), so
  the real box is infeasible on the Section 6/7 route from both the
  enumeration volume and the per-phase cost. Primary next step is now
  cutting the per-phase Section 7 cost (plan bounding/sampling, stronger
  contraction, cheaper cells).
- 2026-12-21 (update): CRT-layer cost analysis
  (`real_profile_first_term_crt_layer_cost_analysis`, commit `5d581505d1`)
  measured the real `N = 1` packed terms: axes with a `17179869185` entry
  force `eval_signed_form_rows` enumeration volume ≥ 1.3e16, while the
  exponent height is only ~89-265 (degree bound ~13,886, auxiliary prime
  ~14K-35K). The first concrete gap on the Section 6/7 route is therefore
  the full box enumeration, now the primary next step; the D0 factorization
  investigation runs in parallel.- 2026-12-21 (update, latest): symbolic net evaluator landed and verified
  (commits `7b5a11e35f`, `27bdedd4e0`, `1c842b1b95`, PR #2959). The concrete
  `Ecc2k130Net2` recurrence is mirrored over the rational-function field
  `F2(x1,y1,x2,y2)` and agrees with the F2m evaluator on scaled controls
  (a=0 and a=1 Koblitz curves, all base determinants `|a|+|b| <= 5` plus
  parity indices; probe agreement extended to `(3,3)`, `(4,3)`).
  `struct_den_bound` pins (by tests) that the rank-2 short denominators are
  chart-type — `den(W(a,b)) | prod z_e^(m_e(m_e-1)) * prod_(same-sign)
  (x_i+x_j)^(m_i m_j)` — with degree `< 1000` over all 78 rank-2 shorts,
  versus the ~2^224 worst-case cap; the unreduced representation
  overestimates by ~50-65x. Scoping: the certificate frame net is the
  theta-series net of `Lifted.lean` (`seriesNet`), whose polar identity
  carries the chart-type `(Y-X)` factors; measuring the rank-11 `D0` needs
  the symbolic theta-net evaluator or a Lean structural theorem (recorded as
  the parallel action). Sweep: 200 passed, 1 known harness-stub failure,
  14 ignored.
 - 2026-12-21 (update, latest): actual edge-box recovery-degree growth
   measured (commits `c216c7ce1d`, `d98fe31db1`, PR #2959). order-1 true
   minimum degrees vs converged V*: n=5->13, n=6->18, n=7->7 — the
   2^(n-1)+1 pattern is definitively broken (n=7 is LOWER than n=5,6).
   Order-5: n=2 true minimum system degree 11 (agreement 18 and the reverted
   "35" overestimate); n=3 converged reference, NO system degree in [15,85]
   equals it — system_evaluate is systematically off for n=3 (the reverted
   ">= 49" is superseded); n=4 reference did not converge at len 181 (degree
   > ~90, censored). The actual degrees are far below the ~2^224 cap and do
   NOT grow exponentially in the box side. Open: the n=3 system failure
   (System recovery unusable for n=3 order-5), s0 scaling (real s0=11), and
   multi-axis behavior.
- 2026-12-22 (update, latest): named the `N ~ 2^129` obstruction. The
  factorized box-sum path is complete for `N = 1`, but the order/log bisection
  needs prefixes at `N ~ 2^129`, and the `ell >= 1` digit boxes there have the
  radix axis (length `b = 2^34+1`) self-quadratic in all 344 packed terms
  (`radix-self-quad=344/344`, `hub-none=340-344/344`; diagnostics
  `real_profile_multidigit_hub_cost`, `real_profile_radix_selfquad_coefficients`,
  logs `/tmp/opencode/mdd.log`, `/tmp/opencode/selfquad.log`). The radix-axis
  sum is a quadratic exponential sum `Sum_z G^(z^2) H^z` in `F_{2^131}` with
  no geometric closed form; `O(b) ~ 3 days` per axis, `~140 days` for the
  `ell = 0` long-digit boxes. This is distinct from the `N = 1` height barrier
  and blocks real order/log recovery. Added the radix-axis fast-evaluation
  route as a third unblock condition. In parallel the `N > 1` star evaluator
  negative-exponent bug (inverse slot is not the multiplicative inverse;
  `146/146` non-inverse on real N=2 bases) was fixed to true field-inverse
  semantics and the reduced-box tie-break `plain == manual == brute` passes;
  the full N=2 acceptance run and `ecc2k130_l12_boxfactor.rs` commit are
  pending on the code branch.

- **2026-12-22 (order probe):** `real_profile_base_order_probe` (boxfactor.rs,
  code branch) measured the multiplicative orders of the real quadratic-sum
  bases: `2^131-1 = 263 * N` with `N` prime (sympy `factorint`), and all 146
  guarded bases plus the four probed `G = base^{q[0][0]}` have full order
  `263*N` (log `/tmp/opencode/order-probe.log`). The field-structure route for
  the `N ~ 2^129` radix-axis sum (candidate (a)) is measured-infeasible; the
  record's unblock candidates are updated accordingly (transfer-matrix/digit-DP
  and arbitrary-shift decomposition remain).
- **2026-12-22 (blocker structure refinement, from the digit-ladder code
  `ecc2k130_l12_digitboxes.rs`):** the large-N obstacle has exactly two
  faces. `partition_digit_boxes(n, b, d)` emits a digit ladder: for each
  level `ell` a box whose digits `0..ell-1` vary over the full radix
  (`axes = [b; ell]`), digit `ell` varies over `[0, len_ell)`, and digits
  `> ell` are fixed; `S(N)` is the sum over all boxes. (1) Every `ell >= 1`
  box carries a length-`b` radix axis measured self-quadratic in all packed
  terms (the quadratic-exponential-sum face). (2) The `ell = 0` box at
  `N = r-1, r/2` has a single varying digit axis of length `1.2e10-1.5e10`
  which is the star hub (the long-hub face; `~140 days` hub-sum).
  **Next discriminating experiment:** measure whether the self-quadratic
  radix structure is shift-dependent — the existing survey reported
  `radix-self-quad = 344/344` without separating `PrefixShift::Zero` from
  `MinusE2`. If the `MinusE2` (log-search) boxes are linear-only on the
  radix axis, the log query `S_{-e2}(r)` bypasses the quadratic sum and the
  remaining work is the `ell = 0` long-hub face plus the order-search `S_0`
  boxes; if both shifts are self-quadratic, candidate (c) (arbitrary-shift
  decomposition) must change the box geometry itself, not just the shift.
- **2026-12-22 (shift-dependence experiment, DECISIVE):** `real_profile_multidigit_shift_dependence` (boxfactor.rs, code branch; log `/tmp/opencode/shift-dep.log`, 239.6 s) measured the radix-axis self-quadratic distribution **per shift** at `N = b+1` and `N = r/2`. Result: the self-quadratic structure is **shift-independent** — every long-axis box is `radix-self-quad = 344/344` under BOTH `PrefixShift::Zero` and `MinusE2` (at `N = b+1` the ell=1 box; at `N = r/2` ALL four boxes, including the ell=0 box whose long digit axis `1.2e10-1.5e10` is itself self-quadratic). The ell>=1 boxes at `N = r/2` have `hub-none = 344/344` (no star hub exists at all). **Consequences:** (1) the log query `S_{-e2}(r)` cannot bypass the quadratic exponential sum by changing the shift — candidate (c) must change the box geometry itself; (2) at real scale every digit box contributes a quadratic sum (over ranges of length `1.2e10-1.5e10` or `b`), so the transfer-matrix / digit-DP route (candidate (b)) is the primary remaining unblock path; (3) the `N = 1` box (the only verified servable case) has a length-1 digit axis, which is why the factorized path completed there.
- **2026-12-22 (coupling structure of the ell>=1 boxes, from `mdd.log` +
  code reading):** the ell>=1 digit boxes are NOT star-free in the coupling
  sense: the radix axis (length `b`) is the hub (coupling degree 12-13) and
  the leaves are independent self-quadratic length-4 axes plus length-2 axes
  plus the huge linear-only quotient axis (`find_star_hub` succeeds but the
  hub length `b = 2^34+1 > 1e6` makes the hub-sum the cost wall: `b` hub
  values x ~0.75 s leaf evaluation ~ 4000 days). The leaf sum `L(d)` at hub
  value `d` is a product over leaf axes of `Sum_{j<4} K_j S_j^d` — an
  exponential polynomial in `d` of degree 36, expanding to 4^9 = 262144
  exponential terms, so `S_box = Sum_c T_c * Sum_{d<b} G^{d^2} R_c^d` is 262144
  quadratic sums sharing the same `G = base^q`. The order probe rules out
  base collapse; the remaining structure to exploit is (i) a fast algorithm
  for one quadratic sum in `F_{2^131}` (classical Gauss-sum theory does not
  apply directly — the phase is multiplicative, not an additive character),
  (ii) evaluating the 262144 shared-`G` sums jointly (generating-function /
  subgroup-Fourier structure of the `R_c` values), or (iii) a digit DP over
  the higher digits once the radix axis is handled. A small-`b` structural
  experiment (Sage/Rust, `b ~ 2^8`) should search for (i)/(ii) before any
  large-`b` implementation.
- **2026-12-23 (exponential-polynomial structure of the hub sum, derived +
  to be measured):** the star evaluator's hub sum `Σ_d contribution(d)` has a
  hidden exponential-polynomial structure that the current evaluator does not
  exploit.  Derivation (from the packed-term exponent forms): with the hub
  (digit) axis fixed to `d`, every leaf connected component's per-state
  contribution is `Π_rho base_rho^{e_rho(state,d)−e_rho(baseline_d)}`.  The
  hub self-quadratic, hub-linear and hub–length1 cross terms appear identically
  in `state` and `baseline_d` and cancel; the only `d`-dependent exponent term
  is the component–hub cross term `q[axis][hub]·(low+y)·d`, which is **linear
  in `d`**.  Hence each per-state contribution is `K_state·R_state^d` and each
  component sum is `L_comp(d)=Σ_states K·R^d` — an exponential polynomial in
  `d`.  Likewise the huge linear-only quotient axis's geometric-series ratio is
  `ratio(d)=ratio_0·W^d` (a geometric progression in `d`), so its closed-form
  contribution is `O(1)` per `d` after precomputation.  **Consequence:** the
  hub sum can be evaluated by precomputing the per-state `(K,R)` pairs once
  (two component evaluations per state) and then iterating `d` with `O(1)` work
  per (component, state) — instead of re-enumerating every component (≈146
  field power-computations per state) for every hub value.  This cuts the
  per-hub-value cost by ~4 orders of magnitude and extends the servable
  digit-axis hub length from ~2^20 to ~2^29 for the order/log bisection's
  `N < b` regime.  **Limit:** it does not remove the radix-axis wall — the
  ell>=1 boxes at real scale are `hub-none` (multiple large coupled radix
  axes), so the multi-dimensional quadratic sum still needs a transfer-matrix /
  digit-DP.  Next: land the per-state contribution helper + a structure check,
  then the full factored hub-sum evaluator validated against the star evaluator.
- **2026-12-23 (quadratic-sum fast-evaluation study: all closed forms
  resisted; chunked streaming evaluator landed and validated):** the
  research subagent closed every candidate closed-form route for the
  radix-axis sum `S(G,H,B) = Sum_{z in [0,B)} G^(z^2) H^z` in `F_{2^131}`,
  `B = b = 2^34+1`:
  (a) **char-2 quadratic/Weil/Kloosterman sums do not apply.** Full-field
  char-2 quadratic sums `S(f) = Sum_x (-1)^Tr f(x)` collapse to
  `epsilon * 2^((n+l(f))/2)` (Carlitz; Coulter; Hou; Fitzgerald-Yucas; FFA
  2006/2012), and the full-period multiplicative analogue collapses too
  (verified in the `F_{2^10}` analogue: `Sum_{w in Z/M} A^(w^2) = 1` and
  `Sum_z A^(z^2+cz) = A^(-c^2/4)` exactly, for `M = 1023 = 3*11*31`).
  But these are full-period additive-character sums; our sum is a
  multiplicative-character sum over an integer interval — a different
  object. Partial/incomplete Gauss sums (Vinogradov, Burgess; arXiv
  1002.0670; Glasgow Math. J. 34 (1992)) have bounds only, no closed forms
  and no sublinear exact evaluation. The x2-orbit/Poisson-trace trick fails:
  the interval factor scales as Frobenius `2^k` under doubling but the chirp
  `C(xi) = g^(-(c+a^-1 xi)^2/(4a))` scales as `4^k`, so
  `W(2^k xi) = phase * U(xi)^(2^k)` only at `k=1` (verified term-by-term).
  Kloosterman/Saleie structure (a `1/z` pole) is absent.
  (b) **no structure in `z^2` over `[0,b)` beyond convexity.**
  `(2^34)^2 = 2^68 < M = 2^131-1`: no modular reduction occurs, the
  exponents are `b` distinct integer squares, no collisions, no 2-adic
  carries. `ord(2 mod M) = 131` (prime); `gcd(b, M) = 1`. The only
  structure is the constant second difference `t_{z+1}/t_z = G^(2z+1) H` —
  a hypergeometric term with q-ratio.
  (c) **bounded-state transfer matrix resists; the kernel is infinite.**
  The carry state is ~`2^68` (cross-term `2*Sum_{j<k} z_j z_k 2^(j+k)`),
  no polynomial-size carry (`M` odd => no 2-adic simplification). Kernel
  argument (verified by probe, levels 1-9 and in the real field through
  `k=34`): the level-`k` decimated subsequence is the same family with
  bases `(G^(4^k), G^(e_k) H^(2^k))`, `e_k = 2^(k+1) * (prefix bits < 2^k)`;
  `M` odd => `2^(k+1)` invertible => the `2^k` values are distinct mod `M`.
  So the sequence has an infinite kernel => no finite-dimensional linear
  representation, no automatic-summation (Bell-Coons) shortcut.
  (d) **CRT splits of the radix preserve total work.** Correction:
  `b = 2^34+1 = 5 * 137 * 953 * 26317` (four prime factors; the earlier
  note "3435973837" is itself `137*953*26317`). Splitting `z = f*i + r`
  gives `f` sub-sums of length `b/f` with bases `(G^(f^2), G^(2fr) H^f)`
  (verified); the full mixed-radix CRT gives a 4-dimensional product box
  with complete K4 coupling (all 6 digit pairs carry cross terms) — worst
  case for connected-component factorization. The CRT of the exponent ring
  (`M = 263*N`) factorizes the full-period sum into two closed-form phases
  but the interval `[0,b)` is a slanted region in the `263 x N` grid.
  **Strongest route found: the chunked streaming evaluator** (landed as
  Rust commit `9b843d9f56`, branch `opencode/ecdlp-l12-rust-20261215`):
  the hypergeometric recurrence `t_{z+1} = t_z * R_z`, `R_{z+1} = R_z * G^2`
  with `R_z = G^(2z+1) H` costs two field multiplications per term instead
  of the two `ctx.pow` exponentiations (~400 field ops/term) of the
  brute-force reference. Chunks are seeded independently (two `ctx.pow`
  calls) and combined by field addition (the sum is a plain XOR-sum).
  Validation (deg_8 field): streaming == brute force at `b in {1,2,3,17,257}`;
  chunked == brute force at `b=97` with chunk counts `{2,3,5,7,8,97,128}`
  (non-divisor counts exercise re-seeding at arbitrary offsets); degenerate
  boundaries; Frobenius conjugate audit `S(G^2,H^2,b) = S(G,H,b)^2`.
  Measured throughput on the real `F_{2^131}` (2^20 terms, under load):
  61-119 ns/term => ~1000-2000 s per radix sum single-threaded, meeting
  the `<10^4 s` per-axis acceptance target with 5-10x margin; the
  344-packed-term `ell=1` box is ~5600-11000 s on 64 threads (borderline
  for the `10^4 s` box target; a PCLMULQDQ-tightened 3-limb mul kernel
  (~40-60 ns/mul) closes the gap if needed). Acceptance (ii)-(iv) of the
  research report remain: chunk consistency at large `b` (re-seed
  cross-check), the 131-fold Frobenius audit at the real scale, and the
  `b = M` boundary closed-form check `S = A^(-c^2/4)` (the one length where
  a closed form exists).
  **Lean mirror (same day):** `certified/ECSolve/QuadraticSum.lean`
  formalizes the obstruction content: `radixSum_parity` (the parity
  recursion identity), `no_fold` (no modular reduction over the radix),
  `cross_term_formula`/`cross_term_nonzero_mod` (the explicit nonzero
  cross term `2^(j+1) z + 2^(2j)`, magnitude up to ~`2^68` — the per-bit
  digit-DP obstruction), and `beta_injective`/`parity_no_collapse` (the
  kernel argument: distinct parity paths give distinct subproblem
  parameters below the group order `263*N`, so the recursion tree has `2^k`
  distinct subproblems at level `k` — no memoization collapse).
- **2026-12-23 (factored ell=1 evaluator landed; general multi-radix gap
  identified):** the factored ell=1 digit-box evaluator is implemented and
  validated on the REAL coefficients (commit `075d5439d8` + chunked
  `7a0e89e603`, branch `opencode/ecdlp-l12-rust-20261215`).  Structure: the
  non-hub axes of an ell=1 box split into connected components coupled only
  to the radix hub (real structure: 9 length-4 leaf singletons + a coupled
  length-2 pair + the huge linear-only quotient axis); given the hub value z
  the components are independent, so each packed term's box sum is
  `sum_{z<b} hub_c hub_g^{z^2} hub_h^z prod_C L_C(z)` with O(1) field work
  per hub value per component (enumerated components stream the per-axis
  ratios; the huge linear-only component uses the geometric closed form
  `(1 + A U^z)/(1 + B V^z)`).  Rational exponents (25/146 forms, non-integral
  self-quad) use the mod-order interpretation `base^{n/d} := base^{n d^{-1}
  mod (2^m-1)}`.  Validated: synthetic term vs factorized reference +
  brute force (131072 points); real-term truncated cross-check (65536
  points, 11 components extracted, every denominator invertible mod
  2^131-1); chunk-consistency.  Measured (F_{2^131}): inv = 3.5 us, mul =
  29 ns; ~4.86 us/hub value (synthetic, inverse-dominated) => ~1,300 s per
  term on 64 threads (real ~3,300 s).  **General gap:** the bisection
  evaluates S(N) at ARBITRARY N, whose top box has ell full radix axes plus a
  top digit axis of length d_ell > 1 (e.g. N = 2^40+1 gives digit-1 = 63;
  component volume 63*4^9 >> the enumeration cap).  The current evaluator
  handles only the N=b+1 case (top digit fixed) + small components; the full
  recovery path needs the general multi-radix treatment (top digit as a second
  hub-like axis, O(b*L) per box, or a reformulation).  Speedup levers for
  when it lands: batch inversion (~2.2x), PCLMULQDQ mul kernel (~3x).
- **2026-12-23 (batch inversion landed; Lean mirror of the ell=1 factorization):** the ell=1 evaluator's per-hub-value cost was inverse-dominated (Fermat `inv` = 3.5 us on F_{2^131} vs 29 ns `mul`; the huge linear-only component's geometric closed form `(1 + A U^z)/(1 + B V^z)` inverts one denominator per hub value).  Montgomery batch inversion (commit `a92befbfb9`): process the hub slice in blocks of 2^20 values, stream pass 1 storing the non-huge term part and every huge-axis numerator/denominator, invert each denominator column with ONE Fermat inverse plus ~2 muls per value (prefix/suffix product trick), combine in pass 2; zeros go through the R = 1 edge (len mod 2 in char 2).  Measured 3.3x: 4.86 -> 1.46 us per hub value; the real 11-component term is ~980 s on 64 threads, so the full 344-term ell=1 box is ~3.9 days on 64 threads (was ~13).  The batch combine initially dropped the "+1" numerator; the synthetic-vs-reference test caught it immediately.  Lean mirror (commit `b46b9f6`, audit PASS 524 modules, axioms clean): `ECSolve/Ell1Boxes.lean` proves the shift identity (`x_i = low_i + y_i` decomposes the exponent form with `c' = c0 + sum lin_i low_i + sum q_ij low_i low_j` and `a'_k = lin_k + sum_i (q_ki + q_ik) low_i`, in any commutative ring) and the Montgomery identity `prefix(k) * suffix(k) * total^{-1} = (v_k)^{-1}`; `QuadraticSum.lean` gains the streaming telescoping identity `prod_{j<z} (G^(2j+1) H) = G^(z^2) H^z`.
- **2026-12-23 (general multi-radix structure resolved; feasibility wall quantified;
  sub-volume algorithm is the recovery blocker):** the research study
  (`ell_ge1_findings_report.md`) settled the digit-axis structure: the ell+1
  digit axes form a **clique** under the coupling graph (every pair coupled;
  ell=1 -> q[0][1] in 34 forms; ell=3 -> all 6 pairs; 8/8 packed terms, both
  shifts), with **strong Toeplitz** cross-coupling (depends only on |i-j|,
  identical fingerprints per distance) but *shifted* self-quadratic diagonal
  entries and non-periodic ranges — no DFT diagonalization, no shared bases,
  no low-rank structure.  The ell-dimensional radix sum is a genuinely
  coupled multi-dimensional quadratic exponential sum; no product-of-1-D-sums
  decomposition exists.  **Design (strongest exact route, no closed form,
  honoring the Lean kernel obstruction):** a multi-axis factored evaluator
  treating all ell+1 digit axes as streaming summation axes (self-quadratic
  via the hypergeometric recurrence, bilinear digit-digit couplings as
  per-axis linear states), leaves as connected components.  Cost/term:
  ell=1 -> O(b*L); ell=2 -> O(b^2*L); ell=3 -> O(b^3*L).  **Feasibility
  wall:** cost/term ~ b^ell*L (digit-tuple product; leaves O(1)/tuple), so a
  bisection query of size M costs ~344*M; the log bisection visits ~131
  midpoints over [0, 2^131) and queries with M > ~2^44 (the top ~87 bits,
  including the first query at ~2^130) are unservable by nested streaming.
  Pohlig-Hellman (263*N, both prime) makes log mod 263 cheap but log mod N
  still needs ~124 arbitrary-N queries; route-(b) is a degree-budget
  optimization within the box-sum framework, not a substitute.  The
  sub-volume exact algorithm for the coupled multi-dim sum (open avenue:
  bounded-state transfer matrix in the difference variables for the
  strong-Toeplitz coupling; ruled out only for the single-axis case by the
  Lean kernel argument) is the load-bearing recovery blocker; a research
  probe is underway (structure verification + candidate algorithms +
  deg_8/b=97 prototype).  Also landed this cycle: the Enum-component
  nested-Horner optimization (commit `b4066fb2e5`, 8 -> 3 muls per
  length-4 leaf factor, real-term cross-check PASSED 558.91 s; full real
  ell=1 box ~3.9 -> ~2 days on 64 threads).
- **2026-12-23 (feasible-regime oracle wiring complete; char-2 geometric
  closed form mirrored):** `FactorizedRealPrefixOracle::prefix` now dispatches
  per digit-box structure (commit `b4a7668cdf`): ell=1 boxes go through the
  two-hub factored evaluator (public entry `ell1x_packed_box_sum_f2m`, valid
  while the digit length fits the inner cap 2^20); ell>=2 boxes panic with the
  explicit general multi-radix blocker message; ell=0 boxes keep the star
  evaluator (the verified N=1/N=2 paths untouched).  The dispatch assumption
  (ell=1 box terms have axis layout [b, len_ell, leaves...]) is checked
  structurally on the real provider (N=b+1 and N=2b+2).  Boxfactor group
  20/20, profile_provider 17/17.  Queries whose top box is ell=0 or ell=1
  with L <= 2^20 are now servable end-to-end; the remaining wall is the
  sub-volume algorithm for the top ~87 bisection bits.  Lean mirror: the
  char-2 geometric closed form behind the huge components,
  `geom_sum_char2_ne_one` / `geom_sum_char2_one` in `Ell1Boxes.lean` (commit
  `73517d2`, audit PASS 524 modules 347.6 s, axioms clean).
- **2026-12-23 (term-level parallelism; full-box acceptance run launched):** the
  oracle's two-hub (ell=1) branch now evaluates the box's packed terms in
  parallel (work-stealing `thread::scope` + atomic counter + channel, the same
  pattern as the existing parallel evaluator; the box sum is a plain XOR-sum)
  via `ell1x_box_terms_parallel_sum_f2m`; `FactorizedRealPrefixOracle` gained a
  `max_threads` field.  A full real ell=1 box drops from ~347 days
  single-threaded to ~2 days on 64 threads.  The acceptance artifact for "one
  ell>=1 real digit box" — S_0(b+1) and S_-e2(b+1) through the oracle (the
  first end-to-end real-coefficient two-hub run) — is launched as the durable
  job `exp-durable-ell1-box-accept.service` (log
  /tmp/opencode/ell1-box-accept.log, ~2 days per shift; the real 11-component
  term is ~2x the synthetic per-pair cost).  The two-hub evaluator at digit
  length 1 (the N=b+1 acceptance shape) is pinned by brute-force ground truth
  (volume 256, factored + parallel); Boxfactor group 22/22.  Rust commit
  `52dd633014`, gate OK, pushed.
