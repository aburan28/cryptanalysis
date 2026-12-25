# CORE_STATUS.md — the finite-field core of the genus-4 (2,2,2,2)-isogeny walk

Directory: `hyperiso/impl_fq/core/` (pure Python 3 + optional numpy for the [C] tests only).
All 33 tests in `tests.py` PASS (`python3 tests.py`, ~37 s).  Conventions per
IMPLEMENTATION_MANIFEST Sec. 7 / impl_m5/RESULTS.md Sec. 0: bit i / base-4 digit i =
coordinate i (LSB); Theta[a;b] with a = alpha/2 and b LIFTED (level 4: b4 in (Z/4)^4,
b = b4/2 not reduced); no itertools.product indices anywhere (MSB trap).

## Modules

| module | contents |
|---|---|
| `field.py` | F_{q^2} = F_q[i]/(i^2+1), prime q ≡ 3 mod 4: Fq2 class (add/sub/mul/div/pow/conj/norm), Tonelli–Shanks sqrt, `all_roots4` (0/1/4 roots), `is_fourth_power` (Euler-type exponentiation), canonical mu_4 generator `i`, canonical mu_8 generator `zeta8` (deterministic in q) |
| `theta_maps.py` | index codec (bit/base-4, `add4`, lifts), V16 (16x16 canonical) <-> Vfull (16x256 lifted) <-> Q (256); **(D2)** `Q_from_V16`, **(D1)** `Vfull_from_Q`; lift rule; parity/vanishing bookkeeping; Hadamard H16 |
| `step.py` | standard-kernel step: `a_from_V16`, **(DUP)** `dup_Vp2`/`dup_col0`, level-2 `hadamard_b2`, **(M)** `M_block` (impl_m5's optional vacuous phase included), `make_anchors`, `resolve_anchors`, `step_standard` (Q -> V -> DUP/M -> 16 anchors -> V' -> Q'), `check_step_consistency` (M² = D·DUP, integration diagnostic) |
| `schottky.py` | the 24 CKS coset characteristics (transcribed from impl_m3/schottky_c.py), pi_i products, Igusa `J_of`, `is_jacobian`, Mumford–Poor vanishing report |
| `riemann.py` | C-R eq. (3) checker at level 4, z=0: `S_chi`, instance generation (impl_m3 scheme, ~50 random + fixed set), `checker` -> violations + normalized energy |
| `thomae.py` | START data: the branch-point dictionary (transcribed from theory_t1/dictionary_g4.py: q_i, p_i, U_eta, coord, vanishing thirds), `thomae_table` (partition -> (alpha,beta) + exact W = V(S)V(S^c) + vanishing flag), level-2 cross forms (`D_cross`, `delta_total`) |
| `structure.py` | Sp_8(Z) structure changes: S / T_B / D_L rules with EXACT Z/8 kappa exponents (zeta8 in F_{q^2}), the 14 BFS generators (t2_bfs.py verbatim, incl. its D_swap12 ≡ D_swap01 duplicate), Lagrangian enumeration + BFS (all 2295 kernels, words <= 10, published histogram reproduced), state action `apply_state_word` / `apply_composed_state` / `invert_word`, `kernel_word` |
| `tests.py` | 33 tests, PASS/FAIL per test |

## Validated EXACTLY (zero deviation, in F_{q^2}; q in {3,7,11,19,43,127})

- **Field**: axioms, Frobenius (x^q = conj), sqrt/fourth-root round trips, 4th-root
  counts = |G|/4+1 theory, every element of F_q is a 4th power in F_{q^2}, zeta8 order 8.
- **(D1)/(D2)**: `D1(D2(V16)) = V16` on ALL random 16x16 arrays (pure linear algebra,
  exactly as the manifest requires); D1 output always lift-consistent; discriminative
  control (non-consistent arrays fail).
- **(DUP)@betap=0 == (1/16)H(Ha)^2**: the demanded identity between the two
  implementations, on random a, several q — exact.
- **(M) phase vacuousness**: phase/no-phase agree exactly on odd-vanishing states.
- **Anchors**: construction, per-block sign structure (flipping anchor al flips exactly
  row al), rejection of mismatched anchor squares, determinism.
- **Riemann checker**: constant states and mod-2-character states Q[k] = c(-1)^{u.(k mod 2)}
  satisfy ALL instances identically (pure algebra, includes non-trivial chi); targeted
  corruption is guaranteed-detected; instances well-formed and deterministic.
- **Thomae dictionary**: U = {1,3,5,7,inf}; property (5) for all 256 even-subset classes;
  census 126/10/120; the published 10 vanishing characteristics; first-kind
  T_fin(eps) = {2k-1/2k}; and the exact identity W(eps)·D(eps) = (-1)^inv·Delta_total
  (ties Guardia's V(S)V(S^c) to impl_m3's level-2 form) on random branch points.
- **Structure**: 2295 Lagrangians; BFS coverage 2295/2295, max word 10, histogram
  {0:1,1:1,2:10,3:56,4:182,5:426,6:642,7:630,8:318,9:28,10:1} (matches impl_m4), K1
  word = [S]; all 14 remaps are parity-preserving bijections; kappa(S, first-kind) = 1
  with (delta;0) -> (0;delta) (the T3 anchor); kappa(S) census 82(+1)/54(-1) on even m
  (matches impl_m4); Gamma(2,4)/Dartois Rem 18 reconciliation (diagonal
  zeta8^{-<d|Bd>} on the first-kind block for B = 2(E12+E21), 4E11, 2(E13+E31)+4E22);
  F_{T_B}∘F_{T_-B} = id and F_{D_L}∘F_{D_{L^-1}} = id on all states; F_S∘F_S = id on the
  even support; sequential == composed word action; word-then-inverse = identity.

## Semantic cross-validation over C ([C] tests, numpy; formula TRANSCRIPTION only)

Direct theta-series ground truth, impl_m3/impl_m5 conventions: **D1/D2 4.4e-16,
(DUP)/(M) 1.3e-15, full step Q -> Q' 9.3e-16** (impl_m5 validated the same pipeline to
4.5e-15).  These pin every index/phase/lift convention of the port; they are NOT
validations over F_q.

## NOT validated here (awaits integration: walk driver, sign solver, reconstruction)

- (DUP)/(M)/J semantics on genuine ppav states OVER F_{q^2} (no such states exist
  standalone; validated over C only — see above).
- The START sign solver (126 per-partition signs s_S; magnitudes/W are done, `thomae.py`);
  the 16 anchor signs per step (10 of 15 free, Dartois Rem 18) — constraints available
  via `riemann.checker`.
- mu_8-rationality of the 15 relative structure-change multipliers over the base field
  (quadratic-twist bookkeeping); the level-4 action of structure words (impl_m4 step 8
  uses the level-(2,2) action here + D1/D2; flagged OPEN there remains the direct level-4
  formulation).
- Igusa J = 0 as the Jacobian test on real walk states; the Prym negative control;
  Frobenius/descent bookkeeping; HPS reconstruction.

## Findings / corrections issued during this port

1. **riemann_check.py sign bug (upstream)**: its character sign
   `(-1)^{sum t_k chi_k}` is identically +1 for t in {0,2}^4 — only the TRIVIAL
   character was ever tested (its 8.9e-16 result stands for chi = 0).  The correct
   chi(t) = (-1)^{<t/2,chi>} was re-validated over C here (45-digit mpmath, same
   random-instance scheme): max rel dev 2.3e-31 over 38 non-degenerate instances.
   `riemann.py` implements the correct sign.
2. **kappa(S) on odd characteristics is empirically undetermined** (odd constants
   vanish; impl_m4's tables cover only even m).  Our closed form extends it with
   F_S∘F_S = -1 on the odd support (+1 on even) — documented convention, invisible on
   genuine states (odd entries are 0) and unable to leak into even entries (remaps
   preserve parity).
3. t2_bfs.py's generator list carries D_swap12 = D_swap01's matrix (duplicate);
   transcribed verbatim to reproduce the validated histogram.
4. Over F_{q^2} the Riemann test is exact equality; `checker` reports
   max_rel_deviation 0.0/1.0 plus per-instance normalized energies (lhs-rhs)/lhs.

## Conductor

`conductor_check_conflicts` was called before editing (scopes: write-exclusive on
`impl_fq/core/`, read-shared on `hyperiso/`) but the server answered 401 unauthenticated;
no conflict data was available.  Only `impl_fq/core/` was created/touched.
