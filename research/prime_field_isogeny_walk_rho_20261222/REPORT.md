# ISOGENY-WALK-RHO-20261222 — Small-Degree Vélu Isogeny Transport in Prime-Order Pollard Rho

**Verdict: Null retained (negative result) — falsifier NOT triggered [pcc:unverified].**

## Summary
- Earlier automorphism-rho studies (`#3171`, `#3358`, `#3362`, `#3364`, `#3367`, `#3368`) reported exact $\sqrt{|\mathrm{Aut}(E)|}$ step reductions on special curves ($j=0$: $\mu_6$, $j=1728$: $\mu_4$) [pcc:unverified]. Generic ordinary curves have $|\mathrm{Aut}(E)| = 2$ ($\{\pm 1\}$).
- This study tests whether small-degree rational Vélu $\ell$-isogeny transport $\varphi: E \to E' = E/\langle T \rangle$ ($\ell \in \{2, 3\}$, cofactor $\ell \mid \#E(\mathbb{F}_p)$) on ordinary $j \notin \{0, 1728\}$ prime-order subgroup curves yields any collision-class equivalence or constant-factor speedup over `cyclefree_pollard_rho` ($W=16$, negation equivalence) [pcc:unverified].
- Across **9,600 / 9,600 verified blind solves** (`100.0%` `[x]G == Q`, 8 curves across 16–22 bits, $\ell \in \{2, 3\}$, Stream A + independent Stream A', `n = 200` solves/cell) [pcc:unverified]:
  - **`rho_velu_transport_only`** (one-time transport to $E'$) is indistinguishable from baseline at 20–22 bits: **`1.0030x`** steps (95% CI `[0.9588, 1.0493]`) and **`1.0003x`** wall-clock `ns/solve` (95% CI `[0.9640, 1.0380]`) [pcc:unverified].
  - **`rho_iso_dual_walk`** (alternating $E + E'$ walks with cross-curve $\varphi$ mapping into a shared $E'$ DP table, full Vélu cost charged) is **strictly worse** at 20–22 bits: **`1.3882x`** steps (95% CI `[1.3340, 1.4446]`), **`2.1507x`** field multiplications (95% CI `[2.0667, 2.2381]`), and **`1.6884x`** wall-clock `ns/solve` (95% CI `[1.6353, 1.7433]`) [pcc:unverified].

## Frozen Falsifier Check
- **Threshold:** `rho_iso_dual_walk` or `rho_velu_transport_only` achieves `< 0.90x` pooled `steps` AND `< 0.95x` pooled wall-clock `ns/solve` vs `rho_neg_single` at 20–22 bits (upper 95% CI `< 0.99`) with `100%` `[x]G == Q`.
- **Outcome:** `falsifier_triggered = false` (`null_retained_negative`) [pcc:unverified].

## Pooled 20–22 Bit Results (`n = 1,600` paired solves)

| Arm | Mean Steps | Steps Ratio (95% CI) | Mean Wall ns | Wall Ratio (95% CI) | Mean Field Muls | Muls Ratio (95% CI) | Mean Vélu Evals | `[x]G==Q` [pcc:unverified] |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `rho_neg_single` | 3,214.19 [pcc:unverified] | 1.0000x | 977,831.09 [pcc:unverified] | 1.0000x | 49,691.43 [pcc:unverified] | 1.0000x | 0.00 | 100% [pcc:unverified] |
| `rho_velu_transport_only` | 3,231.43 [pcc:unverified] | 1.0030x [0.9588, 1.0493] [pcc:unverified] | 982,836.99 [pcc:unverified] | 1.0003x [0.9640, 1.0380] [pcc:unverified] | 49,995.86 [pcc:unverified] | 1.0043x [0.9601, 1.0505] [pcc:unverified] | 2.00 [pcc:unverified] | 100% [pcc:unverified] |
| `rho_iso_dual_walk` | 4,385.94 [pcc:unverified] | 1.3882x [1.3340, 1.4446] [pcc:unverified] | 1,616,329.04 [pcc:unverified] | 1.6884x [1.6353, 1.7433] [pcc:unverified] | 105,061.02 [pcc:unverified] | 2.1507x [2.0667, 2.2381] [pcc:unverified] | 2,128.08 [pcc:unverified] | 100% [pcc:unverified] |

## Per-Bit-Size Breakdown (16–22 Bits, `n = 800` paired solves/row)

| Bits | `rho_neg_single` steps | `rho_velu_transport_only` steps ratio (95% CI) | `rho_velu_transport_only` wall ratio (95% CI) | `rho_iso_dual_walk` steps ratio (95% CI) | `rho_iso_dual_walk` wall ratio (95% CI) | `rho_iso_dual_walk` muls ratio |
| --- | --- | --- | --- | --- | --- | --- |
| 16 | 336.14 [pcc:unverified] | 0.9910x [0.9369, 1.0483] [pcc:unverified] | 1.0085x [0.9805, 1.0373] [pcc:unverified] | 1.3464x [1.2849, 1.4109] [pcc:unverified] | 1.8239x [1.7863, 1.8622] [pcc:unverified] | 2.0965x [pcc:unverified] |
| 18 | 743.51 [pcc:unverified] | 1.0103x [0.9515, 1.0726] [pcc:unverified] | 1.0162x [0.9792, 1.0547] [pcc:unverified] | 1.4110x [1.3416, 1.4841] [pcc:unverified] | 1.8101x [1.7571, 1.8648] [pcc:unverified] | 2.1911x [pcc:unverified] |
| 20 | 1,850.51 [pcc:unverified] | 0.9947x [0.9338, 1.0595] [pcc:unverified] | 0.9964x [0.9486, 1.0466] [pcc:unverified] | 1.3765x [1.3020, 1.4552] [pcc:unverified] | 1.7062x [1.6355, 1.7800] [pcc:unverified] | 2.1334x [pcc:unverified] |
| 22 | 4,577.87 [pcc:unverified] | 1.0114x [0.9484, 1.0787] [pcc:unverified] | 1.0043x [0.9503, 1.0614] [pcc:unverified] | 1.4000x [1.3223, 1.4823] [pcc:unverified] | 1.6708x [1.5926, 1.7528] [pcc:unverified] | 2.1681x [pcc:unverified] |

## Interpretation & Mechanism
- **Isomorphism preserves collision classes:** Restricted to the prime-order subgroup $E(\mathbb{F}_p)[r]$ with $\gcd(\ell, r) = 1$, a Vélu $\ell$-isogeny $\varphi: E \to E'$ is a group isomorphism. It preserves negation and exact point equality, so transporting $(G, Q) \mapsto (\varphi(G), \varphi(Q))$ cannot shrink the effective search space below $r / 2$.
- **Why `rho_iso_dual_walk` takes `~1.39x` more steps [pcc:unverified]:** In addition to paying a full Vélu evaluation on every $E$-step (`~2,128` evals/solve at 20–22 bits, pushing field multiplications to `2.15x` [pcc:unverified]), the independent transition rules on $E$ and $E'$ prevent non-distinguished trail merging across the two curves.
- **Stream consistency:** Both independent streams (`stream_a` and `stream_a_prime`) reproduce the same pattern across all 8 curves and both degrees $\ell \in \{2, 3\}$ [pcc:unverified].

## Lean 4 Formalization (`lean/IsogenyWalkRho.lean`)
Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only: `propext`, `Quot.sound`). Establishes 10 named theorems [pcc:unverified]:
1. `hom_preserves_smul` — `φ (smul x P) = smul x (φ P)` (`propext`).
2. `hom_preserves_neg` — `φ (-P) = -(φ P)` (no axioms).
3. `inj_hom_preserves_dlp` — `smul x G = Q ↔ smul x (φ G) = φ Q` (`propext`).
4. `inj_hom_preserves_collision` — `φ P₁ = φ P₂ ↔ P₁ = P₂` (no axioms).
5. `inj_hom_preserves_neg_collision` — negation-quotiented collision equivalence (no axioms).
6. `inj_hom_preserves_nodup` — `(xs.map φ).Nodup ↔ xs.Nodup` (`propext`, `Quot.sound`).
7. `map_preserves_walk_length` — `(xs.map φ).length = xs.length` (`propext`).
8. `cross_curve_collision_equiv` — `φ P = Q' ↔ P = ψ Q'` (no axioms).
9. `velu_step_overhead_strict` — strict multiplication overhead for `velu_cost > 0` (`propext`, `Quot.sound`).
10. `bijection_preserves_collision_free_count` — preserved `Nodup` and length (`propext`, `Quot.sound`).

## Artifacts & Reproducibility
- Raw measurements: `results/measurements.json`
- Rust harness (`#![forbid(unsafe_code)]`, zero deps): `native/`
- Lean 4 proof (zero deps, `0 sorry`): `lean/IsogenyWalkRho.lean`
- Frozen protocol: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json` (unchanged after Commit 1)
- Claim discipline: zero `PCC-*` IDs minted; all empirical figures tagged `[pcc:unverified]`.
