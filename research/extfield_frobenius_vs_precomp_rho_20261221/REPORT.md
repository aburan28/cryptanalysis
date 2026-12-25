# Report: Extension-Field ($\mathbb{F}_{p^2}$ and $\mathbb{F}_{p^3}$) Frobenius-Orbit Index Calculus vs Equal-Memory Precomputed Rho

**Study ID:** `extfield_frobenius_vs_precomp_rho_20261221`
**Rank / Source:** Rank 4 from the IC Bottleneck Review (PR #3040)
**Date:** `2026-12-25`
**Protocol freeze commit:** `ca4f4bf574210193bdcc24b9cc8562b4e71ca928`
**Artifact:** `research/extfield_frobenius_vs_precomp_rho_20261221/results-ladder.jsonl` (120 curve-arm records, 58 KiB, 12,000 verified target solves, 0 censored) `[pcc:unverified]`
**Bit-exact replay digest (`REPLAY_SHA256`):** `2c6bd1a73fa09bfe92989513a40a568f06dd61f4086d8cb1a1eb90160a25dd9b` `[pcc:unverified]`

---

## 1. Executive Summary

We implemented and executed a standalone Rust experiment ([extfield_frobenius_vs_precomp_rho.rs](file:///Users/adamburan/cryptanalysis-worktrees/extfield-frobenius-vs-precomp-rho-20261221/suite/examples/extfield_frobenius_vs_precomp_rho.rs)) comparing five ECDLP solvers over trace-zero prime-order subgroups $G \subset E(\mathbb{F}_{p^2})$ and $G \subset E(\mathbb{F}_{p^3})$ ($\ell \in [2^9, 2^{16})$, $\gcd(\ell, \#E(\mathbb{F}_p)) = 1$, $W_{\mathrm{fix}} = E(\mathbb{F}_p)$ rank 0 in $G$) under one uniform base-field $\mathbb{F}_p$ operation ledger (`total_fp_ops = M + S + A + I`) across cold ($K = 1$) and amortized multi-target ($K \in \{10, 100\}$) workloads `[pcc:unverified]`:

1. **Structural collapse on $\mathbb{F}_{p^2}$ trace-zero subgroups (`IC_frob` vs `IC_raw`):** On $E/\mathbb{F}_p$ over $\mathbb{F}_{p^2}$ with $\gcd(\ell, \#E(\mathbb{F}_p)) = 1$, Frobenius acts as $\pi|_G = -1$ ($t_\pi = \ell - 1$), so $\langle \pi, -1 \rangle = \langle -1 \rangle$ has order 2. `IC_frob` yields zero factor-base or memory reduction over negation-folded `IC_raw` and incurs $+5.2\%$ to $+7.9\%$ canonicalization overhead at `fp2_b16` (`1.079 [1.075, 1.081]` at $K=1$; `1.052 [1.052, 1.053]` at $K=100$) `[pcc:unverified]`.
2. **Component reduction on $\mathbb{F}_{p^3}$ trace-zero subgroups (`IC_frob` vs `IC_raw`):** On $E/\mathbb{F}_p$ over $\mathbb{F}_{p^3}$, $\pi|_G = [t_\pi]$ with $t_\pi^2 + t_\pi + 1 \equiv 0 \pmod \ell$, so $\langle \pi, -1 \rangle \cong C_6$ has order 6. At `fp3_b16`, `IC_frob` reduces factor-base size from 53 to 18 ($2.94\times$), peak table entries from 2,750 to 1,052 ($2.61\times$), cold $\mathbb{F}_p$ ops by $2.19\times$ (`0.456 [0.363, 0.537]`), and amortized $K=100$ ops by $1.45\times$ (`0.692 [0.667, 0.705]`) `[pcc:unverified]`.
3. **Cold vs amortized comparison against cold `RHO_pi`:** At `b16`, cold ($K = 1$) `IC_frob` costs more than cold `RHO_pi` (`4.131 [2.582, 9.707]` on `fp2_b16`; `3.832 [2.343, 9.261]` on `fp3_b16`) because $O(\ell^{2/3})$ table setup exceeds $O(\ell^{1/2})$ rho. Amortized over $K = 100$ targets, `IC_frob` uses $11.9\times$ fewer ops than cold `RHO_pi` on `fp2_b16` (`0.084 [0.074, 0.101]`) and $14.3\times$ fewer ops on `fp3_b16` (`0.070 [0.065, 0.082]`) `[pcc:unverified]`.
4. **Equal-memory head-to-head against Bernstein--Lange `RHO_precomp` ($W = \mathrm{peak\_entries}(\mathrm{IC\_frob})$):** When `RHO_precomp` is given exact peak-memory parity with `IC_frob`, **`IC_frob` is dominated on $\mathbb{F}_{p^3}$ across all $K \in \{1, 10, 100\}$** and is **inconclusive / tied on $\mathbb{F}_{p^2}$** `[pcc:unverified]`. At `fp3_b16` ($W = 1{,}052$), `IC_frob / RHO_precomp` is `1.392 [1.330, 1.426]` at $K=1$, `1.330 [1.274, 1.368]` at $K=10$, and `1.144 [1.085, 1.197]` at $K=100$ `[pcc:unverified]`.
5. **Narrow-base 1LP merging (`IC_frob_1lp`):** At `b16`, `IC_frob_1lp` reduces peak table memory by $35\%$ to $36\%$ and cold ops by $20\%$ vs `IC_frob`, while remaining slower than equal-memory `RHO_precomp` on $\mathbb{F}_{p^3}$ (`167,332` vs `151,819` ops at $K=1$; `5,784` vs `4,849` ops at $K=100$) `[pcc:unverified]`.

---

## 2. Verification and Unit Tests

All 6 unit tests pass in release mode (`cargo test --release --manifest-path suite/Cargo.toml --example extfield_frobenius_vs_precomp_rho`, 0.00s) `[pcc:unverified]`:
- `test_fp2_field_and_frobenius_identities`: verifies $\pi^2 = \mathrm{id}$, ring homomorphism, inversion, and square roots in $\mathbb{F}_{p^2}$.
- `test_fp3_field_and_frobenius_identities`: verifies $\pi^3 = \mathrm{id}$, ring homomorphism, adjugate inversion, and norm-assisted Tonelli--Shanks square roots in $\mathbb{F}_{p^3}$.
- `test_w_fix_annihilation_and_burnside_orbits_fp2`: verifies $\gcd(\ell, \#E(\mathbb{F}_p)) = 1$, $W_{\mathrm{fix}} = E(\mathbb{F}_p)$ annihilation $\pi(P) - P = \mathcal{O}$, exact eigenvalue $\pi(P) = [t_\pi]P = -P$, and exact Burnside orbit count $(\ell - 1)/2$.
- `test_w_fix_annihilation_and_burnside_orbits_fp3`: verifies $t_\pi^2 + t_\pi + 1 \equiv 0 \pmod \ell$, $W_{\mathrm{fix}}$ annihilation, exact $\pi(P) = [t_\pi]P$ across all of $G$, and exact Burnside orbit count $(\ell - 1)/6$.
- `test_exceptional_branches_and_all_five_arms_fp3`: verifies $\mathcal{O}$ addition, $P + (-P) = \mathcal{O}$, $P + P = [2]P$, and 100% verified solves across all five arms.
- `test_replay_determinism`: verifies identical deterministic SHA-256 replay digests across repeated runs.

Full-ladder execution completed in 0.54s (12,000/12,000 targets verified by explicit $[l_Q]G_{\mathrm{gen}} = Q$, 0 censored) and passed bit-exact `replay` verification (`REPLAY_OK records=120`, `REPLAY_SHA256=2c6bd1a73fa09bfe92989513a40a568f06dd61f4086d8cb1a1eb90160a25dd9b`) `[pcc:unverified]`.

---

## 3. Ladder Measurements (Geometric-Mean Total $\mathbb{F}_p$ Ops)

All values below are geometric means across 3 independent curves per rung (100 shared arbitrary coordinate-only targets per curve, 300 solves per rung-arm cell; all `[pcc:unverified]`):

### 3.1 $\mathbb{F}_{p^2}$ Ladder

| Rung | Arm | Mean FB | Mean Peak Entries | Cold Ops | $K=1$ Ops | $K=10$ Ops | $K=100$ Ops | Solved |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `fp2_b10` | `IC_raw` | 13 | 157 | 11,895 | 12,583 | 1,793 | 715 | 300/300 |
| `fp2_b10` | `IC_frob` | 13 | 157 | 12,762 | 13,458 | 1,888 | 733 | 300/300 |
| `fp2_b10` | `IC_frob_1lp` | 9 | 122 | 12,876 | 13,614 | 1,956 | 767 | 300/300 |
| `fp2_b10` | `RHO_pi` | 0 | 28 | 0 | 27,862 | 15,718 | 15,933 | 300/300 |
| `fp2_b10` | `RHO_precomp` | 0 | 151 | 11,603 | 12,290 | 1,749 | 704 | 300/300 |
| `fp2_b12` | `IC_raw` | 20 | 408 | 26,442 | 27,126 | 3,439 | 1,065 | 300/300 |
| `fp2_b12` | `IC_frob` | 20 | 408 | 28,393 | 29,082 | 3,646 | 1,097 | 300/300 |
| `fp2_b12` | `IC_frob_1lp` | 13 | 291 | 25,910 | 27,345 | 3,519 | 1,167 | 300/300 |
| `fp2_b12` | `RHO_pi` | 0 | 28 | 0 | 25,296 | 20,548 | 22,416 | 300/300 |
| `fp2_b12` | `RHO_precomp` | 0 | 408 | 21,853 | 23,163 | 3,213 | 1,180 | 300/300 |
| `fp2_b14` | `IC_raw` | 32 | 964 | 54,775 | 55,881 | 6,599 | 1,595 | 300/300 |
| `fp2_b14` | `IC_frob` | 32 | 964 | 59,081 | 60,206 | 7,058 | 1,660 | 300/300 |
| `fp2_b14` | `IC_frob_1lp` | 21 | 671 | 52,137 | 53,394 | 6,532 | 1,725 | 300/300 |
| `fp2_b14` | `RHO_pi` | 0 | 26 | 0 | 40,781 | 40,414 | 33,812 | 300/300 |
| `fp2_b14` | `RHO_precomp` | 0 | 964 | 51,521 | 52,574 | 6,248 | 1,554 | 300/300 |
| `fp2_b16` | `IC_raw` | 51 | 2,538 | 136,132 | 137,213 | 14,816 | 2,701 | 300/300 |
| `fp2_b16` | `IC_frob` | 51 | 2,538 | 146,908 | 148,011 | 15,916 | 2,842 | 300/300 |
| `fp2_b16` | `IC_frob_1lp` | 33 | 1,616 | 116,878 | 118,113 | 13,107 | 2,797 | 300/300 |
| `fp2_b16` | `RHO_pi` | 0 | 23 | 0 | 35,829 | 35,047 | 33,801 | 300/300 |
| `fp2_b16` | `RHO_precomp` | 0 | 2,538 | 141,236 | 142,256 | 15,755 | 2,991 | 300/300 |

### 3.2 $\mathbb{F}_{p^3}$ Ladder

| Rung | Arm | Mean FB | Mean Peak Entries | Cold Ops | $K=1$ Ops | $K=10$ Ops | $K=100$ Ops | Solved |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `fp3_b10` | `IC_raw` | 14 | 185 | 59,790 | 61,248 | 7,419 | 2,158 | 300/300 |
| `fp3_b10` | `IC_frob` | 8 | 101 | 41,063 | 42,513 | 5,525 | 1,902 | 300/300 |
| `fp3_b10` | `IC_frob_1lp` | 6 | 72 | 28,424 | 29,943 | 4,310 | 1,840 | 300/300 |
| `fp3_b10` | `RHO_pi` | 0 | 33 | 0 | 29,804 | 42,709 | 43,534 | 300/300 |
| `fp3_b10` | `RHO_precomp` | 0 | 59 | 12,709 | 14,227 | 2,773 | 1,715 | 300/300 |
| `fp3_b12` | `IC_raw` | 23 | 484 | 110,208 | 112,483 | 13,325 | 3,240 | 300/300 |
| `fp3_b12` | `IC_frob` | 8 | 184 | 47,377 | 49,800 | 6,985 | 2,579 | 300/300 |
| `fp3_b12` | `IC_frob_1lp` | 6 | 191 | 65,327 | 67,532 | 8,803 | 2,793 | 300/300 |
| `fp3_b12` | `RHO_pi` | 0 | 31 | 0 | 33,068 | 54,392 | 53,810 | 300/300 |
| `fp3_b12` | `RHO_precomp` | 0 | 184 | 31,270 | 33,339 | 5,499 | 2,585 | 300/300 |
| `fp3_b14` | `IC_raw` | 33 | 1,062 | 202,682 | 205,553 | 22,915 | 4,732 | 300/300 |
| `fp3_b14` | `IC_frob` | 11 | 369 | 81,050 | 84,441 | 10,792 | 3,511 | 300/300 |
| `fp3_b14` | `IC_frob_1lp` | 8 | 335 | 96,922 | 100,500 | 12,523 | 3,791 | 300/300 |
| `fp3_b14` | `RHO_pi` | 0 | 18 | 0 | 27,241 | 51,636 | 50,551 | 300/300 |
| `fp3_b14` | `RHO_precomp` | 0 | 369 | 63,033 | 66,095 | 8,963 | 3,280 | 300/300 |
| `fp3_b16` | `IC_raw` | 53 | 2,750 | 460,503 | 463,462 | 49,304 | 8,020 | 300/300 |
| `fp3_b16` | `IC_frob` | 18 | 1,052 | 207,889 | 211,406 | 24,452 | 5,546 | 300/300 |
| `fp3_b16` | `IC_frob_1lp` | 12 | 685 | 164,158 | 167,332 | 20,276 | 5,784 | 300/300 |
| `fp3_b16` | `RHO_pi` | 0 | 19 | 0 | 55,174 | 85,422 | 79,029 | 300/300 |
| `fp3_b16` | `RHO_precomp` | 0 | 1,052 | 149,231 | 151,819 | 18,379 | 4,849 | 300/300 |

---

## 4. Ratio Analysis (95% Cluster Bootstrap CIs)

Ratios are $\mathrm{Ops}(\mathrm{IC\_frob}) / \mathrm{Ops}(\mathrm{Baseline})$; values $< 1.0$ favor `IC_frob`, values $> 1.0$ favor the baseline, and intervals containing $1.0$ are **inconclusive** (all `[pcc:unverified]`):

| Rung | Baseline | $K=1$ Ratio [95% CI] | $K=10$ Ratio [95% CI] | $K=100$ Ratio [95% CI] |
| :--- | :--- | :--- | :--- | :--- |
| `fp2_b14` | `IC_raw` | `1.077 [1.076, 1.078]` | `1.069 [1.069, 1.070]` | `1.041 [1.039, 1.042]` |
| `fp2_b14` | `RHO_pi` | `1.476 [1.297, 1.582]` | `0.175 [0.112, 0.223]` | `0.049 [0.033, 0.063]` |
| `fp2_b14` | `RHO_precomp` | `1.145 [1.076, 1.190]` | `1.130 [1.107, 1.159]` | `1.069 [0.979, 1.127]` |
| `fp2_b16` | `IC_raw` | `1.079 [1.075, 1.081]` | `1.074 [1.072, 1.076]` | `1.052 [1.052, 1.053]` |
| `fp2_b16` | `RHO_pi` | `4.131 [2.582, 9.707]` | `0.454 [0.426, 0.498]` | `0.084 [0.074, 0.101]` |
| `fp2_b16` | `RHO_precomp` | `1.040 [0.844, 1.195]` | `1.010 [0.788, 1.187]` | `0.950 [0.655, 1.202]` |
| `fp3_b14` | `IC_raw` | `0.411 [0.371, 0.497]` | `0.471 [0.432, 0.555]` | `0.742 [0.730, 0.761]` |
| `fp3_b14` | `RHO_pi` | `3.100 [1.723, 4.409]` | `0.209 [0.168, 0.250]` | `0.069 [0.057, 0.093]` |
| `fp3_b14` | `RHO_precomp` | `1.278 [1.122, 1.390]` | `1.204 [1.125, 1.248]` | `1.071 [1.014, 1.123]` |
| `fp3_b16` | `IC_raw` | `0.456 [0.363, 0.537]` | `0.496 [0.408, 0.564]` | `0.692 [0.667, 0.705]` |
| `fp3_b16` | `RHO_pi` | `3.832 [2.343, 9.261]` | `0.286 [0.222, 0.363]` | `0.070 [0.065, 0.082]` |
| `fp3_b16` | `RHO_precomp` | `1.392 [1.330, 1.426]` | `1.330 [1.274, 1.368]` | `1.144 [1.085, 1.197]` |

---

## 5. Mechanism Interpretation and Evidence Taxonomy

### 5.1 Why Equal-Memory `RHO_precomp` Dominates Pair-Table `IC_frob`
In generic pair-table index calculus over $G$, both `IC_frob` and equal-memory `RHO_precomp` populate a lookup table of $W$ Frobenius-orbit entries and solve each online target in $O(N_{\mathrm{orb}} / W)$ steps. However:
- `RHO_precomp` inserts known-log orbit entries directly at 1 EC addition per entry (using a golden-ratio coprime stride to avoid interval clustering), paying zero factor-base lifting/sqrt/cofactor projection cost, zero discarded pair collisions, and zero $\mathbb{F}_\ell$ linear algebra.
- `IC_frob` must sample factor-base points by coordinate lifting + cofactor projection, compute redundant pair collisions to build an overdetermined system, and solve exact $\mathbb{F}_\ell$ linear algebra merely to obtain logs for the same $W$-entry table.

Without a genuine algebraic decomposition oracle (e.g., Semaev summation polynomials over a Weil-restriction factor base of sub-square-root degree), Frobenius-orbit pair-table IC reduces to a more expensive way to construct a $W$-entry lookup table than equal-memory precomputed rho.

### 5.2 Evidence Taxonomy and Scope
- **`IC_frob` vs `IC_raw` on $\mathbb{F}_{p^3}$:** **Component gain** ($2.2\times$ cold, $1.45\times$ at $K=100$, $2.6\times$ lower peak memory at `fp3_b16`) `[pcc:unverified]`.
- **`IC_frob` vs `IC_raw` on $\mathbb{F}_{p^2}$ trace-zero subgroups:** **Scoped negative** ($\pi|_G = -1$ collapses $\langle \pi, -1 \rangle$ to $\langle -1 \rangle$; $+5\%$ to $+8\%$ overhead) `[pcc:unverified]`.
- **`IC_frob` vs cold `RHO_pi`:** **Scoped negative** at $K = 1$ ($\ell \ge 2^{14}$); **multi-target amortized gain** at $K \in \{10, 100\}$ at the cost of $O(\ell^{2/3})$ table memory `[pcc:unverified]`.
- **`IC_frob` and `IC_frob_1lp` vs equal-memory `RHO_precomp`:** **Dominated mechanism** on $\mathbb{F}_{p^3}$ across all tested $K \in \{1, 10, 100\}$; **inconclusive** (95% CI spans $1.0$) on `fp2_b16` `[pcc:unverified]`.
- **No extrapolation:** All measurements are small-ladder empirical results ($\ell \le 2^{16}$) and do not claim asymptotic security impacts at cryptographic sizes.
