# Complex Multiplication Notions of Smoothness for ECDLP on NIST P-256 (`secp256r1`)

**Scope & Standing Research Rules (`AGENTS.md` / `ecdlp-index-calculus-only.md`):**
1. **Strictly Ordinary Non-Special Curves Only:** Every curve and auxiliary CM construction asserts $\Delta(E) \not\equiv 0 \pmod p$, $j(E) \not\equiv 0, 1728 \pmod p$, $D_0(t^2 - 4p) \notin \{-3, -4\}$, $D_0(D_{\text{aux}}) \notin \{-3, -4\}$, non-supersingular ($t \not\equiv 0 \pmod p$), non-anomalous ($n \ne p$), and high MOV embedding degree.
2. **100% Pure Algebraic Index Calculus Only:** Zero BSGS, zero Pollard $\rho$/kangaroo/DP walks, and zero generic collision/MITM/Wagner solvers anywhere in the codebase or baselines. All candidate CM smoothness notions are benchmarked head-to-head against frozen pure Semaev Index Calculus (`IC0_Pure_Semaev`) with full cold stage-sum accounting and `[x]G == Q` verification.

---

## Project Architecture & Deliverables

| Directory | CM Smoothness Family Investigated | Core Scripts & Binaries | Empirical & Formal Receipts |
| :--- | :--- | :--- | :--- |
| [`track1_intrinsic_cm_isogeny_smoothness/`](track1_intrinsic_cm_isogeny_smoothness) | Intrinsic Frobenius CM order $\mathcal{O}_K = \mathbb{Z}[\pi_p]$, multi-curve $\operatorname{Cl}(\mathcal{O}_K)$ Vélu isogeny volcanoes ($W=4$), & Couveignes–Lercier / twist-torsion period bases | [`p256_intrinsic_cm.gp`](track1_intrinsic_cm_isogeny_smoothness/p256_intrinsic_cm.gp), [`cm_isogeny_ic_bench.c`](track1_intrinsic_cm_isogeny_smoothness/cm_isogeny_ic_bench.c) | [`p256_cm_audit.json`](track1_intrinsic_cm_isogeny_smoothness/p256_cm_audit.json), [`results.json`](track1_intrinsic_cm_isogeny_smoothness/results.json) (`160/160` DLs, $L=14..21$), [`REPORT.md`](track1_intrinsic_cm_isogeny_smoothness/REPORT.md) |
| [`track2_padic_canonical_cm_lifts/`](track2_padic_canonical_cm_lifts) | Deuring–Lubin–Tate–Greenberg–Finotti $p$-adic canonical CM lifts, 512/768-bit Teichmüller homomorphisms, & joint $(x_0, x_1)$ Witt boxes | [`padic_cm_lift_audit.gp`](track2_padic_canonical_cm_lifts/padic_cm_lift_audit.gp), [`witt_cm_ic_bench.c`](track2_padic_canonical_cm_lifts/witt_cm_ic_bench.c) | [`padic_audit.json`](track2_padic_canonical_cm_lifts/padic_audit.json), [`results.json`](track2_padic_canonical_cm_lifts/results.json) (`120/120` DLs, $L=14..21$), [`REPORT.md`](track2_padic_canonical_cm_lifts/REPORT.md) |
| [`track3_cm_norm_and_cubic_trace_sieves/`](track3_cm_norm_and_cubic_trace_sieves) | Auxiliary split UFD CM-norm reconstruction ($D \in \{-11,-19,-43,-67,-163\}$), cubic 2-torsion étale norm $\psi_4/(4y)$, & semicubical Weierstrass lifts | [`cm_norm_cubic_audit.gp`](track3_cm_norm_and_cubic_trace_sieves/cm_norm_cubic_audit.gp), [`cm_norm_ic_bench.c`](track3_cm_norm_and_cubic_trace_sieves/cm_norm_ic_bench.c) | [`cm_norm_audit.json`](track3_cm_norm_and_cubic_trace_sieves/cm_norm_audit.json), [`results.json`](track3_cm_norm_and_cubic_trace_sieves/results.json) (`160/160` DLs, $L=14..21$), [`REPORT.md`](track3_cm_norm_and_cubic_trace_sieves/REPORT.md) |
| [`track4_heegner_modular_and_hilbert_bases/`](track4_heegner_modular_and_hilbert_bases) | Heegner CM divisors & exact algebraic Hecke $T_{2,3,5,7}$ correspondences on $X_0(11)$ + Honda–Tate modular level barrier on NIST P-256 | [`gen_modular_polynomials.gp`](track4_heegner_modular_and_hilbert_bases/gen_modular_polynomials.gp), [`heegner_p256_audit.gp`](track4_heegner_modular_and_hilbert_bases/heegner_p256_audit.gp), [`heegner_hecke_ic_bench.c`](track4_heegner_modular_and_hilbert_bases/heegner_hecke_ic_bench.c) | [`heegner_p256_audit.json`](track4_heegner_modular_and_hilbert_bases/heegner_p256_audit.json), [`results.json`](track4_heegner_modular_and_hilbert_bases/results.json) (`70/70` DLs, $L=14..20$), [`REPORT.md`](track4_heegner_modular_and_hilbert_bases/REPORT.md) |
| [`track5_gross_zagier_and_elliptic_units/`](track5_gross_zagier_and_elliptic_units) | Gross–Zagier singular-moduli smoothness, Robert–Coates–Wiles elliptic-unit divisors $k_{\mathfrak{l}}(x)$, & MOV/torus co-invariance barrier | [`gross_zagier_cm_bench.gp`](track5_gross_zagier_and_elliptic_units/gross_zagier_cm_bench.gp) | [`results.json`](track5_gross_zagier_and_elliptic_units/results.json) (`90/90` DLs, $L=12..17$), [`REPORT.md`](track5_gross_zagier_and_elliptic_units/REPORT.md) |
| [`formal_and_monograph/`](formal_and_monograph) | Z3 SMT + PARI/GP 256/512-bit verification (`49/49` checks), source-bound Lean 4 library (`20` zero-`sorry` theorems), & typeset PDF monograph | [`verify_cm_z3.py`](formal_and_monograph/proofs/verify_cm_z3.py), [`verify_cm_pari.gp`](formal_and_monograph/proofs/verify_cm_pari.gp), [`P256CMSmoothness.lean`](formal_and_monograph/formal/P256CMSmoothness.lean) | [`cm_certificates.json`](formal_and_monograph/proofs/cm_certificates.json), [`CHECK.md`](formal_and_monograph/formal/CHECK.md), [`p256_cm_smoothness_monograph.typ`](formal_and_monograph/paper/p256_cm_smoothness_monograph.typ) |

---

## Reproducing All Verification Suites & Pure-IC Benchmarks

```sh
# 1. Machine-checked Z3 (19/19) + PARI/GP 256/512-bit NIST P-256 proof suite (30/30)
/opt/homebrew/bin/python3 formal_and_monograph/proofs/verify_cm_z3.py

# 2. Multi-scale Pure Algebraic Index Calculus C & PARI/GP benchmarks (600/600 verified DLs)
./track1_intrinsic_cm_isogeny_smoothness/cm_isogeny_ic_bench
./track2_padic_canonical_cm_lifts/witt_cm_ic_bench
./track3_cm_norm_and_cubic_trace_sieves/cm_norm_ic_bench
./track4_heegner_modular_and_hilbert_bases/heegner_hecke_ic_bench
/opt/homebrew/bin/gp -q track5_gross_zagier_and_elliptic_units/gross_zagier_cm_bench.gp
```
