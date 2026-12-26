# math_leads — batch 5 results

Exploratory runs of `BATCH5-EXPERIMENTS.md` (Sage/PARI/Python, single runs,
public synthetic parameters, no speed claim). All claims unverified
assertions [pcc:unverified].

| # | Verdict | What was measured |
|---|---------|-------------------|
| W1 | **CONFIRMED (headline)** | ρ_{F_p}(Kum(E×E)) = **10, exactly, remainder 0.** The point count of the smooth Kummer resolution at ν=1 (Burnside with the quadratic-twist correction, 6 rational node orbits from the Frobenius action on E[2]×E[2]) satisfies the Lefschetz trace identity with NS rank 10: 4 classes from NS(E×E) (all F_p-rational, End = O_K) + 6 trope-orbit classes ((0,0) fixed, the (0,P_i) and (P_i,0) orbit sums, three (P_i,P_j) orbit sums). The cross-validated two-angle prediction (K3 + distributions) is settled. |
| W2 | **INCONCLUSIVE** | The naive two-triple partition of six rational branch points gave #Jac(C) = 100 275 984 ≠ #E1·#E2 = 101 929 216 at p' = 10007: the naive partition does not satisfy the Richelot quadratic-form condition for a (2,2)-split. Follow-up: the proper Richelot construction (splittings of the sextic into three quadratics with the degeneration condition) before the order-identity gate can run. |
| W3 | **BORDERLINE SUPPORT** | The low-Hamming-weight base S₁₀: density 0.0356 (binomial prediction 0.0354 ✓); additive closure enrichment **1.74×** over the density baseline (500k pairs) — real structure but under the 2× gate; curve-x enrichment 1.005 (none). The SAT-cardinality claim earns partial credit: the set is additively structured, but not enough to clear its own gate. |
| W4 | **SUPPORT (strong, replicates Z3)** | Across 5 shifted interval bases: E[reps²] = 2.7–2.9× and E[reps³] = 7.3–9.2× the Poisson prediction (replicating batch-4's Z3 over-dispersion), and **Spearman(E[reps²], coverage) = 0.9**: the second moment of the representation-count distribution almost perfectly ranks bases by coverage. The moment-based selection signal is validated — pick bases by moment, get coverage. |

## Batch-5 net effect

- The Kummer's arithmetic is now pinned down: ρ_{F_p} = 10 with the
  trope-orbit structure explicit — every cycle-class lead now prices against a
  known lattice.
- The sixth-moment selection tool is validated (W4) and immediately usable
  in the pipeline: base selection by moment measurement rather than guessing.
- The Hamming base (W3) survives as borderline; the Richelot identity (W2)
  needs the proper construction before its gate runs.

Raw logs: `results-b5/*.log`. Scripts: `batch5/W*.sage`, `batch5/W2.py`,
`batch5/W3.py`.
