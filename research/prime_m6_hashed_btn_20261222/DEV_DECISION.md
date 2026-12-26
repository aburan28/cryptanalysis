# Development decision before the family-disjoint holdout

Frozen at 2026-12-22T17:02:06Z, after the three development candidate files were committed in `ab2f98aa3c` and independently audited with signed-point negation-aware rho code `39420c60f2`. The `p=131111` candidate has not been run. [pcc:unverified]

The primary diagnostic is `setup_Fp + (sum_i |F_i|) * mean_query_Fp / p_rel`, with `p_rel` counted exactly over eligible source targets `T=Q+[u]G` for `u != 0` and `T != O`. The `Fp` total is additions plus multiplications plus squares; exponentiation inside every inversion is already counted. Root calls, hash word arithmetic, and memory are separate. It omits sparse linear algebra, target descent, and the cost of selecting a favorable replicate. It is a component projection, not an end-to-end ECDLP attack. [pcc:unverified]

| Field `p` | Order `r` | Cold rho `Fp` | Most favorable direct cold/rho | Most favorable setup-free query/rho | Zero-yield seeds |
|---:|---:|---:|---:|---:|---:|
| 2027 | 2069 | 18,447 | 2.781 | 2.520 | 2/8 |
| 8087 | 7951 | 19,540 | 6.110 | 5.566 | 0/8 |
| 32003 | 31907 | 53,208 | 5.084 | 4.718 | 0/8 |

The minima are favorable post hoc lower screens across eight fixed seeds. Every nonzero-yield development replicate has a cold and query-only projection above its same-target rho count. All candidate hit/miss flags and first witnesses matched exact support from an independent full-point scan; each rho run recovered and independently verified the discrete logarithm of the same coordinate-only `Q`. No candidate recovered a target log or produced a certified relation rank. [pcc:unverified]

**Decision:** the implemented direct 3+3 fallback is dominated as a component on this toy development panel. Continue the untouched `p=131111` holdout without changing `n`, `tau`, seeds, source count, curve selection, cost formula, or direct table. The external Boolean tensor contraction theorem is unverified here and remains inconclusive; these measurements neither validate nor falsify its claimed runtime. [pcc:unverified]

The full-prime-order curve selection trail is in `curve-selection-factordb.json`; FactorDB rechecked `p`, hash prime `h`, and `r` for all four fields on 2026-12-22T17:02:06Z, returning status `P` and fid equal to each value. The dev raw files, audit outputs, two invalid rho records, and deterministic `derive_metrics.py` preserve failures and replay the numbers above. [pcc:unverified]
