# Pre-Registered Predictions (`NON-GALOIS-DEG3-COVER-20261220`)

Frozen before any code execution or measurement on branch `research/prime-deg3-genus2-cover-20261220` `[pcc:unverified]`.

- **P1 (norm identity, Prym suppression & ops cost):** Every pushed-forward principal-divisor relation from Kuhn's non-Galois degree-3 cover `pi: C -> E` obeys the norm identity (`0` violations across all primes `p in {131, 257, 509, 1009}`), suffers a Prym-kernel suppression ratio `|direct| / |pushed| >= 10x` for all `p >= 257`, and costs strictly more charged `F_p` field operations per independent relation than direct `E(F_p)` forcing `[pcc:unverified]`.
- **P2 (`msolve` 0.11.0 pulled-back polynomial-system width):** Pulling back the `m = 2` Semaev decomposition system along `pi: C -> E` does not lower `msolve` first-GB max columns below direct `E` (and has solving degree `D_max` at least as large as direct `E`) across `|V| in {4, 8, 16}` on `p in {131, 257}` `[pcc:unverified]`.
- **P3 (controls & algebraic invariants):** Exhaustive point-map verification finds `0` exceptions on `C(F_p) -> E(F_p)`, Weil polynomial splitting `a_2(C) == 2p + a_E * a_{E'}` holds on every curve, planted positive and negative controls pass, coordinate-only `eval_point` recovers the planted target without scalar leakage, and `lean/Deg3Cover.lean` verifies with `0 sorry` and standard axioms only `[pcc:unverified]`.

## Falsifier

Either of the following (with all controls passing) fires the falsifier and must be flagged as an **OPEN BREAKTHROUGH LEAD** `[pcc:unverified]`:

1. `pi_*` pushed relations outperform direct `E(F_p)` in charged field operations per independent relation by `>= 2x` on any prime `p in {131, 257, 509, 1009}` `[pcc:unverified]`.
2. Any pulled-back `msolve` system on `C` achieves `>= 25%` fewer max F4 columns than direct `E` at `|V| = 8` and `|V| = 16`.
