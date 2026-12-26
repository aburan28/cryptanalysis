# Negative-result ledger: implicit hashed bases, direct 3+3 fallback

## 2026-12-22: explicit direct fallback fails the cube-root cost gate

Mechanism: six independently affine-hashed implicit full-point factor bases on ordinary prime-field curves, inverse-enumerated in `O(tau)` decoded candidates, paired with a cached full-point `3+3` lookup. The hash-base generation itself is explicit; the Boolean tensor contractor proposed by Akshima et al. remains external and unverified. [pcc:unverified]

Exact asymptotic failure term for the **implemented direct fallback**: with six lists of size `n=Theta(r^(1/6))`, table setup and memory are `Theta(n^3)=Theta(r^(1/2))` point entries/operations. One direct query takes `Theta(n^3)` full-point lookup work. `Theta(n)` relation rows cost `Theta(n^4/p_rel)=Theta(r^(2/3)/p_rel)` queries, at least `Omega(r^(2/3))` for `p_rel<=1`, before sparse linear algebra, descent, and verification. Fp inversion exponentiation adds only polylogarithmic factors here, already charged in measured Fp counts. Empty-slot seeds have `p_rel=0` and infinite projected collection cost. [pcc:unverified]

Development evidence: `metrics-development.json` and `DEV_DECISION.md` show eight fixed seeds on each of `p=2027,8087,32003`. Even the favorable best-of-eight cold ratios are 2.781, 6.110, and 5.084 against same-Q cold negation-aware rho, with exact support auditing and independent log verification. These are toy-only component measurements, not an exponent estimate or security claim. The family-disjoint holdout `p=131111` was pending at the development freeze. [pcc:unverified]

Holdout evidence, added after the frozen development decision and candidate-output freeze: `metrics-holdout.json` gives exact eligible support of 46330/131265 for the most favorable seed. Its optimistic cold projection is 458,793 Fp operations, 4.579 times the matched rho's 100,194 Fp operations; even omitting setup gives 4.301 times rho. All eight holdout seeds have query-only ratios above one. The independent audit recovered and verified the same coordinate-only target log, while byte-identical candidate and audit reruns passed. This remains toy-only component evidence. [pcc:unverified]

The three-way rho control and first 16-jump stepwise-negation control failed their fixed restart budgets; their invalid benchmark records and raw stderr remain preserved. The signed-point walk compares both `P` and `-P` at collisions and recovered the three development logs. The failed controls do not count as mathematical decomposition failures. [pcc:unverified]
