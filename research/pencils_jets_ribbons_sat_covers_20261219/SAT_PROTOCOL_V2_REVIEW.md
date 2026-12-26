# SAT protocol v2 independent review

Decision: **NOT ACCEPTED**. The response is physically truncated at line 46 in L1; L2–L5 and campaign budgets are absent.

Required corrections before another review:

1. Blocker 5 (checked UNSAT-core cube cover) and blocker 8 (campaign caps) remain unresolved. Blocker 6 is partial: freeze the strongest applicable existing IC implementation and version.
2. `F_l` contains both signs, so the heuristic uses `|F_l| ≈ 2^(l+1)` and `(l+1)m ≈ w+log2(m!)`. The reduced-multiset count is not an exact factorial identity: repetitions, excluded inverse pairs, and nonuniform sums require correction terms or an explicitly measured heuristic. Lambda 5 must not call the approximation an identity.
3. Freeze coordinate-only arbitrary targets, fresh curves/factor bases, distinct out-of-base targets, identical targets across arms, `T=O` exclusion, and random zero-row handling. Index-disjoint instances are not a family-disjoint holdout.
4. In C0 arm (b), generate the secret from the full range and independently restrict the solver search range; restricting generation to the lower half makes every instance SAT. Condition solution counts on SAT or compute their expectation correctly.
5. Predeclare survival/censoring analysis or restrict claims to the completed-size estimand; do not discard heavily censored hard cells and fit an uncorrected slope. Make boundary decisions mutually exclusive.
6. Complete encoding and verification obligations remain specifications, not discharged proofs or implemented results.

Disposition of the original nine blockers: 1 mostly addressed but target/holdout laws deficient; 2 proposed only; 3 substantially addressed with zero-target/row corrections; 4 incorrect specialization; 5 unresolved; 6 partial; 7 mostly addressed with C0/censoring corrections; 8 unresolved; 9 specified but unimplemented.

The source response is retained as an unaccepted artifact and does not supersede the frozen blockers.
