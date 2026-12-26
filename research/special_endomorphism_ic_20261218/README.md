# Special-endomorphism and Frobenius IC experiments

**Status:** Mythos protocol design and implementation; no experiment has run. All proposals and unexecuted predictions are `[pcc:unverified]`.

The panel tests exact mechanisms rather than orbit-count heuristics:

- \(j=0\): threefold x-only \(\zeta_3\) orbits and sixfold full-point orbits.
- \(j=1728\): fourfold full-point orbits and twofold x-only \(\{x,-x\}\) orbits when \(i\in\mathbb F_p\); the \(p\equiv3\pmod4\) unavailable-map arm is the negative control.
- Frobenius-orbit closure versus fixed-subspace restriction over small extensions.
- Separate special-coefficient arithmetic, scalar/endomorphism evaluation, orbit recovery, IC, and same-target rho accounting.

Promotion requires natural relations, a common certified-rank target, arbitrary-target verification, complete cold costs, and a growing-size holdout. Fewer columns, more rows, or faster arithmetic alone is not an end-to-end improvement `[pcc:unverified]`.

Tracking: Conductor `T-14029`; umbrella PR **#3048**.
