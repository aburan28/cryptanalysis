# CT review summary

`MYTHOS_REPORT.md` is unchanged. `SOURCE_REVIEW.md` contains the independent review against `prompts/COMMON.md`, `prompts/CT.md`, and the two supplied source packs. No experiments were run, no PCC claims were made, and no other files are part of this review.

## Disposition

| Card | Result |
|---|---|
| CT-1 | **Reject as an attack.** Retain only the signed-sum collision identity after correcting the online resultant algorithm and filtering trivial relations |
| CT-2 | **Retain as a proof obligation only.** The CDO probability/rank theorem and adaptive gate are not yet rigorous |
| CT-3 | **Reject as an attack.** Retain the binomial-resultant/Lucas identities and a scoped elimination-tree diagnostic, not a new PKM/APS lead |

**Attack survivors: none.** Only three full cards are supplied, short of the five required by `COMMON.md`. [pcc:unverified]

## Main findings

- **CT-1's online step is mathematically wrong as written.** `S_3(x_Q,z,X)` is quadratic in z, not a polynomial with `2·deg(H_2)` roots in `F_{p^2}`. The gcd construction relates Q to two 2-sums (a four-base-point decomposition up to signs), and the pseudocode must say so. Root extraction and trivial-collision filtering are also uncharged. [pcc:unverified]
- **CT-1 is dominated anyway.** Its `r^(k/(2k−1))` setup/online exponent approaches rho only from above, with large polynomial memory; a hash table realizes the same birthday mechanism.
- **CT-2 is not yet a lower-bound theorem.** The statement has an unresolved rank condition, inexact multiset counting, unsupported novel-equation coverage, and unresolved adaptivity/known-log cases. Known-log structured bases exist, so the model cannot gate all coordinate IC. Its per-call threshold is necessary at best, never sufficient when sampling/LA already dominate.
- **CT-3's Lucas identities are worth retaining**, including formal-degree-drop and product-of-fields cases. But its relation exponents (`r^(3/4)`, `r^(2/3)`, `r^(5/8)` for `k=4,6,8`) are worse than rho, and its tree-cost barrier does not cover sparse, hash, tensor, or other solvers.
- The coend/Grothendieck vocabulary is decorative unless it proves something beyond the explicit resultant or monotone-cost algebra. Weil restriction, pairing, isogeny transport, and higher-genus routes remain duplicates, not new ideas. The claim that every isogeny is an isomorphism on r-torsion also needs the coprime-degree hypothesis.
- The literature baseline must acknowledge the supplied December 2026 claims with their conditional/unreviewed status rather than state a blanket absence of asymptotic wins.

All retained work is subject to the exact arbitrary-target, correctness, cost, feasibility, dedup, and kill gates in `SOURCE_REVIEW.md`.
