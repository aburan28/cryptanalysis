# Pre-r4 amendment A3 — complete key-work and F4 payload accounting

Date: 2026-12-23, before any r4 outcome and after the independent review of `0289ae2aff`.

R1/r2/r3 and their raw outputs remain immutable. R4 is a new preserved record for the following corrections:

- Charge every evaluator-owned `BTreeMap` insert/probe/index operation: lift tables, left/right coefficient tables, per-grid lookups, relation keys, Secant buckets, and F4 monomial collection. These operations retain the original `key_inserts`/`key_lookups` categories and charged-work formula.
- Report F4 logical memory as an inclusive upper-bound field-element payload: retained expanded S4, expanded-S5 construction coefficients/products, each specialized expanded S5 and cloned input, normalized inputs and solver bases, returned candidates, matrices, membership polynomials, left features, lifts, and final relations. The model takes the maximum of construction and solver payload per left pair. It is not process RSS and makes no allocator claim.
- Require direct/CP/Secant exactness **and** F4 completeness/exactness for escalation and kill evaluation. A missing arm cannot count as exact output.
- Disclose that r3 F4 generated all 19,131 direct-grid candidates, rejected 16,378, and formed zero F4 matrices. Four-arm equality is not four independent sub-enumeration solvers; Secant is the different enumerator.
- Reject supersingular order `p+1` in future held-out generation. Existing selected curves and cells are unchanged.
- `ERRATUM-A2-20261223.md` corrects A2's “27 cells” typo to 21 without rewriting A2.

All ratio values use **candidate/baseline** orientation. CP/direct means CP split charged work divided by direct-grid charged work; CP/Secant and CP/F4 use the analogous baselines. R4 publishes corrected work and memory under a new record rather than altering r3.
