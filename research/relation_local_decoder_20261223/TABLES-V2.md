# RLD-20261223-v1 tables

All rows and derived summaries are `[pcc:unverified]`. Units are the frozen accounting units, not wall time.

## Actual coordinate-only targets

| p | r | replicate | status | exact | queries | scalar muls | candidate units | direct units | below gate |
|---:|---:|---:|---|:---:|---:|---:|---:|---:|:---:|
| 3 | 7 | 0 | high_degree_or_non_polynomial | false | 4 | 3 | 481 | 606 | false |
| 3 | 7 | 1 | high_degree_or_non_polynomial | false | 4 | 3 | 481 | 754 | false |
| 3 | 7 | 2 | high_degree_or_non_polynomial | false | 4 | 3 | 481 | 754 | false |
| 5 | 7 | 0 | high_degree_or_non_polynomial | false | 4 | 3 | 481 | 606 | false |
| 5 | 7 | 1 | high_degree_or_non_polynomial | false | 4 | 3 | 481 | 606 | false |
| 5 | 7 | 2 | high_degree_or_non_polynomial | false | 4 | 3 | 481 | 754 | false |
| 7 | 13 | 0 | high_degree_or_non_polynomial | false | 4 | 3 | 481 | 1144 | false |
| 7 | 13 | 1 | high_degree_or_non_polynomial | false | 4 | 3 | 481 | 1144 | false |
| 7 | 13 | 2 | high_degree_or_non_polynomial | false | 4 | 3 | 481 | 996 | false |
| 11 | 13 | 0 | high_degree_or_non_polynomial | false | 4 | 3 | 481 | 1144 | false |
| 11 | 13 | 1 | high_degree_or_non_polynomial | false | 4 | 3 | 481 | 1144 | false |
| 11 | 13 | 2 | high_degree_or_non_polynomial | false | 4 | 3 | 481 | 996 | false |
| 19 | 23 | 0 | high_degree_or_non_polynomial | false | 4 | 3 | 481 | 1646 | false |
| 19 | 23 | 1 | high_degree_or_non_polynomial | false | 4 | 3 | 481 | 1794 | false |
| 19 | 23 | 2 | high_degree_or_non_polynomial | false | 4 | 3 | 481 | 1794 | false |
| 31 | 43 | 0 | high_degree_or_non_polynomial | false | 4 | 3 | 481 | 3094 | false |
| 31 | 43 | 1 | high_degree_or_non_polynomial | false | 4 | 3 | 481 | 3094 | false |
| 31 | 43 | 2 | high_degree_or_non_polynomial | false | 4 | 3 | 481 | 3094 | false |

## Synthetic planted positive controls

| r | replicate | status | queries | scalar muls | units | model direct units | below synthetic gate |
|---:|---:|---|---:|---:|---:|---:|:---:|
| 17 | 0 | exact_synthetic | 6 | 0 | 865 | 1216 | true |
| 17 | 1 | exact_synthetic | 6 | 0 | 868 | 1216 | true |
| 17 | 2 | exact_synthetic | 6 | 0 | 864 | 1216 | true |
| 31 | 0 | exact_synthetic | 6 | 0 | 731 | 2112 | true |
| 31 | 1 | exact_synthetic | 6 | 0 | 731 | 2112 | true |
| 31 | 2 | exact_synthetic | 6 | 0 | 731 | 2112 | true |
| 61 | 0 | exact_synthetic | 6 | 0 | 867 | 4032 | true |
| 61 | 1 | exact_synthetic | 6 | 0 | 867 | 4032 | true |
| 61 | 2 | exact_synthetic | 6 | 0 | 867 | 4032 | true |
| 127 | 0 | exact_synthetic | 6 | 0 | 747 | 8256 | true |
| 127 | 1 | exact_synthetic | 6 | 0 | 747 | 8256 | true |
| 127 | 2 | exact_synthetic | 6 | 0 | 747 | 8256 | true |

## Validation

```json
{
  "candidate_no_enumeration": true,
  "candidate_query_cap": true,
  "direct_join_exact": true,
  "escalation_rule": true,
  "nulls_rejected": true,
  "planted_controls_exact": true
}
```
