# Amendment 02 — height rational-reconstruction tolerance

Frozen before any honest all-target outcome. Protocol V1 specified residual tolerance 0.02 and denominator bound
12 but omitted the numerical tolerance for accepting a continued-fraction coordinate. Development on the planted
`H=2G` relation gave coordinate `2.000161433767096` and residual `-0.00005553129048518901`, passing the frozen
residual gate but failing the implementation's undocumented `10^-6` reconstruction tolerance. `[pcc:unverified]`

The proposal tolerance is now `10^-3`. This affects only whether a candidate is submitted for exact rational
replay; it cannot certify a false relation or alter the modular recovery gate. All source inputs, search bounds,
height duplications, residual tolerance, denominator bound, success/kill gates and cost rules are unchanged.
