# Amendment 1: 27-bit factor-base admission cap

Registered after the original campaign completed and before any amended run.
`[pcc:unverified]`

## Observed trigger

All 30 original 27-bit attempts exited 1 before relation collection. Every
report has `status = "error"` and the same admission cause: the automatic
degree-1 factor base has about 2^14.5 places, above the default 12,000-place
cap. The three fields are F_23173, F_23557 and F_23269. No 27-bit logarithm,
relation stream, or solver timing was produced. The original 18/21/24-bit
runs are unchanged. `[pcc:unverified]`

## Narrow change

Run only the original 27-bit cells `(r0,r1,r2)`, with their original curve
and run seeds and the original five counterbalanced repetitions per arm. Add
`--fb-cap 30000` to both arms. Do not add `--force`, change a size, replace a
seed, or alter the 18/21/24-bit commands. The amended output is a separate
`amendment1/runs.jsonl`; the original 30 refusal reports remain in
`runs.jsonl` and are not edited or counted as solves. `[pcc:unverified]`

The cap is an admission limit, not a factor-base bound: the automatic bound,
factor base, relation streams and stopping rules remain those of the original
protocol. Both arms receive the same 300-second external timeout. Any amended
failure is retained with no replacement. `[pcc:unverified]`

## Analysis status

The original four-size primary answer is incomplete. The amended descriptive
analysis combines the 90 successful original 18/21/24-bit runs with the 30
amended 27-bit runs and applies the already-frozen metrics, ratios and slope
fits. It must disclose the amendment alongside every table. If any amended
cell fails, that analysis is incomplete too. `[pcc:unverified]`

In addition to the original 21-bit r0 replay, replay the amended 27-bit r0
F/N pair. Semantic reports and deterministic counts must match; timings are
excluded. `[pcc:unverified]`
