# Pre-outcome constructed-control prediction correction

This amendment is recorded before compiling or running the batch-32
candidate. The frozen protocol predicted fewer XOR passes in the
constructed control. That control fixes all seed, branch and bridge
wires at level zero. The candidate deliberately performs eager parity
propagation at level zero, so batching cannot reduce those passes.
The constructed control will test exact positive/negative answers and
group/S6/signed-row replay, not a pass-count improvement.
[pcc:unverified]

Pass-count and decision-throughput comparisons are deferred to a
separately frozen ordinary panel after controls pass. On that panel,
predict fewer XOR passes and more decisions before the 35-second cap
than the original three-leaf blind-0 telemetry (353 passes and 308
decisions at 30.021 seconds of search). Keep the 32-decision schedule,
targets, limits, tests and all other frozen rules. The original
prediction and this correction both remain in the record.
[pcc:unverified]
