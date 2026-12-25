# Independent launch with A/A noise control

Freeze after the 20-block first panel. Keep both Rust sources and the five
public target coordinates byte-identical. Use six repetitions per target (30
blocks). Each block launches `control_a`, `control_b` (the same full-point
binary), and `xonly` as three fresh processes. Rotate their order by repeat
index modulo three, with target 0..4 outermost. No PRNG is used. Compilation
precedes timing; charge process start through exit, table build, search and
public scalar check. Preserve all failures and 12-second timeouts.

Before timing, form the public point `[n−5]G` independently in Python and
confirm that the x-only executable emits sign −1 and the full-point
executable emits the same checked scalar. This is a functional branch test,
not a timed target. Independently replay all 90 timed public answers and
signed `i*m±j` equations after the run.

Report the paired control_a/xonly wall and child CPU ratios and wins, the
control_a/control_b A/A ratios, and absolute times. Confirmation requires
at least 1.20 paired median and 24/30 wins on both wall and CPU, with A/A
median ratios in [0.95,1.05] on both. The 30 repetitions across five fixed
targets are host-noise samples, not 30 independent DLP instances.
