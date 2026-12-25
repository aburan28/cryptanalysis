# Public M31 known-log signed-pair MITM

Freeze before timed outcomes. The input is only public curve coordinates
`Q=(qx,qy)`, public generator G, and a basis seed. The solver samples distinct
abscissae among chosen `[k]G`, retaining each known scalar with the canonical
lift used by `FactorBase`. It builds the existing exact signed-pair index,
then asks for a four-term decomposition of `Q+[j]G` for `j=0..63`. It returns
`d = sum(signed known basis scalars)-j mod n` and verifies `[d]G=Q`. All
factor-base and index work occurs inside each fresh timed process. This is a
meet-in-the-middle algorithm with known basis logarithms, not index calculus
with unknown basis logarithms. No target scalar is passed to the program.

Use the same five public M31 Q and generator as the Metal full-pipeline
panels. Compare B195 and B256 plus the archived `compare_rho.cpp` on every
target and three basis seeds, 45 arms total, rotating the arm order by block.
Master seed `2fa2110cc762880468e45fb36303afe5`. Child derivation is
SHA-256 of ASCII `m31-knownlog-mitm/v1`, NUL, 16 raw master bytes, NUL,
ASCII label; take the first eight bytes big endian and clear the top bit.
`basis/0..2` are `8600855961047975968`, `1761285094805258281`,
`5169935865818653456`; schedule is `2470822780541965160`. Python
`random.Random(schedule).shuffle` orders the 15 target/seed blocks. Both
widths use the same scalar stream prefix. The rho arm receives the same
numeric seed for reproducibility, without implying identical random walks.

The fixed Q0, basis seed 20261128 admission is excluded from timing. Require
both widths to solve and independently check their answer and every witness
payload by Python affine arithmetic. In timed arms, the wrapper wall and
child-CPU clocks start before public input creation or process launch and end
after process exit. Compilation and loading fixed targets precede the clock.
Do not flush OS caches. Set a 12-second process timeout and the solver's
64-shift bound. Preserve every failure, bounded-unknown result and timeout;
there is no replacement or retry. Independently reconstruct the chosen-scalar
basis from each seed, replay each witness point, orientation, group sum and
reported scalar, and verify all rho answers by public affine multiplication.

Report absolute and paired wall and CPU, basis/index/search phases, shifts,
failures and censoring. A candidate clears the local comparison gate only if
all 15 arms solve and its median paired rho/candidate wall and CPU ratios are
at least 2.0, with at least 12/15 wins on each metric. Choose the faster
passing width by median paired wall. A positive first panel requires a new
independent-seed confirmation with the same gates and a Lean proof of the
payload-to-scalar identity before a breakthrough claim. A Lean theorem about
that identity would prove conditional correctness of the mathematical
construction, not compiled Rust refinement or empirical speed.
