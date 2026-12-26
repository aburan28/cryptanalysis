# Frozen unique-witness elimination control

This is an untimed algebraic control for the missing target-conditioned
inversion oracle. Use the fixed genus-two curve in `toy_jacobian.py` over
`F_31`. Take the first nine abscissae in increasing order with distinct,
nonzero rational square roots of `f(x)`, and keep the smaller ordinate at
each abscissa. Enumerate all four-subsets in lexicographic order, compute
their Jacobian sums, and choose the first subset whose sum occurs exactly
once in this signed base and whose negative target has a degree-two Mumford
`u`, disjoint source abscissae, and a regular normalized section chart
with nonzero `b`. If none exists, record that fact and stop. This rule is
fixed before inspecting elimination output. [pcc:unverified]

For the selected target, construct the monic degree-four norm-root
polynomial `U(b,c)` from the chart
`F=b(y-v)-u(c+x)` and the split-pool polynomial `G`. Divide `G` by `U`
symbolically over `F_31[b,c]`, obtaining quotient `V` and four remainder
equations. The **unsigned** system consists of those remainder equations.
The **signed** system adds `V(x_i) F(x_i,y_i)=0` for each sampled point.
When `U|G`, `V(x_i)` is nonzero exactly at selected roots, so these
equations impose the sampled signs. [pcc:unverified]

Run SymPy 1.14 Buchberger elimination with lex order on both systems.
Instrument its S-polynomial routine to count processed pairs and record
the largest raw S-polynomial total degree and term count. Record input
degree and term totals, reduced bases, and the exact zero sets on the
`30*31` grid `b!=0,c in F_31`. Independently enumerate signed four-subset
sums to verify the signed zero set and the unique selected target.
The unsigned equations on the same target and pool are the control.
The working prediction is that signed constraints might cut intermediate
elimination work by at least half without raising the peak raw term count;
either inequality failing rejects that finite prediction. The final basis
is expected to be linear when the signed ideal has one reduced solution
and is **not** a success observable by itself. [pcc:unverified]

Success here means exact replay and the stated finite work reduction,
not an asymptotic algorithm. A timeout, no eligible target, zero-set
mismatch, or larger signed work is retained as a negative result. Limit
the run to 120 seconds; record no performance timing claim. The output is
`unique_thinning_elimination.json`. Commit this protocol and its script,
push a complete checkpoint, and pass `scripts/checkpoint.sh gate` before
the run. Replay the JSON byte-for-byte after inspecting the first output.
[pcc:unverified]
