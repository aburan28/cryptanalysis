# Frozen eight-bucket additive-energy control

Reuse the public synthetic genus-two fixtures `(p,r)=(11,233),
(31,179),(53,2719)` from `wagner_differential_crossfield.py`, source
SHA-256 `0c4932895acd9cc966a8bc3dab024b7110bf651f346cac5850ea3ba1461d054a`.
Its class enumeration uses `wagner_partition_control.py`, SHA-256
`5ceda2fbcc78636f88a23f9590985ea2fa6ef55939e826ebfaabe531ca074a1c`,
and `toy_jacobian.py`, SHA-256
`bcda4b8d773c537250df131b46e2b1117c5c1a95d19c425a3685cd2bd2062a9e`.
These are toy groups, not challenge targets. [pcc:unverified]

For each verified cyclic subgroup, label scalar index `i=0,...,r-1`
with eight buckets using seven fixed families: hidden-scalar interval
`min(7,8*i//r)` (oracle positive control), Mumford `u0`, `u1`,
`u0+3*u1`, `v0`, and `v1` coefficients reduced modulo eight, and a
balanced hash control. The hash control sorts scalar indices by
`SHA256(UTF8("bucket-energy/v1|"+str(p)+"|"+str(i)))`, breaking ties
by index, and gives sorted rank modulo eight. It is deterministic;
there is no PRNG, seed or independent replicate. Scalar indices
are used only to perform exact cyclic group addition in the
diagnostic, never as a computable candidate filter. Each family is
measured on the same complete subgroup. [pcc:unverified]

For each bucket `A`, enumerate all ordered pairs `(a,b) in A^2`,
record `M=|A|`, `|A+A|`, and
`E(A)=sum_x #{(a,b):a+b=x}^2`. Report raw integer values and the
family medians of `|A+A|/M` and `E(A)/M^3`. No timing comparison is
made. The necessary controlled-carry gate is energy of order `M^3`
and sumset of order `M`; this finite control tests only these two
quantities. [pcc:unverified]

Predictions fixed before measurement: on the order-2719 fixture,
the hidden-scalar interval median has `|A+A|/M<2.1` and
`E(A)/M^3>0.55`; every Mumford family and the balanced hash has
median `|A+A|/M>7` and `E(A)/M^3<0.25`. A coordinate family outside
either latter bound is a counterexample to the prediction and must
be reported. Smaller fixtures are replications with no numeric
threshold. The single run has a 120-second wall cap and preserves
stdout, stderr, exit status, and last stage on timeout or failure.
No asymptotic inference follows. [pcc:unverified]

Freeze protocol and script in a pushed commit, push a complete resume
checkpoint, and pass `scripts/checkpoint.sh gate` before running:

~~~sh
timeout 120s python3 experiments/prime-field-subexponential/wagner_bucket_energy.py > experiments/prime-field-subexponential/wagner_bucket_energy.json 2> experiments/prime-field-subexponential/wagner_bucket_energy.stderr
~~~

Replay successful stdout and stderr byte-for-byte and push a post-run
checkpoint. [pcc:unverified]
