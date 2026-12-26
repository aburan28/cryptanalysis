# Literal probes of the retained delta-one phase-3 branch

Status: exploratory, `[pcc:unverified]`. The [protocol](GC14_PHASE3_LITERALS_PROTOCOL.md), [manifest](GC14_PHASE3_LITERALS_MANIFEST.json), source, exact input and binary were committed before execution. The 9-step positive control returned a direct and IR-verified pair. The parsed input reproduced its primary-bit census `[0,0,1413,187]` and propagated without contradiction.

The complete panel tested 2,501 allowed singleton pair values over primary A, E and W bits in 3.425 seconds. Full propagation refuted 82 values. Both possible values of 35 equal bits were individually refuted, including `E3` bit 30 (`00` and `11`), so that pair of probes alone refutes the parsed signed branch. This agrees with its earlier 36-decision exhaustive continuation. The remaining 12 refuted values are one-sided. The raw JSON lists every refuted value. Parsing had discarded auxiliary conditions and 381 two-bit edges, so this result applies to the weaker parsed branch and therefore also refutes the original retained signed branch; it says nothing about other delta-one signed characteristics.

The root-level panel had no refutations, whereas this signed branch has many. Failed-literal propagation is therefore potentially useful after phase-1/2 signing, though a full 2,501-probe scan costs far more than the 0.050-second continuation of this one branch. The next test should cap the probe count and compare actual search cost on new signed branches; this result alone does not justify adding full scans to the solver. No new local pair was found, and the verified SHA-256 semi-free-start count remains 25 steps.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc14_phase3_literals/stdout.jsonl` | `08739e8a33af7cb138a354a530ba998fdde81fc3e7c80dcf765685b1eb7bc7b5` |
| `runs/gc14_phase3_literals/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc14_phase3_literals/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
