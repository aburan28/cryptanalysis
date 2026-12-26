# Frozen signed-first diagnostic on the denser panel

The [denser holdout](unique_thinning_elimination_holdout_protocol.md)
timed out at 120 seconds without stage information. Its script computed
the unsigned Groebner basis before the signed one, so the timeout does
not measure the signed target-conditioned solver. This diagnostic uses
the identical fixed `p=31`, first twelve unramified split abscissae,
smaller ordinates, four-point length, and first unique regular target.
It constructs both equation sets but computes only the **signed** basis.
This is a focused change of work order, not a fresh random holdout.
[pcc:unverified]

The script writes flushed stage markers to stderr after panel selection,
equation construction, signed basis computation, and exact grid replay.
It records signed S-pair count, maximum raw S-polynomial degree and term
count, input size, basis, and field zero set using the same SymPy 1.14
Buchberger instrumentation as the parent. The field grid must agree with
the basis on all `30*31` pairs, yield only the planted chart point, and
replay that signed subset to the target. These are correctness criteria.
Completion within the frozen 120-second limit is the finite operational
question. A timeout is censored with the last stage marker retained;
there is no restart or enlarged budget. [pcc:unverified]

Commit this protocol and script, push a complete checkpoint, and pass
`scripts/checkpoint.sh gate` before the command below. If it finishes,
replay its JSON byte-for-byte. The [earlier unsigned trace](unique_thinning_elimination_limit.md)
is a sparse-panel control only. Even a fast signed completion here would
not establish asymptotic `p^{o(1)}` inversion or improve DLP complexity.
[pcc:unverified]

~~~sh
timeout 120s python3 experiments/prime-field-subexponential/unique_thinning_signed_first.py > experiments/prime-field-subexponential/unique_thinning_signed_first.json 2> experiments/prime-field-subexponential/unique_thinning_signed_first.stderr
~~~
