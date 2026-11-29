#!/usr/bin/env python3
"""Independent reducedness check of reduced bases with fpylll LLL.is_reduced (delta 0.99) and sha256 vs the Rust stage lines.
Local development check, not a benchmark record, [pcc:unverified]."""
import sys, json, time, hashlib
sys.set_int_max_str_digits(0)
from fpylll import IntegerMatrix, LLL
out = []
for path in sys.argv[1:]:
    text = open(path).read()
    rows = [[int(x) for x in l.split()] for l in text.splitlines()]
    A = IntegerMatrix.from_matrix(rows)
    t = time.perf_counter()
    r = LLL.is_reduced(A, delta=0.99)
    d = dict(file=path.split("/")[-1], sha256=hashlib.sha256(text.encode()).hexdigest(), dim=len(rows),
             max_bits=max(abs(x).bit_length() for r_ in rows for x in r_), fpylll_is_reduced_delta_0_99=bool(r), check_wall_s=time.perf_counter() - t)
    print(json.dumps(d), flush=True); out.append(d)
