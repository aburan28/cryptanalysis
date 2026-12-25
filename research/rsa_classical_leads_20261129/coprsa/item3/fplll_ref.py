#!/usr/bin/env python3
"""fplll LLL reference arm on the identical integer lattice (read from the file coprsa_dim41 wrote).
usage: fplll_ref.py INSTANCE   (stage JSON lines on stdout, same stages as coprsa_dim41).
Local development check, not a benchmark record, [pcc:unverified]."""
import json, sys, time, hashlib, os, resource
from fpylll import IntegerMatrix, LLL, FPLLL
HERE = os.path.dirname(os.path.abspath(__file__))
inst = sys.argv[1]
man = json.load(open(f"{HERE}/seeds.json"))
cell = next(c for c in man["cells"] if c["instance"] == inst)
u = cell["unknown_bits_u"]
src = man["public_instance"] if inst == "rsa155" else man["synthetic_instance"]
n, p = int(src["n"] if "n" in src else src["n"]), int(src["p"])
emit = lambda d: print(json.dumps(d), flush=True)
text = open(f"{HERE}/work/{inst}_export.lattice.txt").read()
rows = [[int(x) for x in l.split()] for l in text.splitlines()]
t0 = time.perf_counter()
A = IntegerMatrix.from_matrix(rows)
emit(dict(stage="constructed", arm="fplll_lll_reference", dim=len(rows), lattice_sha256=hashlib.sha256(text.encode()).hexdigest(),
          max_entry_bits=max(abs(x).bit_length() for r in rows for x in r), matrix_conversion_wall_s=time.perf_counter() - t0,
          fpylll="0.6.4", fplll_version=getattr(FPLLL, "get_version", lambda: "?")()))
w0, c0 = time.perf_counter(), time.process_time()
LLL.reduction(A, delta=0.99)
wall, cpu = time.perf_counter() - w0, time.process_time() - c0
emit(dict(stage="reduced", arm="fplll_lll_reference", status="ok", reduce_wall_s=wall, reduce_cpu_s=cpu, delta=0.99, eta=0.51))
red = [[int(A[i, j]) for j in range(A.ncols)] for i in range(A.nrows)]
rtext = "\n".join(" ".join(map(str, r)) for r in red) + "\n"
open(f"{HERE}/work/{inst}_fplll.reduced.txt", "w").write(rtext)
exact = LLL.is_reduced(A, delta=0.99)
emit(dict(stage="certified", arm="fplll_lll_reference", lll_reduced_exact_fplll_is_reduced=bool(exact), reduced_sha256=hashlib.sha256(rtext.encode()).hexdigest()))
# Known-answer instrument check (NOT an attack): the first reduced vector, read as a polynomial g(x) with
# g(x0)=0 for the true x0, must vanish at x0 = p - (p>>u)<<u; coefficients are c_k = v_k / X^k.
x0 = p - ((p >> u) << u)
v = red[0]
coeffs = []
exact_div = True
for k, e in enumerate(v):
    q, r = divmod(e, 1 << (u * k)); exact_div &= (r == 0); coeffs.append(q)
val = 0
for c in reversed(coeffs): val = val * x0 + c
emit(dict(stage="recovered", arm="fplll_lll_reference", first_vector_exact_poly=exact_div, first_vector_vanishes_at_true_x0=(val == 0),
          note="known-answer check, not an independent root search; p*q=N recovery is only run for the Rust arms",
          b0_log2=0.5 * __import__("math").log2(sum(x * x for x in v)),
          ru_maxrss_kb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
