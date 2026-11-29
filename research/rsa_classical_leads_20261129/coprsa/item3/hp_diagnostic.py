#!/usr/bin/env python3
"""Why the lll_reduce_hp output at dim 41 cannot be LLL-reduced, from sizes alone (no GS needed), and what fpylll is_reduced said.
Local development check, not a benchmark record, [pcc:unverified]."""
import json, math, sys
sys.set_int_max_str_digits(0)
man = json.load(open("seeds.json"))
inst = sys.argv[1] if len(sys.argv) > 1 else "rsa155"
c = next(c for c in man["cells"] if c["instance"] == inst)
n = int((man["public_instance"] if inst == "rsa155" else man["synthetic_instance"])["n"]); m, u = c["m"], c["unknown_bits_u"]
log2_det = m * (m + 1) / 2 * math.log2(n) + sum(range(0, 2 * m + 1)) * u   # lattice is triangular: diag N^(m-i) X^i (i<=m), X^(m+j) (j=1..m)
dim = 2 * m + 1
def lognorms(path):
    out = []
    for l in open(path):
        v = [int(x) for x in l.split()]
        mx = max(abs(x) for x in v)
        b = mx.bit_length()
        top = (mx >> max(b - 60, 0)) if b > 60 else mx
        s = sum((abs(x) >> max(b - 60, 0)) ** 2 / float(top) ** 2 if top else 0 for x in v)  # sum (x/mx)^2
        out.append(math.log2(top) + max(b - 60, 0) + 0.5 * math.log2(s))
    return out
res = {"log2_det_exact_triangular": log2_det, "dim": dim}
# Lovasz with delta=0.99 and |mu|<=1/2: |b*_{i+1}|^2 >= (0.99-0.25)|b*_i|^2, i.e. >= -0.2158 bits per step.
step = 0.5 * math.log2(0.99 - 0.25)
for name, path in (("compress", f"work/{inst}_lll_compress.reduced.txt"), ("fplll", f"work/{inst}_fplll.reduced.txt"), ("hp", f"work/{inst}_lll_reduce_hp.reduced.txt")):
    ln = lognorms(path)
    b1 = ln[0]
    # minimal possible sum of log2 |b*_i| if the profile starts at |b_1| = |b*_1| and drops at most |step| per index
    lower = sum(b1 + step * i for i in range(dim))
    res[name] = dict(log2_norm_b1=b1, log2_norm_rows_min=min(ln), log2_norm_rows_max=max(ln),
                     sum_log2_row_norms=sum(ln), min_possible_log2_det_if_delta0_99_reduced_from_b1=lower,
                     delta_reduced_possible_by_volume=bool(lower <= log2_det + 1e-6))
print(json.dumps(res, indent=1))
json.dump(res, open(f"hp_diagnostic_{inst}.json", "w"), indent=1)
