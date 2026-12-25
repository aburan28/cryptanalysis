#!/usr/bin/env python3
"""POST-HOC addendum (written after the first 512-bit panel results were seen):
small-modulus positive controls for lll_reduce_hp, same policy and base seed as seeds.json.
seeds.json is not modified.  Role: positive_control_small."""
import hashlib, json, math
base = json.load(open("seeds.json"))
POLICY, BASE = base["policy"], base["base_seed_hex"]
def seed(s): return hashlib.sha256(f"{POLICY}|{BASE}|{s}".encode()).hexdigest()
def reach(log2n, log2p, m, t, delta=0.99):
    d = m + t + 1; c = math.log2(4 / (4 * delta - 1))
    slack = m * log2p - 0.5 * math.log2(d) - (d - 1) / 4 * c - log2n * m * (m + 1) / (2 * d)
    return 2 * slack / (d - 1)
cells = []
for bits in (128, 192, 256, 384):
    for m in (3, 4):
        u = int(reach(bits - 0.3, bits / 2 - 0.1, m, m)) - 8
        k = bits // 2 - u
        for rep in range(3):
            stream = f"coprsa/{bits}/{m}/{k}/{rep}"; inst = f"coprsa/{bits}/inst/{rep}"
            order = ["lll_hp", "compress", "lll_f64"]; order = order if rep % 2 == 0 else order[::-1]
            cells.append(dict(cell_id=f"positive_control_small:{stream}", stream=stream, instance_stream=inst,
                              instance="syn", bits=bits, m=m, k=k, replicate=rep, role="positive_control_small",
                              arm_order=order, cell_seed_hex=seed(stream), instance_seed_hex=seed(inst)))
out = dict(policy=POLICY, study_id=base["study_id"] + "-addendum-posthoc", base_seed_hex=BASE,
           note="post-hoc addendum, written after the first 512-bit results were seen", cells=cells)
json.dump(out, open("seeds_addendum.json", "w"), indent=1)
print(len(cells), [(c['bits'], c['m'], c['k']) for c in cells[::3]])
