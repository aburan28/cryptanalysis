import os
from collections import Counter
RUNS = {("c1", 19): "censusR_19", ("c1", 31): "censusR_31", ("c1", 59): "censusR_59", ("c2", 31): "censusR2_31", ("c2", 59): "censusR2_59",
        ("c3", 19): "censusR3_19", ("c3", 31): "censusR3_31", ("c3", 59): "censusR3_59", ("c4", 31): "censusR4_31", ("c4", 59): "censusR4_59"}
H = {}; N = {}; DONE = {}
for k, f in RUNS.items():
    hits = {}; prog = 0; done = None
    for line in open(f + ".txt"):
        p = line.rstrip("\n").split("\t")
        if p[0] == "J0": hits[p[2]] = p[1]
        elif p[0].startswith("PROGRESS"): prog = max(prog, int(p[0].split()[1]))
        elif p[0].startswith("DONE"): done = line.strip(); prog = 2295
    H[k] = hits; N[k] = prog; DONE[k] = done
per = Counter(); pern = Counter()
for k in RUNS: per[k[1]] += len(H[k]); pern[k[1]] += N[k]
print("kernels processed per run:", {("%s@%d" % k): N[k] for k in RUNS})
print("hit rate per prime: %s" % {p: "%d/%d = %.2f%% (1/p = %.2f%%)" % (per[p], pern[p], 100.0 * per[p] / pern[p], 100.0 / p) for p in sorted(per)})
tot = sum(len(v) for v in H.values()); totn = sum(N.values()); print("overall: %d hits / %d (kernel, prime) pairs = %.2f %%" % (tot, totn, 100.0 * tot / totn))
for c, ps in (("c1", (19, 31, 59)), ("c2", (31, 59)), ("c3", (19, 31, 59)), ("c4", (31, 59))):
    nmin = min(N[(c, p)] for p in ps)
    sets = {p: set(H[(c, p)]) for p in ps}; union = set.union(*sets.values())
    multi = {w: [p for p in ps if w in sets[p]] for w in union if sum(1 for p in ps if w in sets[p]) >= 2}
    print("%s: all runs have processed >= %d kernels ; hits per prime %s ; kernels J0 at >= 2 primes: %s ; nz=126 hits: %s ; DONE: %s" % (c, nmin, {p: len(sets[p]) for p in ps}, multi, [(w, p) for p in ps for w in H[(c, p)] if H[(c, p)][w] == "nz=126"], [DONE[(c, p)][:60] if DONE[(c, p)] else None for p in ps]))
