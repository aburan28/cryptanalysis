import json, numpy as np
from collections import Counter
from e1_lib import load_lmfdb_g4
lmf = load_lmfdb_g4('/Volumes/SSD990/llm/tmp/opencode/hyperiso/avfq_smallq.tsv', 5)
hmap = {r['e']: r['hyp'] for r in lmf}; lab = {r['e']: r['label'] for r in lmf}
es = []
for s in (11, 12):
    for c in json.load(open('samples_q5_hyp_s%d.json' % s))['curves']: es.append(tuple(c['e']))
cnt = Counter(es); n = len(es); H = sum(hmap.values())
print("n=%d H=%d pairs=%d" % (n, H, sum(v*(v-1)//2 for v in cnt.values())))
# expected pairs per class under LMFDB, compare with observed pairs per class, aggregated by LMFDB h
byh = {}
for w, v in cnt.items():
    h = hmap[w]; byh.setdefault(h, [0, 0, 0]); byh[h][0] += 1; byh[h][1] += v; byh[h][2] += v*(v-1)//2
print("LMFDB h | #classes in sample | observed curves | expected curves n*h/H | observed pairs | expected pairs ~ n^2 h^2/(2H^2)")
tot_exp_pairs = 0
for h in sorted(byh):
    ncls, obs, op = byh[h]; ncls_tot = sum(1 for r in lmf if r['hyp'] == h)
    exp = n * h * ncls_tot / H; ep = ncls_tot * (n*h/H)**2/2
    tot_exp_pairs += ep
    print("%3d | %6d (of %6d) | %6d | %8.1f | %6d | %8.1f" % (h, ncls, ncls_tot, obs, exp, op, ep))
print("total expected pairs (Poisson approx, with replacement):", tot_exp_pairs)
top = sorted(cnt.items(), key=lambda kv: -kv[1])[:12]
print("top classes in sample: (sample count, LMFDB hyp_count, label)")
for w, v in top: print("  ", v, hmap[w], lab[w], w)
# top LMFDB classes
print("top LMFDB classes: (hyp_count, sample count, label)")
for r in sorted(lmf, key=lambda r: -r['hyp'])[:12]: print("  ", r['hyp'], cnt.get(r['e'], 0), r['label'])
