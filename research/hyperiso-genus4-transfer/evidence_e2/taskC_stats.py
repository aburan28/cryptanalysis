"""TASK C: rational-kernel statistics from the taskB JSONs.
- distribution of #stable synthemes (rational Lagrangians) and #splittable
  (rational Richelot splittings) per curve, by Frobenius cycle type
- fraction of curves with >= 1 rational kernel, overall (even model, theory
  416/720 = 0.5778) and among curves with a rational Weierstrass point
  (odd model, theory 56/120 = 0.4667);  mean #stable (theory: exactly 1)
- distribution of #(2,2)-neighbours per curve
- disconnected classes vs 2-torsion structure (classes where no curve has any
  rational kernel; classes with kernels but still disconnected)
"""
import json, sys
from collections import defaultdict, Counter

for q in (3, 5):
    D = json.load(open(f'/Volumes/SSD990/llm/tmp/opencode/hyperiso/evidence_e2/taskB_q{q}.json'))
    pc = D['per_curve']; classes = D['classes']; directed = D['directed']
    n = len(pc)
    # neighbours (symmetrised, no self-loops)
    nbr = defaultdict(set)
    for (s, t, tier, sl, si) in directed:
        if not sl:
            nbr[','.join(map(str, s))].add(','.join(map(str, t)))
            nbr[','.join(map(str, t))].add(','.join(map(str, s)))
    # Weil polynomial per curve (for class lookup)
    weil = D['weil']
    stab = Counter(); split = Counter(); deg = Counter()
    n_st_pos = 0; n_odd = 0; n_odd_pos = 0
    for k, v in pc.items():
        stab[v['stable']] += 1; split[v['splittable']] += 1
        deg[len(nbr.get(k, ()))] += 1
        has_rwp = any(p == 1 for p in v['type'])   # rational Weierstrass point
        if has_rwp: n_odd += 1
        if v['stable'] > 0:
            n_st_pos += 1
            if has_rwp: n_odd_pos += 1
    print(f"\n===== q = {q}: {n} curves, {len(classes)} isogeny classes =====")
    print(f"#stable synthemes (rational Lagrangians) per curve: {dict(sorted(stab.items()))}")
    print(f"#rational splittings (tier-1 capable) per curve:    {dict(sorted(split.items()))}")
    print(f"#(2,2)-neighbours per curve (no self-loops):        {dict(sorted(deg.items()))}")
    print(f"mean #stable = {sum(k*c for k,c in stab.items())/n:.4f} (theory: exactly 1)")
    print(f"P(>=1 rational kernel) = {n_st_pos}/{n} = {n_st_pos/n:.4f} "
          f"(theory, even model, q->inf: 416/720 = 0.5778)")
    print(f"  among curves with a rational Weierstrass point: {n_odd_pos}/{n_odd} = "
          f"{n_odd_pos/n_odd:.4f} (theory, odd model: 56/120 = 0.4667)")
    # disconnected classes vs 2-torsion
    dis = [c for c in classes if not c['connected']]
    zero_edge = [c for c in dis if c['nedges'] == 0]
    no_kernel = 0; some_kernel = 0
    for c in dis:
        w = ','.join(map(str, c['weil']))
        # curves of this class
        ks = [k for k, v in pc.items() if ','.join(map(str, weil[k])) == w]
        if all(pc[k]['stable'] == 0 for k in ks): no_kernel += 1
        else: some_kernel += 1
    print(f"disconnected classes: {len(dis)}; of these with 0 edges: {len(zero_edge)}; "
          f"explained by 2-torsion (no curve has ANY rational kernel): {no_kernel}; "
          f"have rational kernels but still disconnected: {some_kernel}")
    sizes = Counter(c['ncurves'] for c in classes)
    print(f"class sizes: {dict(sorted(sizes.items()))}")
    conn_by = defaultdict(lambda: [0,0])
    for c in classes:
        b = '1' if c['ncurves'] == 1 else ('2-3' if c['ncurves'] <= 3 else
             ('4-8' if c['ncurves'] <= 8 else '>8'))
        conn_by[b][0] += 1; conn_by[b][1] += 1 if c['connected'] else 0
    for b in ('1', '2-3', '4-8', '>8'):
        if b in conn_by:
            t, c = conn_by[b]
            print(f"  size {b:>3}: {c}/{t} connected ({100.0*c/t:.0f}%)")
    tot_curves_in_disc = sum(c['ncurves'] for c in dis)
    print(f"curves in disconnected classes: {tot_curves_in_disc} of {sum(sizes[k]*k for k in sizes)}")
