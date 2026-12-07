"""delta=0 kernels: run the correspondence-identity solver over F_q (the f's of
splittable synthemes are F_q-rational) with FREE kap, and look for squarefree
codomains with matching point counts."""
import sys, math, itertools
sys.path.insert(0, '.')
from richlib import *
from taskA_derive import solve_richelot_identity, product_sextic

for (q, F7) in [(3, [0, 1, 0, 0, 0, 2, 0]), (3, [0, 1, 0, 2, 0, 2, 1]),
                (5, [0, 1, 0, 0, 0, 4, 0])]:
    Fq = PrimeField(q)
    F = [c for c in F7]
    while F and F[-1] == 0: F.pop()
    facs = factor_degrees(Fq, F)
    ctype = tuple(sorted([len(f)-1 for f in facs] + ([1] if pdeg(F) == 5 else []),
                         reverse=True))
    L = 1
    for f in facs:
        d = len(f) - 1
        L = L * d // math.gcd(L, d)
    K = make_field(q, L)
    fp = [K.from_int(c) for c in F]
    pts = [e for e in iter_elements(K) if peval(K, fp, e) == K.zero]
    if pdeg(F) == 5: pts.append(None)
    index = {p: i for i, p in enumerate(pts)}
    rho = [len(pts)-1 if p is None else index[K.frob(p)] for p in pts]
    stable, splittable = stable_synthemes(rho)
    (a1, a2), _ = weil_poly_from_curve(Fq, F)
    tgt_counts = [count_points(Fq, F, i) for i in (1,2,3,4)]
    print(f"\n=== q={q} F={F} type={ctype} weil={(a1,a2)} stable={stable} "
          f"splittable={splittable} counts={tgt_counts}")
    for si in stable:
        fs = []
        okf = True
        for (i, j) in (tuple(s) for s in SYNTHEMES[si]):
            pi, pj = pts[i], pts[j]
            if pi is None or pj is None:
                r = pj if pi is None else pi
                t = (0, 1, K.int_of(K.neg(r)) if K.is_const(K.neg(r)) else None)
            else:
                s2 = K.neg(K.add(pi, pj)); p2 = K.mul(pi, pj)
                t = (1, K.int_of(s2) if K.is_const(s2) else None,
                        K.int_of(p2) if K.is_const(p2) else None)
            if None in t: okf = False
            fs.append(t)
        if not okf:
            print(f"  syntheme {si}: quadratics not all over F_q (tier-2); skip here")
            continue
        (g, delta) = richelot_g(Fq, *fs)
        d0 = (delta == Fq.zero)
        print(f"  syntheme {si}: delta={delta if not d0 else 0} quadratics={fs}")
        if not d0:
            continue
        # solver: free kap, all pairings, all nu
        hits = []
        for pairing in [(0,1,2),(0,2,1),(1,2,0)]:
            for nu in range(1, q):
                for (gsol, kap) in solve_richelot_identity(Fq, fs, pairing, nu):
                    if kap == 0: continue      # need kap != 0 (delta=0 already tried)
                    G0 = product_sextic(Fq, gsol)
                    if pdeg(G0) < 5 or not is_squarefree(Fq, G0): continue
                    for muc in (1, 2, Fq.inv(2)):
                        G = pscale(Fq, G0, muc)
                        if all(count_points(Fq, G, i) == tgt_counts[i-1] for i in (1,2,3,4)):
                            hits.append((pairing, nu, kap, muc, gsol, G))
        print(f"    delta=0: codomain solutions with matching counts: {len(hits)}")
        for h in hits[:2]:
            print("      e.g.", h[0], "nu", h[1], "kap", h[2], "mu", h[3], "G", h[5])
