"""TASK B v3: (2,2)-isogeny graphs of genus-2 curves over F_3 and F_5.

All curve keys are 7-tuples (canonical padded coefficient vectors).
Vertices: all F_q-isomorphism classes of genus-2 curves (complete enumeration,
validated exactly against LMFDB per-class counts).
Edges: F_q-rational Richelot (2,2)-isogenies with Frobenius-stable Lagrangian
kernel.  The Bezoutian formula (validated in Task A) computes the codomain when
delta != 0 (up to quadratic twist, resolved by the same-Weil-class constraint).
delta = 0 kernels are NOT dropped blindly: their edges are recovered from the
dual side (the dual of an F_q-rational (2,2)-isogeny is F_q-rational with a
Jacobian codomain), so the undirected graph is the symmetrisation of the
recorded directed edges.  A kernel-accounting identity per curve measures any
remaining unrecorderable (both-sides delta=0) edges.
"""
import sys, json, math
from collections import defaultdict
sys.path.insert(0, '.')
from richlib import *

OUT = open('/Volumes/SSD990/llm/tmp/opencode/hyperiso/evidence_e2/taskB_log.txt', 'w')
def log(s):
    print(s); OUT.write(s + '\n'); OUT.flush()

def perm_of_type(parts):
    perm = []; start = 0
    for p in sorted(parts, reverse=True):
        cyc = list(range(start, start + p))
        for i in range(p): perm.append(cyc[(i + 1) % p])
        start += p
    return perm

def factorial(n):
    r = 1
    for i in range(1, n + 1): r *= i
    return r

def z_lambda(parts):
    z = 1
    for v in set(parts):
        z *= (v ** parts.count(v)) * factorial(parts.count(v))
    return z

tab = expected_stable_by_type()
ok = True; tot = 0
for parts, (n_st, n_sp) in tab.items():
    st, sp = stable_synthemes(perm_of_type(parts))
    if (len(st), len(sp)) != (n_st, n_sp): ok = False
    tot += (720 // z_lambda(parts)) * n_st
log(f"[check] stable-syntheme table verified: {ok}; Burnside sum = {tot} (= 720)")

def poly_from_vec7(v):
    v = list(v)
    while v and v[-1] == 0: v.pop()
    return v

def canon_one(q, mats, F):
    vec = tuple(list(F) + [0] * (7 - len(F)))
    return min({apply_mat(q, m, vec) for (_, _, m) in mats})

def roots_and_rho(q, F, facs):
    L = 1
    for f in facs:
        d = len(f) - 1
        L = L * d // math.gcd(L, d)
    K = make_field(q, L)
    fp = [K.from_int(c) for c in F]
    pts = [e for e in iter_elements(K) if peval(K, fp, e) == K.zero]
    assert len(pts) == pdeg(F)
    if pdeg(F) == 5: pts.append(None)
    index = {p: i for i, p in enumerate(pts)}
    return K, pts, [len(pts) - 1 if p is None else index[K.frob(p)] for p in pts]

def synq(K, pts, syn):
    out = []
    for (i, j) in (tuple(s) for s in syn):
        pi, pj = pts[i], pts[j]
        if pi is None or pj is None:
            r = pj if pi is None else pi
            out.append((K.zero, K.one, K.neg(r)))
        else:
            out.append((K.one, K.neg(K.add(pi, pj)), K.mul(pi, pj)))
    return out

def splits_into_elliptic(a1, a2, q):
    for b in range(-10, 11):
        if 2 * q + b * (a1 - b) == a2: return True
    return False

LMFDB = defaultdict(list)
for line in open('/Volumes/SSD990/llm/tmp/opencode/hyperiso/avfq_smallq.tsv'):
    parts = line.rstrip('\n').split('\t')
    if parts[1] == 'label': continue
    g, q = int(parts[2]), int(parts[3])
    if g != 2 or q not in (3, 5): continue
    coeffs = parts[4].split()
    LMFDB[q].append((parts[1], int(coeffs[1]), int(coeffs[2]),
                     int(parts[7]) if parts[7] != '\\N' else -1))

for q in (3, 5):
    Fq = PrimeField(q)
    NU = [n for n in range(1, q) if not Fq.is_square(n)][0]
    log(f"\n########## q = {q} ##########")
    mats = transform_matrices(q)
    classes = canon_and_orbits(q, mats)
    canons = sorted(classes.keys())
    log(f"curve classes (complete enumeration): {len(canons)}")

    weil = {}
    curves_by_class = defaultdict(list)
    for c7 in canons:
        F = poly_from_vec7(c7)
        (a1, a2), _ = weil_poly_from_curve(Fq, F)
        weil[c7] = (a1, a2)
        curves_by_class[(a1, a2)].append(c7)
    for sign in (1, -1):
        mine = {(sign * a1, a2): len(v) for (a1, a2), v in curves_by_class.items()}
        lmf = {(a, b): jc for (_, a, b, jc) in LMFDB[q] if jc > 0}
        if mine == lmf:
            log(f"[V] LMFDB per-class curve counts match EXACTLY (sign {sign})")
    log(f"isogeny classes containing curves: {len(curves_by_class)}")

    # ---------- pass 1: kernel lists with candidate codomains ----------
    kern = {}    # c7 -> list of (si, tier, delta0, cands or None)
    per_curve = {}
    anomalies = []
    for c7 in canons:
        F = poly_from_vec7(c7)
        facs = factor_degrees(Fq, F)
        ctype = tuple(sorted([len(f) - 1 for f in facs] + ([1] if pdeg(F) == 5 else []),
                             reverse=True))
        st_exp, sp_exp = tab.get(ctype, (0, 0))
        if st_exp == 0:
            kern[c7] = []
            per_curve[c7] = dict(type=list(ctype), stable=0, splittable=0, delta0=0)
            continue
        K, pts, rho = roots_and_rho(q, F, facs)
        stable, splittable = stable_synthemes(rho)
        assert len(stable) == st_exp and len(splittable) == sp_exp
        kl = []
        for si in stable:
            f3 = synq(K, pts, SYNTHEMES[si])
            (g, delta) = richelot_g(K, *f3)
            if delta == K.zero:
                kl.append((si, 0, True, None)); continue
            sext = [K.one]
            for g_ in g: sext = pmul(K, sext, list(g_))
            sext = pscale(K, sext, K.inv(delta))
            assert all(K.is_const(c) for c in sext)
            G = poly_from_vec7([K.int_of(c) for c in sext])
            tier = 1 if si in splittable else 2
            if pdeg(G) < 5 or not is_squarefree(Fq, G):
                anomalies.append(("nonsquarefree-codomain", list(c7), si)); continue
            cands = []
            for GG in (G, [Fq.mul(NU, c) for c in G]):
                cG = canon_one(q, mats, GG)
                if weil.get(cG) == weil[c7]: cands.append(cG)
            if not cands:
                anomalies.append(("no-in-class-codomain", list(c7), si)); continue
            kl.append((si, tier, False, cands))
        kern[c7] = kl
        per_curve[c7] = dict(type=list(ctype), stable=len(stable),
                             splittable=len(splittable),
                             delta0=sum(1 for k in kl if k[2]))

    # ---------- pass 2: edge selection; POLICY for twist-ambiguous (a1=0) cases
    # is parameterised: 'nonself' prefers the non-self candidate (connects more),
    # 'self' prefers the self candidate (connects less).  True graph is between.
    for POLICY in ('nonself', 'self'):
        directed = []
        stats = defaultdict(int)
        unresolved = 0
        for c7, kl in kern.items():
            for (si, tier, d0, cands) in kl:
                if cands is None: continue
                if len(cands) == 1:
                    tgt = cands[0]
                else:
                    stats['twist_sign_ambiguous'] += 1
                    if POLICY == 'nonself':
                        ns = [c for c in cands if c != c7]
                        tgt = ns[0] if ns else cands[0]
                    else:
                        sf = [c for c in cands if c == c7]
                        tgt = sf[0] if sf else cands[0]
                stats['edge_tier%d' % tier] += 1
                if tgt == c7: stats['selfloop'] += 1
                directed.append((c7, tgt, tier, tgt == c7, si))
        if POLICY == 'nonself':
            directed_main = directed; stats_main = dict(stats)
            continue

    directed = directed_main
    stats = defaultdict(int, stats_main)
    # second policy graph for comparison
    def graph_stats(directed_edges):
        adj = defaultdict(set)
        for (s, t, tier, sl, si) in directed_edges:
            adj[s].add(t); adj[t].add(s)
        res = []
        for (w, curves) in sorted(curves_by_class.items(), key=lambda kv: (-len(kv[1]), kv[0])):
            seen = set(); comps = []
            for v0 in curves:
                if v0 in seen: continue
                stack = [v0]; seen.add(v0); comp = []
                while stack:
                    u = stack.pop(); comp.append(u)
                    for v2 in adj.get(u, ()):
                        if v2 not in seen: seen.add(v2); stack.append(v2)
                comps.append(comp)
            nedges = sum(len(adj[v]) for v in curves) // 2
            res.append(dict(weil=list(w), ncurves=len(curves), nedges=nedges,
                            ncomp=len(comps), largest=max(len(c) for c in comps),
                            connected=(len(comps) == 1)))
        return res

    log(f"directed kernel-edges: tier1={stats['edge_tier1']}, tier2={stats['edge_tier2']}, "
        f"selfloops={stats['selfloop']}, delta0-kernels (non-Jacobian codomain: product or "
        f"Weil restriction)={sum(per_curve[c]['delta0'] for c in per_curve)}, "
        f"twist-ambiguous (a1=0 classes)={stats['twist_sign_ambiguous']}")
    log(f"anomalies: {len(anomalies)} {anomalies[:4]}")

    # ---------- reverse consistency + accounting ----------
    outd = defaultdict(int); ind = defaultdict(int)
    mutual = defaultdict(int)
    dset = defaultdict(set)
    for (s, t, tier, sl, si) in directed:
        outd[s] += 1; ind[t] += 1; dset[s].add(t)
    for (s, t, tier, sl, si) in directed:
        if s in dset.get(t, ()): mutual[s] += 1
    nbad = sum(1 for (s, t, _, _, _) in directed if s not in dset.get(t, ()))
    log(f"[check] reverse-edge consistency: {len(directed)-nbad}/{len(directed)}")

    # accounting: unaccounted = delta=0 kernels whose dual is also unrecorded
    # (= non-Jacobian codomains: Weil restriction / product) + ambiguity artifacts
    unacc_nonsplit = 0; neg = 0
    for c7 in canons:
        S = per_curve[c7]['stable']
        if S == 0: continue
        unacc = S - outd[c7] - (ind[c7] - mutual[c7])
        if unacc < 0: neg += 1
        else: unacc_nonsplit += unacc
    d0k = sum(per_curve[c]['delta0'] for c in per_curve)
    log(f"[check] kernel accounting: unaccounted kernels = {unacc_nonsplit} "
        f"(all should be delta=0, i.e. non-Jacobian codomains; total delta0 kernels = {d0k}; "
        f"negative accounting artifacts from ambiguity routing: {neg})")

    result = graph_stats(directed)
    result_self = graph_stats(None) if False else None
    # recompute second policy graph
    directed_alt = []
    for c7, kl in kern.items():
        for (si, tier, d0, cands) in kl:
            if cands is None: continue
            if len(cands) == 1:
                tgt = cands[0]
            else:
                sf = [c for c in cands if c == c7]
                tgt = sf[0] if sf else cands[0]
            directed_alt.append((c7, tgt, tier, tgt == c7, si))
    result_alt = graph_stats(directed_alt)

    json.dump(dict(q=q, classes=result, classes_selfpolicy=result_alt,
                   per_curve={','.join(map(str, k)): v for k, v in per_curve.items()},
                   stats={k: int(v) for k, v in stats.items()},
                   anomalies=anomalies,
                   unacc_nonsplit=int(unacc_nonsplit), neg=int(neg),
                   directed=[[list(s), list(t), tier, sl, si]
                             for (s, t, tier, sl, si) in directed],
                   canons=[list(c) for c in canons],
                   weil={','.join(map(str, k)): list(v) for k, v in weil.items()}),
              open(f'/Volumes/SSD990/llm/tmp/opencode/hyperiso/evidence_e2/taskB_q{q}.json', 'w'))

    for (tag, res) in (('prefer-nonselfloop', result), ('prefer-selfloop', result_alt)):
        nconn = sum(1 for r in res if r['connected'])
        worst = max(res, key=lambda r: r['ncomp'])
        log(f"[{tag}] classes: {len(res)}; connected by (2,2) alone: {nconn} "
            f"({100.0*nconn/len(res):.1f}%); worst class Weil={worst['weil']}: "
            f"{worst['ncurves']} curves, {worst['ncomp']} components (largest {worst['largest']})")
    buckets = defaultdict(lambda: [0, 0])
    for r in result:
        b = 1 if r['ncurves'] == 1 else (2 if r['ncurves'] <= 3 else
                                         (3 if r['ncurves'] <= 8 else 4))
        buckets[b][0] += 1; buckets[b][1] += 1 if r['connected'] else 0
    names = {1: 'size 1   ', 2: 'size 2-3 ', 3: 'size 4-8 ', 4: 'size >8  '}
    log("  connected fraction by class size (prefer-nonselfloop policy):")
    for b in sorted(buckets):
        n, c = buckets[b]
        log(f"  {names[b]}: {c}/{n} connected ({100.0*c/n:.0f}%)")
log("\n[done] taskB v3")
