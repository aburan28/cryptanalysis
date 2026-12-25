import json, random
out = {}
for q in (19, 23, 31):
    K = GF(q); R.<x> = PolynomialRing(K)
    random.seed(int(100+q))
    inst = []
    seen = set()
    tries = 0
    while len(inst) < 12 and tries < 200:
        tries += 1
        a = sorted(random.sample(range(q), 9))
        f = prod(x - t for t in a)
        if f.gcd(f.derivative()) != 1: continue
        try:
            H = HyperellipticCurve(f)
            wp = H.frobenius_polynomial()
            counts = [int(c) for c in H.count_points(3)]
        except Exception:
            continue
        key = str(wp)
        rec = {"a": a, "counts": counts, "weil": str(wp)}
        if key not in seen:
            seen.add(key); inst.append(rec)
    out[str(q)] = inst
    print("q=%d: %d distinct Weil classes among %d curves" % (q, len(seen), len(inst)))
    for r in inst[:4]:
        print("   a=%s #H=%s" % (r["a"], r["counts"]))
json.dump(out, open("instances.json","w"), indent=1)
