# Relation certificate on the START state for every (curve, prime, basis) used by the censuses.
import sys, os
sys.path.insert(0, "/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_fq/core")
import theta_maps as T, riemann as R, schottky as SCH
head = open("walk_rand3.sage").read().split("insts = R.random_instances(int(13), int(24))")[0]
cases = [("", 19, "c1"), ("", 31, "c1"), ("", 59, "c1"), ("_b", 31, "c2"), ("_b", 59, "c2"), ("_c", 19, "c3"), ("_c", 31, "c3"), ("_c", 59, "c3"), ("_d", 31, "c4"), ("_d", 59, "c4"), ("_S", 59, "c1 S-basis")]
for (suf, p, name) in cases:
    h = head.replace("../impl_m3/transport_pairs.json", "../impl_m3/transport_pairs%s.json" % suf).replace("../impl_m3/g4_data.json", "../impl_m3/g4%s_data.json" % suf.strip("_")).replace("P = 19", "P = %d" % p)
    fn = "cert_defs_%s_%d.sage" % (suf.strip("_") or "c1", p); open(fn, "w").write(h)
    import importlib
    ns = {}
    try:
        load(fn)
    except Exception as e:
        print(name, "p=%d" % p, "LOAD ERROR", str(e)[:100]); continue
    summ = R.checker(T.Q_from_V16(V16), R.random_instances(int(777), int(200)))
    J = SCH.J_of(V16)[0]
    print("%-14s p=%d  start: violations %d / %d non-degenerate instances ; J(start) == 0 ? %s ; nonzero %d" % (name, p, summ["n_violations"], summ["n_instances"] - summ["n_degenerate"], J == 0, sum(1 for al in range(16) for be in range(16) if V16[al][be] != 0)))
    os.remove(fn)
