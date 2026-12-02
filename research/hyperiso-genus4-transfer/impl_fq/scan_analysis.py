# Analyze the hitting scans: non-trivial J0 hits per prime, the two-prime intersection, and the (A1) comparison.
import re, sys
def parse(f):
    txt = open(f).read()
    hits = re.findall(r"NON-TRIVIAL J0: '(.*?)' nz=(\d+) per-coset=(\[.*?\])", txt)
    progs = re.findall(r"PROGRESS (\d+) (\d+)s (\{.*\})", txt)
    steps = int(progs[-1][0]) if progs else 0
    return hits, steps, txt
A = parse("walk_scan19.log"); B = parse("walk_scan59.log")
for name, (hits, steps, txt) in (("q=19", A), ("q=59", B)):
    print("%s: %d steps processed; %d non-trivial J0 hits" % (name, steps, len(hits)))
    for h in hits: print("   %-40s nz=%s per-coset=%s" % h)
ha = {h[0] for h in A[0]}; hb = {h[0] for h in B[0]}
print("\ntwo-prime intersection: %d words: %s" % (len(ha & hb), sorted(ha & hb)))
print("only q=19: %s" % sorted(ha - hb))
print("only q=59: %s" % sorted(hb - ha))
# (A1) comparison: density of non-hyperelliptic Jacobians among ppavs ~ (1/2) q^{-c(4)} = 0.5/q.
# Here the hits are hyperelliptic-pattern (nz=126); report the rate and the 0.5/q reference.
for name, steps, n in (("q=19", A[1], len(A[0])), ("q=59", B[1], len(B[0]))):
    q = 19 if name == "q=19" else 59
    if steps: print("%s rate = %d/%d = %.2f %%; reference 0.5/q = %.2f %%" % (name, n, steps, 100.0*n/steps, 100.0*0.5/q))
