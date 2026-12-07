# Z0: all interval-base logs (enabler artifact)
p = 2147483647; n = 2147487637
F = GF(p); E = EllipticCurve(F, [-3, 21])
G = E.gens()[0]
print("G order:", G.order() == n)
gp.eval("Ep = ellinit([0,0,0,-3,21], %d)" % p)
pts = []
for x in range(1, 1537):
    v = (x^3 - 3*x + 21) % p
    if v == 0: continue
    if kronecker(v, p) == 1:
        y = int(pow(v, (p+1)//4, p))
        if int(y)^2 % p != v: continue
        pts.append((x, y))
print("targets:", len(pts))
logs = {}
import time, json, random
t0 = time.time()
for x, y in pts:
    l = gp.eval("elllog(Ep, [%d, %d], [%d, %d])" % (x, y, int(G[0]), int(G[1])))
    logs[x] = int(l)
print("logged:", len(logs), "elapsed", time.time()-t0)
random.seed(int(1))
sample = random.sample(pts, 50)
ok = 0
for x, y in sample:
    if int(logs[x]) * G == E(x, y): ok += 1
print("verified:", ok, "/ 50")
json.dump({str(k): v for k, v in logs.items()}, open("/Volumes/SSD990/llm/tmp/math-b4-wt/research/math_leads_20261206/experiments/results-b4/logs.json", "w"))
print("saved results-b4/logs.json")
