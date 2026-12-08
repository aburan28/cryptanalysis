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
import time, json
t0 = time.time()
for x, y in pts:
    l = gp.eval("elllog(Ep, [%d, %d], [%d, %d])" % (x, y, int(G[0]), int(G[1])))
    logs[x] = int(l)
print("logged:", len(logs), "elapsed", time.time()-t0)
ok = 0
for x, l in list(logs.items())[:50]:
    if int(l) * G == E(x, logs[x] and (x, y)): pass
# verify 50 by scalar mult
import random
random.seed(int(1))
sample = random.sample(list(logs.items()), 50)
for x, l in sample:
    if int(l) * G == E(x, [yy for xx, yy in pts if xx == x][0]): ok += 1
print("verified:", ok, "/ 50")
json.dump(logs, open("../results-b4/logs.json", "w"))
print("saved results-b4/logs.json")
