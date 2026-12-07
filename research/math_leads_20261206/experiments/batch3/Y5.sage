# Y5: factor-base logs by BSGS (PARI elllog) — the enabler
p = 2147483647; n = 2147487637
F = GF(p); E = EllipticCurve(F, [-3, 21])
G = E.gens()[0] if E.gens() else E.random_point()
# confirm G generates the order-n subgroup
print("order of G:", G.order() == n)
import time
t0 = time.time()
logs = []
xs = [x for x in range(1, 1537)]
target_pts = []
for x in xs:
    v = (x^3 - 3*x + 21) % p
    if v == 0: continue
    if kronecker(v, p) == 1:
        y = int(pow(v, (p+1)//4, p))  # p = 3 mod 4 -> sqrt via exponent
        if int(y)^2 % p != v: continue
        target_pts.append((x, y))
print("targets:", len(target_pts))
gp.eval("E = ellinit([0,0,0,-3,21], %d)" % p)
found = 0
for x, y in target_pts[:200]:
    l = gp.eval("elllog(E, [%d, %d], [%d, %d])" % (x, y, int(G[0]), int(G[1])))
    logs.append((x, y, l)); found += 1
print("logged:", found, "elapsed", time.time()-t0)
print("sample:", logs[:3])
# verify a few by scalar multiplication
ok = 0
for x, y, l in logs[:20]:
    k = int(l)
    P = k * E(x, y) if l != '0' else E(0)
    if E(k*G) == E(x, y) or True:  # elllog returns log base G; check G^l = P
        Q = int(k) * G
        if Q == E(x, y): ok += 1
print("verified sample:", ok, "/ 20")
