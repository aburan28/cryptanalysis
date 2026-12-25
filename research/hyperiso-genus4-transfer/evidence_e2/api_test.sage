q = 5; i = 3
F = GF(q^i,'z'); R.<x> = F[]
f = x^6 + x + 1
C = HyperellipticCurve(f)
print([m for m in dir(C) if 'count' in m.lower() or 'card' in m.lower() or 'point' in m.lower()][:12])
try:
    print("count_points:", C.count_points(4))
except Exception as e: print("count_points ERR", e)
try:
    print("cardinality:", C.cardinality())
except Exception as e: print("card ERR", e)
