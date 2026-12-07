# E9: small-analogue ray-class transfer: End = maximal order, E[pi-1] = E(F_p)
found = False
for Dk in [-7, -8, -11, -19, -43, -67, -163]:
    if found: break
    for tt in range(-200, 201):
        num = tt*tt - Dk
        if num % 4 != 0: continue
        pp = num // 4
        if not is_prime(pp) or not (4000 <= pp <= 5000): continue
        for A in range(-5, 6):
            if found: break
            for B in range(1, 30):
                try:
                    C = EllipticCurve(GF(pp), [A, B])
                except Exception:
                    continue
                if C.cardinality() == pp + 1 - tt:
                    print("Dk=%d p=%d t=%d curve y^2=x^3+%dx+%d #E=%d" % (Dk, pp, tt, A, B, C.cardinality()))
                    print("  E(F_p) order == Norm(pi-1) == p+1-t:", C.cardinality() == pp + 1 - tt)
                    print("  group structure:", C.abelian_group().invariants())
                    print("  End disc = t^2-4p = Dk (maximal order), so (pi-1) kills E(F_p)")
                    found = True
                    break
if not found: print("no maximal-order instance in range; INCONCLUSIVE")
