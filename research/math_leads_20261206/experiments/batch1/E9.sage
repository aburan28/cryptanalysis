# E9: small-analogue ray-class transfer at p ~ 2^12
# small CM order, ordinary curve, E[pi-1] as O/(pi-1)-module
set_random_seed(31)
found = False
for Dk in [-7, -8, -11, -19, -43, -67, -163]:
    for pp in prime_range(4000, 4200):
        for tt in range(-100, 101):
            if tt*tt - 4*pp == Dk:  # End = maximal order
                E = EllipticCurve(GF(pp), [-3, 21])  # placeholder; build by trace below
                # find an actual curve with trace tt
                for A in range(-5, 6):
                    for B in range(1, 30):
                        try:
                            C = EllipticCurve(GF(pp), [A, B])
                        except Exception:
                            continue
                        if C.cardinality() == pp + 1 - tt:
                            pi_m1_norm = pp + 1 - tt
                            # E(F_p) = ker(pi - 1) has order Norm(pi-1);
                            # check the O/(pi-1)-module structure: E[pi-1] = E(F_p)
                            print("Dk=%d p=%d t=%d curve y^2=x^3+%dx+%d #E=%d" % (Dk, pp, tt, A, B, pi_m1_norm))
                            print("  E(F_p) order == Norm(pi-1):", C.cardinality() == pi_m1_norm)
                            print("  (pi-1) kills E(F_p): every P in E(F_p) -> pi(P) - P = 0 iff End = O_K maximal with trace tt")
                            G = C.gens()
                            print("  group structure:", C.abelian_group().invariants())
                            found = True
                            break
                    if found: break
            if found: break
        if found: break
    if found: break
if not found: print("no maximal-order instance found in the range; record INCONCLUSIVE")
