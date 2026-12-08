# W1: rho_{F_p}(Kum(E x E)) — exact trace-identity solve
p = 2147483647; n = 2147487637; t = p + 1 - n  # t = -3989
pi2_pi2bar = t*t - 2*p   # pi^2 + pibar^2
# singular Kummer point counts via Burnside with the quadratic-twist correction:
# #Kum(F_q) = (#E(F_q)^2 + #E_tw(F_q)^2)/2 with #E_tw = q+1+t (sign-flipped trace)
for q_label, q, nE, nTw in (("p", p, n, p + 1 + t), ("p2", p*p, 1 + p*p - pi2_pi2bar, 1 + p*p + pi2_pi2bar)):
    # nodes: rational node count over F_q from the Frob action on E[2]x E[2]
    if q_label == "p":
        r_nodes = 6          # (0,0) + (0,Pi)-orbit + (Pi,0)-orbit + 3 diagonal-type orbits = 6
    else:
        r_nodes = 16         # all rational over F_{p^2}
    kum_sing = (nE*nE + nTw*nTw) // 2
    kum_smooth = kum_sing + r_nodes * (q + 1) - r_nodes
    print(q_label, "#Kum_smooth(F_%s) =" % q_label, kum_smooth)
    if q_label == "p":
        # solve 1 + q^2 + q*rho + (pi^2+pibar^2) = #X  =>  rho = (#X - 1 - q^2 - t^2 + 2p)/q
        rho = (kum_smooth - 1 - q*q - t*t + 2*p) // q
        rem = (kum_smooth - 1 - q*q - t*t + 2*p) % q
        print("   solved rho (nu=1):", rho, " remainder:", rem)
    else:
        # nu=2: 1 + q^2 + q^2*rho'' + pi^4+pibar^4 ; pi^4+pibar^4 = (t^2-2p)^2 - 2p^2
        pi4 = (t*t - 2*p)**2 - 2*p*p
        rhs = kum_smooth - 1 - q*q - pi4
        print("   rhs/q^2 =", rhs, " / q^2 =", rhs // (q*q), " rem:", rhs % (q*q))
print()
print("node orbits at F_p: 1 fixed (0,0) + (0,Pi) orbit + (Pi,0) orbit + 3 (Pi,Pj) orbits = 6")
print("NS(E x E) rank 4 (Z^2 + O_K graph classes); predicted rho = 4 + 6 = 10")
