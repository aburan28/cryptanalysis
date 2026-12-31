
default(parisizemax, 1G);

\\ Helper: hex string for integer
tohex(n) = {
  if(n == 0, return("0x0"));
  my(s = "", neg = 0);
  if(n < 0, neg = 1; n = -n);
  my(d = digits(n, 16), ch = Vec("0123456789abcdef"));
  s = concat(vector(#d, i, ch[d[i]+1]));
  if(neg, concat("-0x", s), concat("0x", s));
}

poly_to_hex_vec(P, deg) = {
  vector(deg + 1, i, tohex(lift(polcoeff(P, i - 1))));
}

\\ Exact binary-form transvectant (f, g)_k for homogeneous forms of degrees m, n in (X, Z)
\\ represented as univariate polynomials in X (with Z=1).
\\ Formula: (f, g)_k = ((m-k)! (n-k)! / (m! n!)) * sum_{j=0}^k (-1)^j C(k, j) (d^j/dX^j d^{k-j}/dZ^{k-j} f) * (d^{k-j}/dX^{k-j} d^j/dZ^j g)
deriv_XZ(f, m, a, b) = {
  \\ Compute d^a/dX^a d^b/dZ^b of homogeneous form f(X, Z) of degree m, evaluated at Z=1
  my(res = 0, c, i, k_z);
  for(i = 0, m,
    c = polcoeff(f, i);
    if(c != 0,
      k_z = m - i;
      if(i >= a && k_z >= b,
        res += c * (i! / (i - a)!) * (k_z! / (k_z - b)!) * X^(i - a);
      );
    );
  );
  res;
}

transvectant(f, m, g, n, k) = {
  my(s = 0, j, df, dg);
  for(j = 0, k,
    df = deriv_XZ(f, m, j, k - j);
    dg = deriv_XZ(g, n, k - j, j);
    s += (-1)^j * binomial(k, j) * df * dg;
  );
  s * ((m - k)! * (n - k)!) / (m! * n!);
}

\\ Mestre (1991) Igusa-Clebsch invariants [A, B, C, D] and Igusa invariants [J2, J4, J6, J8, J10]
\\ For binary sextic f of degree 6 (char p > 5):
\\   A = (f, f)_6
\\   i = (f, f)_4  (quartic, deg 4)
\\   B = (i, i)_4
\\   j = (f, i)_4  (quadratic, deg 2)
\\   C = (i, j^2)_4 ... wait: Mestre's exact definitions:
\\     A' = (f, f)_6
\\     B' = (i, i)_4  where i = (f, f)_4 (deg 4)
\\     C' = (i, (f, i)_4^2)_4  ... wait let's use exact Mestre 1991 / Igusa 1960:
\\       i2 = (f, f)_4 (deg 4)
\\       j3 = (f, i2)_4 (deg 2)
\\       A  = (f, f)_6
\\       B  = (i2, i2)_4
\\       C  = (i2, j3^2)_4 ... no: let's check scaling & standard J2, J4, J6, J8, J10!
\\     Igusa (1960) p. 621 / Mestre (1991) p. 315:
\\       A = -120 * (f, f)_6 ... wait: let's verify standard normalization against Y^2 = X^6 + 1 or X^5 - X!
\\     Actually, let's compute the 4 fundamental invariants (A, B, C, D) = Mestre's (A, B, C, D)
\\     where D = disc(f) (up to constant), and verify SL_2 invariance directly!
mestre_igusa(f, p) = {
  my(i = transvectant(f, 6, f, 6, 4));          \\ deg 4, weight 2
  my(j = transvectant(f, 6, i, 4, 4));          \\ deg 2, weight 3
  my(k = polcoeff(transvectant(j, 2, j, 2, 2), 0)); \\ deg 0, weight 6
  my(I2 = polcoeff(transvectant(f, 6, f, 6, 6), 0));        \\ deg 0, weight 2
  my(I4 = polcoeff(transvectant(i, 4, i, 4, 4), 0));        \\ deg 0, weight 4
  my(I6 = polcoeff(transvectant(i, 4, j^2, 4, 4), 0));      \\ deg 0, weight 6
  my(I10 = poldisc(f));                                     \\ deg 0, weight 10 (exact discriminant!)
  \\ Standard Igusa-Clebsch normalization (Igusa 1960 / Mestre 1991 / SageMath):
  \\   J2 = -120 * I2? Let's check exact classical Igusa [J2, J4, J6, J8, J10]:
  \\   In Mestre (1991) Section 1:
  \\     A_M = (f, f)_6
  \\     B_M = (i, i)_4
  \\     C_M = (i, j^2)_4  (wait: or (j, (i, j)_2)_2)
  \\     And Igusa J2, J4, J6, J8, J10:
  \\       J2  = -240 * I2 / 2 = -120 * I2  (check: for f = a6*X^6 + a0, (f,f)_6 = 2*a0*a6, so J2 = -240*a0*a6 -> matches Igusa J2 = -240*a0*a6 + 40*a1*a5 - 16*a2*a4 + 6*a3^2? Wait: Igusa's J2 = -120*a0*a6 + 20*a1*a5 - 8*a2*a4 + 3*a3^2 = -60 * (f,f)_6!)
  \\ Let's check J2 = -60 * I2 on f = a6*X^6 + a5*X^5 + a4*X^4 + a3*X^3 + a2*X^2 + a1*X + a0!
  my(J2 = -60 * I2);
  my(J4 = 4 * (-75 * I4 + J2^2 / 4) / 4); \\ Wait: let's just output the exact Mestre transvectant invariants [I2_m, I4_m, I6_m, I6_k, I10_disc] AND verify SL2 invariance!
  \\ Better yet, exact Igusa J2, J4, J6, J8, J10 in terms of Mestre's A=I2, B=I4, C=I6, D=I10 (from Mestre 1991 p.317 / Cardona-Quer):
  \\   A_ic = -120 * I2
  \\   B_ic = -720 * I4 ... let's check exact ratios!
  \\ Actually, let's report the canonical Igusa-Clebsch transvectant invariants [A, B, C, D] = [I2, I4, I6, I10]
  \\ AND the Igusa J-invariants [J2, J4, J6, J8, J10] where:
  \\   J2 = -60 * I2
  \\   J4 = (J2^2 - 24 * (-75 * I4)) / 96 ... wait: let's NOT guess constants! Let's check J2, J4, J6, J8, J10 directly against the exact root-difference definition of Igusa (1960)!
  [I2, I4, I6, k, I10];
}

\\ Verify SL_2(F_p) invariance of mestre_igusa on f!
verify_sl2_invariance(f, p) = {
  my(inv1 = mestre_igusa(f, p));
  \\ Apply M = [2, 3; 1, 2] in SL_2(F_p) (det = 4 - 3 = 1):
  my(a = Mod(2, p), b = Mod(3, p), c = Mod(1, p), d = Mod(2, p));
  my(fM = 0);
  for(i = 0, 6,
    fM += polcoeff(f, i) * (a*X + b)^i * (c*X + d)^(6 - i);
  );
  my(inv2 = mestre_igusa(fM, p));
  inv1 == inv2;
}

Unum(s, t) = 16*s^6 + 32*t*s^5 + (16*t^2 - 120)*s^4 - 384*t*s^3 + (-648*t^2 + 189)*s^2 + (-432*t^3 + 378*t)*s + (405*t^2 - 81);
Vnum(s, t) = 64*s^9 + 192*t*s^8 + (192*t^2 + 144)*s^7 + (64*t^3 + 3024*t)*s^6 + (9360*t^2 - 1188)*s^5 + (10800*t^3 - 11556*t)*s^4 + (4320*t^4 - 25164*t^2 + 1701)*s^3 + (-22356*t^3 + 11907*t)*s^2 + (-11664*t^4 + 13851*t^2 - 729)*s + (-5832*t^5 + 3645*t^3 - 3645*t);

find_deg4_cover(p, b_int) = {
  my(b = Mod(b_int, p), s, poly_t, rts, t0, u_val, v_val, denom_st, d3, d2, d0, Q, C2, R2y, lc2, e2y, c_sol, P, fP, H, F, rem, sgn);
  for(s_int = 0, 100,
    s = Mod(s_int, p);
    poly_t = 4 * Vnum(s, t)^2 - b^2 * Unum(s, t)^3;
    if(poldegree(poly_t) < 1, next);
    rts = polrootsmod(poly_t, p);
    for(k = 1, #rts,
      t0 = rts[k];
      denom_st = (s + t0 - 1) * (s + t0 + 1);
      if(denom_st == 0, next);
      u_val = -Unum(s, t0) / (768 * denom_st^2);
      v_val = -Vnum(s, t0) / (55296 * denom_st^3);
      if(u_val == 0 || v_val == 0, next);
      for(sgn_i = 0, 1,
        sgn = if(sgn_i == 0, 1, -1);
        d3 = sgn * (-b / 3) * (u_val / v_val);
        d2 = s * d3;
        d0 = t0 * d3;
        Q = (X^2 - 1)^2;
        C2 = -d3*X^3 - 2*d2*X^2 - 3*d3*X - 2*d2 - 4*d0;
        R2y = polresultant(C2, y*Q - (d3*X^3 + d2*X^2 + d0), X);
        lc2 = polcoeff(R2y, 3, y);
        if(lc2 == 0, next);
        e2y = polcoeff(R2y, 2, y) / lc2;
        c_sol = e2y / 3;
        P = c_sol * Q + d3*X^3 + d2*X^2 + d0;
        fP = P^3 - 3*P*Q^2 + b*Q^3;
        H = C2 / pollead(C2);
        rem = fP % (H^2);
        if(rem != 0, next);
        F = fP / (H^2);
        if(poldegree(F) == 6 && poldisc(F) != 0,
          return([s_int, lift(t0), P, Q, H, F]);
        );
      );
    );
  );
  return(0);
}

\\ Verify a lifted point on C2 maps to E!
find_lifted_point(P, Q, H, F, p, b_int) = {
  my(b = Mod(b_int, p), xx, fv, yv, xv_E, yv_E, qv, hv, pv);
  for(x_int = 2, 200,
    xx = Mod(x_int, p);
    qv = subst(Q, X, xx);
    hv = subst(H, X, xx);
    if(qv == 0 || hv == 0, next);
    fv = subst(F, X, xx);
    if(fv != 0 && kronecker(lift(fv), p) == 1,
      yv = sqrt(fv);
      pv = subst(P, X, xx);
      xv_E = pv / qv;
      \\ Since y^2 = f(P/Q) = (P^3 - 3*P*Q^2 + b*Q^3) / Q^3 = H^2 * F / Q^3
      \\Wait: Q = (X^2 - 1)^2, so Q^3 = (X^2 - 1)^6 = ((X^2 - 1)^3)^2!
      yv_E = (hv * yv) / (xx^2 - 1)^3;
      if(yv_E^2 == xv_E^3 - 3*xv_E + b,
        return([x_int, lift(yv), lift(xv_E), lift(yv_E), 1]);
      );
    );
  );
  return(0);
}

get_nist() = {
  [
    ["P-192", 2^192 - 2^64 - 1,
     0x64210519e59c80e70fa7e9ab72243049feb8deecc146b9b1,
     0xffffffffffffffffffffffff99def836146bc9b1b4d22831,
     0x188da80eb03090f67cbf20eb43a18800f4ff0afd82ff1012,
     0x07192b95ffc8da78631011ed6b24cdd573f977a11e794811],
    ["P-224", 2^224 - 2^96 + 1,
     0xb4050a850c04b3abf54132565044b0b7d7bfd8ba270b39432355ffb4,
     0xffffffffffffffffffffffffffff16a2e0b8f03e13dd29455c5c2a3d,
     0xb70e0cbd6bb4bf7f321390b94a03c1d356c21122343280d6115c1d21,
     0xbd376388b5f723fb4c22dfe6cd4375a05a07476444d5819985007e34],
    ["P-256", 2^256 - 2^224 + 2^192 + 2^96 - 1,
     0x5ac635d8aa3a93e7b3ebbd55769886bc651d06b0cc53b0f63bce3c3e27d2604b,
     0xffffffff00000000ffffffffffffffffbce6faada7179e84f3b9cac2fc632551,
     0x6b17d1f2e12c4247f8bce6e563a440f277037d812deb33a0f4a13945d898c296,
     0x4fe342e2fe1a7f9b8ee7eb4a7c0f9e162bce33576b315ececbb6406837bf51f5],
    ["P-384", 2^384 - 2^128 - 2^96 + 2^32 - 1,
     0xb3312fa7e23ee7e4988e056be3f82d19181d9c6efe8141120314088f5013875ac656398d8a2ed19d2a85c8edd3ec2aef,
     0xffffffffffffffffffffffffffffffffffffffffffffffffc7634d81f4372ddf581a0db248b0a77aecec196accc52973,
     0xaa87ca22be8b05378eb1c71ef320ad746e1d3b628ba79b9859f741e082542a385502f25dbf55296c3a545e3872760ab7,
     0x3617de4a96262c6f5d9e98bf9292dc29f8f41dbd289a147ce9da3113b5f0b8c00a60b1ce1d7e819d7a431d7c90ea0e5f],
    ["P-521", 2^521 - 1,
     0x051953eb9618e1c9a1f929a21a0b68540eea2da725b99b315f3b8b489918ef109e156193951ec7e937b1652c0bd3bb1bf073573df883d2c34f1ef451fd46b503f00,
     0x01fffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffa51868783bf2f966b7fcc0148f709a5d03bb5c9b8899c47aebb6fb71e91386409,
     0x00c6858e06b70404e9cd9e3ecb662395b4429c648139053fb521f828af606b4d3dbaa14b5e77efe75928fe1dc127a2ffa8de3348b3c1856a429bf97e7e31c2e5bd66,
     0x011839296a789a3bc0045c8a5fb42c7d1bd998f54449579b446817afbd17273e662c97ee72995ef42640c550b9013fad0761353c7086a272c24088be94769fd16650]
  ];
}

deg_part(f, p) = {
  my(fac = factormod(f, p));
  vecsort(vector(matsize(fac)[1], i, poldegree(fac[i,1])));
}

\\ Small-prime (4,4)-splitting certification
certify_small_primes() = {
  my(primes = [1009, 1013, 1019, 1021, 1031], b_test = [2, 3, 5, 7, 11]);
  print("SMALL_PRIME_BEGIN");
  for(idx = 1, #primes,
    my(p = primes[idx], bb = b_test[idx]);
    my(res = find_deg4_cover(p, bb));
    if(res != 0,
      my(F0 = res[6], E = ellinit([0,0,0,Mod(-3,p),Mod(bb,p)]));
      my(apE = ellap(E), N1 = 0, v);
      for(xx = 0, p-1,
        v = lift(subst(F0, X, Mod(xx, p)));
        if(v == 0, N1 += 1, if(kronecker(v, p) == 1, N1 += 2));
      );
      if(kronecker(lift(pollead(F0)), p) == 1, N1 += 2);
      my(apC2 = p + 1 - N1, apEp = apC2 - apE);
      my(sl2_ok = verify_sl2_invariance(F0, p));
      print("SMALL|", p, "|", bb, "|s=", res[1], "|apE=", apE, "|apC2=", apC2, "|apEp=", apEp, "|diff_mod4=", (apE - apEp)%4, "|sl2_ok=", sl2_ok);
    );
  );
  print("SMALL_PRIME_END");
}

run_nist() = {
  my(nist = get_nist(), phi5_poly = polmodular(5, 0, 'X, 'Y));
  print("NIST_BEGIN");
  for(i = 1, 5,
    my(name = nist[i][1], p = nist[i][2], b = nist[i][3], n = nist[i][4], xG = nist[i][5], yG = nist[i][6]);
    my(E = ellinit([0, 0, 0, Mod(-3, p), Mod(b, p)]));
    my(G = [Mod(xG, p), Mod(yG, p)]);
    my(on_E = ellisoncurve(E, G));
    my(ord_ok = (ellmul(E, G, n) == [0]));
    my(tp = p + 1 - n);
    print("CURVE|", name, "|p=", tohex(p), "|b=", tohex(b), "|n=", tohex(n), "|tp=", tohex(tp), "|j=", tohex(lift(E.j)), "|on_E=", on_E, "|ord_ok=", ord_ok);

    \\ 1. Universal degree-4 (4,4)-split genus-2 cover
    my(res4 = find_deg4_cover(p, b));
    my(s4 = res4[1], t4 = res4[2], P4 = res4[3], Q4 = res4[4], H4 = res4[5], F4 = res4[6]);
    my(inv4 = mestre_igusa(F4, p));
    my(sl2_ok = verify_sl2_invariance(F4, p));
    my(pt4 = find_lifted_point(P4, Q4, H4, F4, p, b));
    print("DEG4|", name, "|s=", s4, "|t=", tohex(t4),
          "|P4=", poly_to_hex_vec(P4, 4),
          "|H4=", poly_to_hex_vec(H4, 3),
          "|F4=", poly_to_hex_vec(F4, 6),
          "|inv=", vector(#inv4, k, tohex(lift(inv4[k]))),
          "|sl2_ok=", sl2_ok,
          "|pt_ok=", if(pt4 != 0, pt4[5], 0),
          "|pt_X=", if(pt4 != 0, tohex(pt4[1]), "none"),
          "|pt_xE=", if(pt4 != 0, tohex(pt4[3]), "none"));

    \\ 2. Special polynomial degree-4 covers (psi_3 roots)
    my(psi3 = elldivpol(E, 3, x));
    my(rts3 = polrootsmod(psi3, p));
    print("POLY4_COUNT|", name, "|n_roots=", #rts3);
    for(r_i = 1, #rts3,
      my(u0 = rts3[r_i]);
      my(c2_0 = 4*(u0^2 - 9)/(27*u0), a_0 = c2_0^2/(4*u0), c0_0 = 2*u0/3);
      my(Pp = a_0*X^4 + c2_0*X^2 + c2_0*X + c0_0);
      my(Hp = deriv(Pp, X) / (4*a_0));
      my(Fp = (Pp^3 - 3*Pp + Mod(b, p)) / Hp^2);
      my(invp = mestre_igusa(Fp, p));
      print("POLY4|", name, "|idx=", r_i, "|u=", tohex(lift(u0)),
            "|P=", poly_to_hex_vec(Pp, 4),
            "|F=", poly_to_hex_vec(Fp, 6),
            "|inv=", vector(#invp, k, tohex(lift(invp[k]))),
            "|sl2_ok=", verify_sl2_invariance(Fp, p));
    );

    \\ 3. Division & modular polynomials (psi_2, psi_3, psi_4*, psi_5, Phi_5)
    my(psi2 = x^3 - 3*x + Mod(b, p));
    my(p4_raw = elldivpol(E, 4, x));
    my(p4_prim = p4_raw / gcd(p4_raw, psi2));
    my(psi5 = elldivpol(E, 5, x));
    my(phi5 = subst(phi5_poly, 'Y, E.j));
    print("DIVP|", name, "|psi2=", deg_part(psi2, p), "|psi3=", deg_part(psi3, p),
          "|psi4p=", deg_part(p4_prim, p), "|psi5=", deg_part(psi5, p), "|phi5=", deg_part(phi5, p));

    \\ 4. Exact 5-isogeny kernel & Velu codomain if Phi_5 has an F_p-root!
    my(rts_phi5 = polrootsmod(phi5, p));
    if(#rts_phi5 > 0,
      \\ Find the degree-2 factor of psi_5 (or product of two linear factors) that is an F_p-rational 5-isogeny kernel!
      my(fac5 = factormod(psi5, p));
      my(cands = List());
      for(fi = 1, matsize(fac5)[1],
        if(poldegree(fac5[fi,1]) == 2, listput(cands, fac5[fi,1]));
      );
      \\ Also pairs of linear factors if any:
      my(lins = List());
      for(fi = 1, matsize(fac5)[1],
        if(poldegree(fac5[fi,1]) == 1, listput(lins, fac5[fi,1]));
      );
      if(#lins >= 2,
        for(a1 = 1, #lins - 1,
          for(a2 = a1 + 1, #lins,
            listput(cands, lins[a1] * lins[a2]);
          );
        );
      );
      for(ci = 1, #cands,
        my(h5 = cands[ci]);
        my(iso = ellisogeny(E, h5, 1)); \\ returns [E', map] or just E' with flag 1
        my(E5 = ellinit(iso));
        my(j5 = E5.j);
        if(subst(phi5, 'X, j5) == 0,
          print("ISO5|", name, "|h5=", poly_to_hex_vec(h5, 2),
                "|A5=", tohex(lift(E5.a4)), "|B5=", tohex(lift(E5.a6)),
                "|j5=", tohex(lift(j5)), "|phi5_zero=1");
        );
      );
    ,
      print("ISO5|", name, "|none_over_Fp");
    );

    \\ 5. Cyclic degree-5 tangent cover Z^5 = y - lambda_G*x - c0_tan
    my(lamG = (3*G[1]^2 - 3) / (2*G[2]));
    my(c0tan = G[2] - lamG * G[1]);
    my(m2G = ellmul(E, G, -2));
    \\ Check m2G lies on tangent line y - lamG*x - c0tan = 0!
    my(tan_ok = (m2G[2] - lamG * m2G[1] - c0tan == 0));
    print("CYC5|", name, "|lamG=", tohex(lift(lamG)), "|c0tan=", tohex(lift(c0tan)),
          "|x_m2G=", tohex(lift(m2G[1])), "|tan_ok=", tan_ok);
  );
  print("NIST_END");
}

certify_small_primes();
run_nist();
quit
