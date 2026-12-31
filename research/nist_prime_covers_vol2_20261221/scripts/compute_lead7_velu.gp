
default(parisizemax, 1G);

tohex(n) = {
  if(n == 0, return("0x0"));
  my(s = "", neg = 0);
  if(n < 0, neg = 1; n = -n);
  my(d = digits(n, 16), ch = Vec("0123456789abcdef"));
  s = concat(vector(#d, i, ch[d[i]+1]));
  if(neg, concat("-0x", s), concat("0x", s));
}
poly_hex(P, deg) = vector(deg + 1, i, tohex(lift(polcoeff(P, i - 1))));

\\ Given E / F_p, prime l, target j_next (root of Phi_l(X, j(E)) = 0), find the exact Velu kernel h(x)
\\ of degree (l-1)/2 dividing psi_l(E, x), compute E_next and push forward point P!
velu_step(E, l, j_target, P, p) = {
  my(psi = elldivpol(E, l, x), d_ker = (l - 1) / 2);
  my(fac = factormod(psi, p));
  my(cands = List());
  \\ Case 1: irreducible factor of degree d_ker
  for(i = 1, matsize(fac)[1],
    if(poldegree(fac[i,1]) == d_ker, listput(cands, fac[i,1]));
  );
  \\ Case 2: if l=3 (d_ker=1) or l=5 (d_ker=2) or split factors, combine linear factors if needed!
  if(#cands == 0 && d_ker <= 3,
    my(lins = List());
    for(i = 1, matsize(fac)[1],
      if(poldegree(fac[i,1]) == 1, listput(lins, fac[i,1]));
    );
    if(d_ker == 1, for(i=1,#lins, listput(cands, lins[i])));
    if(d_ker == 2 && #lins >= 2,
      for(i=1,#lins-1, for(j=i+1,#lins, listput(cands, lins[i]*lins[j])));
    );
    if(d_ker == 3 && #lins >= 3,
      for(i=1,#lins-2, for(j=i+1,#lins-1, for(k=j+1,#lins, listput(cands, lins[i]*lins[j]*lins[k]))));
    );
  );
  \\ Also if d_ker == 3 and we have 1 linear + 1 quadratic:
  if(d_ker == 3,
    my(lins = List(), quads = List());
    for(i = 1, matsize(fac)[1],
      if(poldegree(fac[i,1]) == 1, listput(lins, fac[i,1]));
      if(poldegree(fac[i,1]) == 2, listput(quads, fac[i,1]));
    );
    for(i=1,#lins, for(j=1,#quads, listput(cands, lins[i]*quads[j])));
  );
  for(ci = 1, #cands,
    my(h = cands[ci]);
    my(iso = ellisogeny(E, h)); \\ [E', map]
    my(En = ellinit(iso[1]));
    if(En.j == j_target,
      my(Pn = ellisogenyapply(iso[2], P));
      return([En, h, Pn]);
    );
  );
  return(0);
}

run_lead7() = {
  my(nist = [
    ["P-192", 2^192 - 2^64 - 1, 0x64210519e59c80e70fa7e9ab72243049feb8deecc146b9b1, 0xffffffffffffffffffffffff99def836146bc9b1b4d22831, 0x188da80eb03090f67cbf20eb43a18800f4ff0afd82ff1012, 0x07192b95ffc8da78631011ed6b24cdd573f977a11e794811, [5, 13]],
    ["P-224", 2^224 - 2^96 + 1, 0xb4050a850c04b3abf54132565044b0b7d7bfd8ba270b39432355ffb4, 0xffffffffffffffffffffffffffff16a2e0b8f03e13dd29455c5c2a3d, 0xb70e0cbd6bb4bf7f321390b94a03c1d356c21122343280d6115c1d21, 0xbd376388b5f723fb4c22dfe6cd4375a05a07476444d5819985007e34, [3, 11]],
    ["P-256", 2^256 - 2^224 + 2^192 + 2^96 - 1, 0x5ac635d8aa3a93e7b3ebbd55769886bc651d06b0cc53b0f63bce3c3e27d2604b, 0xffffffff00000000ffffffffffffffffbce6faada7179e84f3b9cac2fc632551, 0x6b17d1f2e12c4247f8bce6e563a440f277037d812deb33a0f4a13945d898c296, 0x4fe342e2fe1a7f9b8ee7eb4a7c0f9e162bce33576b315ececbb6406837bf51f5, [3, 5, 11]],
    ["P-384", 2^384 - 2^128 - 2^96 + 2^32 - 1, 0xb3312fa7e23ee7e4988e056be3f82d19181d9c6efe8141120314088f5013875ac656398d8a2ed19d2a85c8edd3ec2aef, 0xffffffffffffffffffffffffffffffffffffffffffffffffc7634d81f4372ddf581a0db248b0a77aecec196accc52973, 0xaa87ca22be8b05378eb1c71ef320ad746e1d3b628ba79b9859f741e082542a385502f25dbf55296c3a545e3872760ab7, 0x3617de4a96262c6f5d9e98bf9292dc29f8f41dbd289a147ce9da3113b5f0b8c00a60b1ce1d7e819d7a431d7c90ea0e5f, [19]],
    ["P-521", 2^521 - 1, 0x051953eb9618e1c9a1f929a21a0b68540eea2da725b99b315f3b8b489918ef109e156193951ec7e937b1652c0bd3bb1bf073573df883d2c34f1ef451fd46b503f00, 0x01fffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffa51868783bf2f966b7fcc0148f709a5d03bb5c9b8899c47aebb6fb71e91386409, 0x00c6858e06b70404e9cd9e3ecb662395b4429c648139053fb521f828af606b4d3dbaa14b5e77efe75928fe1dc127a2ffa8de3348b3c1856a429bf97e7e31c2e5bd66, 0x011839296a789a3bc0045c8a5fb42c7d1bd998f54449579b446817afbd17273e662c97ee72995ef42640c550b9013fad0761353c7086a272c24088be94769fd16650, [5, 7]]
  ]);
  print("LEAD7_BEGIN");
  for(i = 1, 5,
    my(name = nist[i][1], p = nist[i][2], b = nist[i][3], n = nist[i][4], xG = nist[i][5], yG = nist[i][6], ls = nist[i][7]);
    my(E0 = ellinit([0,0,0,Mod(-3,p),Mod(b,p)]), G0 = [Mod(xG,p), Mod(yG,p)]);
    for(li = 1, #ls,
      my(l = ls[li], phi_l = polmodular(l, 0, 'X, 'Y));
      my(Ecur = E0, Pcur = G0, jprev = -1, steps = if(l <= 13, 3, 2));
      for(k = 1, steps,
        my(rts = polrootsmod(subst(phi_l, 'Y, Ecur.j), p));
        my(jnext = 0);
        for(ri = 1, #rts,
          if(rts[ri] != jprev, jnext = rts[ri]; break);
        );
        if(jnext == 0,
          \\ Ramified 2-cycle: take jprev back to E0!
          jnext = jprev;
        );
        my(res = velu_step(Ecur, l, jnext, Pcur, p));
        if(res == 0,
          print("VELU_MISS|", name, "|l=", l, "|step=", k);
          break;
        );
        my(En = res[1], h = res[2], Pn = res[3]);
        my(on_ok = ellisoncurve(En, Pn));
        my(ord_ok = (ellmul(En, Pn, n) == [0]));
        print("VELU|", name, "|l=", l, "|step=", k, "|A=", tohex(lift(En.a4)), "|B=", tohex(lift(En.a6)),
              "|j=", tohex(lift(En.j)), "|deg_h=", poldegree(h), "|on_ok=", on_ok, "|ord_ok=", ord_ok,
              "|h0=", tohex(lift(polcoeff(h, 0))), "|xGk=", tohex(lift(Pn[1])));
        jprev = Ecur.j;
        Ecur = En;
        Pcur = Pn;
      );
    );
  );
  print("LEAD7_END");
}
run_lead7();
quit
