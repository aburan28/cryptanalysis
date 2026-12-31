
default(parisizemax, 1G);
tohex(n) = {
  if(n == 0, return("0x0"));
  my(d = digits(abs(n), 16), ch = Vec("0123456789abcdef"));
  concat("0x", concat(vector(#d, i, ch[d[i]+1])));
}
run_lead18() = {
  \\ P-521 has psi_3 splitting [2, 2] over F_p, so ALL FOUR 3-isogenies split over F_{p^2}!
  my(p = 2^521 - 1, b = 0x051953eb9618e1c9a1f929a21a0b68540eea2da725b99b315f3b8b489918ef109e156193951ec7e937b1652c0bd3bb1bf073573df883d2c34f1ef451fd46b503f00);
  my(E = ellinit([0,0,0,Mod(-3,p),Mod(b,p)]));
  my(psi3 = elldivpol(E, 3, x), fac = factormod(psi3, p));
  print("LEAD18_BEGIN");
  for(k = 1, matsize(fac)[1],
    my(q = fac[k, 1]);
    print("P521_PSI3_QUAD|", k, "|c0=", tohex(lift(polcoeff(q, 0))), "|c1=", tohex(lift(polcoeff(q, 1))), "|c2=0x1");
  );
  \\ Verify Phi_3(X, j(P-521)) splits [2, 2] over F_p as well!
  my(phi3 = polmodular(3, 0, 'X, 'Y), fac3 = factormod(subst(phi3, 'Y, E.j), p));
  print("P521_PHI3_PART|", vecsort(vector(matsize(fac3)[1], i, poldegree(fac3[i,1]))));
  print("LEAD18_END");
}
run_lead18();
quit
