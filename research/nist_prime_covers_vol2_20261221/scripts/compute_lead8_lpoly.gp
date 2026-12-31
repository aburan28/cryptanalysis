
default(parisizemax, 512M);
Unum(s, t) = 16*s^6 + 32*t*s^5 + (16*t^2 - 120)*s^4 - 384*t*s^3 + (-648*t^2 + 189)*s^2 + (-432*t^3 + 378*t)*s + (405*t^2 - 81);
Vnum(s, t) = 64*s^9 + 192*t*s^8 + (192*t^2 + 144)*s^7 + (64*t^3 + 3024*t)*s^6 + (9360*t^2 - 1188)*s^5 + (10800*t^3 - 11556*t)*s^4 + (4320*t^4 - 25164*t^2 + 1701)*s^3 + (-22356*t^3 + 11907*t)*s^2 + (-11664*t^4 + 13851*t^2 - 729)*s + (-5832*t^5 + 3645*t^3 - 3645*t);

find_deg4(p, b_int) = {
  my(b = Mod(b_int, p), s, poly_t, rts, t0, denom_st, u_val, v_val, d3, d2, d0, Q, C2, R2y, lc2, e2y, c_sol, P, fP, H, F, sgn);
  for(s_int = 0, 50,
    s = Mod(s_int, p);
    poly_t = 4 * Vnum(s, t)^2 - b^2 * Unum(s, t)^3;
    if(poldegree(poly_t) < 1, next);
    rts = polrootsmod(poly_t, p);
    for(k = 1, #rts,
      t0 = rts[k]; denom_st = (s + t0 - 1) * (s + t0 + 1);
      if(denom_st == 0, next);
      u_val = -Unum(s, t0) / (768 * denom_st^2); v_val = -Vnum(s, t0) / (55296 * denom_st^3);
      if(u_val == 0 || v_val == 0, next);
      for(sgn_i = 0, 1,
        sgn = if(sgn_i == 0, 1, -1);
        d3 = sgn * (-b / 3) * (u_val / v_val); d2 = s * d3; d0 = t0 * d3;
        Q = (X^2 - 1)^2; C2 = -d3*X^3 - 2*d2*X^2 - 3*d3*X - 2*d2 - 4*d0;
        R2y = polresultant(C2, y*Q - (d3*X^3 + d2*X^2 + d0), X);
        lc2 = polcoeff(R2y, 3, y); if(lc2 == 0, next);
        c_sol = (polcoeff(R2y, 2, y) / lc2) / 3;
        P = c_sol * Q + d3*X^3 + d2*X^2 + d0;
        fP = P^3 - 3*P*Q^2 + b*Q^3; H = C2 / pollead(C2);
        if(fP % (H^2) != 0, next);
        F = fP / (H^2);
        if(poldegree(F) == 6 && poldisc(F) != 0, return([s_int, F]));
      );
    );
  );
  return(0);
}

\\ Count #C2(F_p) and #C2(F_{p^2}) directly to certify L_{C2}(T) = L_E(T) * L_{E'}(T) completely!
run_lead8() = {
  my(tests = [[101, 2], [103, 3], [107, 1], [109, 2], [113, 3], [127, 2]]);
  print("LEAD8_BEGIN");
  for(i = 1, #tests,
    my(p = tests[i][1], bb = tests[i][2]);
    my(res = find_deg4(p, bb));
    if(res == 0, next);
    my(F = res[2], E = ellinit([0,0,0,Mod(-3,p),Mod(bb,p)]), apE = ellap(E));
    \\ Count N1 = #C2(F_p)
    my(N1 = 0);
    for(xx = 0, p - 1,
      my(v = lift(subst(F, X, Mod(xx, p))));
      if(v == 0, N1 += 1, if(kronecker(v, p) == 1, N1 += 2));
    );
    if(kronecker(lift(pollead(F)), p) == 1, N1 += 2);
    my(apC2 = p + 1 - N1, apEp = apC2 - apE);
    \\ Count N2 = #C2(F_{p^2}) using finite field F_{p^2} = F_p[w]/(w^2 - nqr)
    my(nqr = 2); while(kronecker(nqr, p) != -1, nqr++);
    my(g = ffgen(p^2, 'w));
    my(F2 = sum(k = 0, 6, lift(polcoeff(F, k)) * g^0 * X^k));
    my(N2 = 0, half = (p^2 - 1) / 2);
    for(a0 = 0, p - 1,
      for(a1 = 0, p - 1,
        my(val = subst(F2, X, a0 + a1*g));
        if(val == 0, N2 += 1, if(val^half == 1, N2 += 2));
      );
    );
    \\ Infinity points over F_{p^2}: leading coeff of F is in F_p^*, ALWAYS a square in F_{p^2}!
    N2 += 2;
    \\ Exact theoretical N2 if L_{C2}(T) = L_E(T) * L_{E'}(T):
    \\ a_{p^2}(E) = apE^2 - 2*p, a_{p^2}(E') = apEp^2 - 2*p
    \\ N2_pred = p^2 + 1 - (a_{p^2}(E) + a_{p^2}(E'))
    my(N2_pred = p^2 + 1 - ((apE^2 - 2*p) + (apEp^2 - 2*p)));
    print("LPOLY|", p, "|b=", bb, "|s=", res[1], "|apE=", apE, "|apEp=", apEp,
          "|diff_mod4=", (apE - apEp)%4, "|N1=", N1, "|N2_obs=", N2, "|N2_pred=", N2_pred,
          "|L_split_exact=", if(N2 == N2_pred, 1, 0));
  );
  print("LEAD8_END");
}
run_lead8();
quit
