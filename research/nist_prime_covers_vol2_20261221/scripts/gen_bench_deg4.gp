default(parisizemax, 512M);

Unum(s, t) = 16*s^6 + 32*t*s^5 + (16*t^2 - 120)*s^4 - 384*t*s^3 + (-648*t^2 + 189)*s^2 + (-432*t^3 + 378*t)*s + (405*t^2 - 81);
Vnum(s, t) = 64*s^9 + 192*t*s^8 + (192*t^2 + 144)*s^7 + (64*t^3 + 3024*t)*s^6 + (9360*t^2 - 1188)*s^5 + (10800*t^3 - 11556*t)*s^4 + (4320*t^4 - 25164*t^2 + 1701)*s^3 + (-22356*t^3 + 11907*t)*s^2 + (-11664*t^4 + 13851*t^2 - 729)*s + (-5832*t^5 + 3645*t^3 - 3645*t);
find_deg4(p, b_int) = {
  my(b = Mod(b_int, p), s, poly_t, rts, t0, denom_st, u_val, v_val, d3, d2, d0, Q, C2, R2y, lc2, e2y, c_sol, P, fP, H, F, sgn);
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
        d2 = s * d3; d0 = t0 * d3;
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
        if(fP % (H^2) != 0, next);
        F = fP / (H^2);
        if(poldegree(F) == 6 && poldisc(F) != 0,
          print("COV4|", p, "|", b_int, "|", s_int, "|", vector(5, i, lift(polcoeff(P, i-1))), "|", vector(4, i, lift(polcoeff(H, i-1))), "|", vector(7, i, lift(polcoeff(F, i-1))));
          return(1);
        );
      );
    );
  );
  print("COV4_FAIL|", p, "|", b_int);
  return(0);
}

run_cov4() = {
  find_deg4(587, 9);
  find_deg4(641, 1);
  find_deg4(709, 9);
  find_deg4(881, 36);
  find_deg4(2621, 6);
  find_deg4(2657, 25);
  find_deg4(3061, 27);
  find_deg4(3581, 8);
}
run_cov4();
quit
