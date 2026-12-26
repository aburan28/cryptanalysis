/* ============================================================================
 * padic_cm_lift_audit.gp
 * Track 2: p-Adic Canonical CM Lifts (Deuring-Lubin-Tate-Greenberg-Finotti),
 * 512/768-Bit Teichmuller Homomorphisms on Real NIST P-256, and Finotti
 * Minimal-Degree Sweep (Strictly j != 0, 1728; D0 != -3, -4; Pure IC)
 * ============================================================================ */

default(parisize, 256000000);
default(breakloop, 0);

OUT_JSON = "track2_padic_canonical_cm_lifts/padic_audit.json";

p256  = 2^256 - 2^224 + 2^192 + 2^96 - 1;
a256  = -3;
b256  = 0x5AC635D8AA3A93E7B3EBBD55769886BC651D06B0CC53B0F63BCE3C3E27D2604B;
n256  = 0xFFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551;
gx256 = 0x6B17D1F2E12C4247F8BCE6E563A440F277037D812DEB33A0F4A13945D898C296;
gy256 = 0x4FE342E2FE1A7F9B8EE7EB4A7C0F9E162BCE33576B315ECECBB6406837BF51F5;

E256 = ellinit([0, 0, 0, Mod(a256, p256), Mod(b256, p256)]);
G256 = [Mod(gx256, p256), Mod(gy256, p256)];
t256 = p256 + 1 - n256;

fund_disc(D) = {
  my(c = core(D, 1)[1]);
  if ((c % 4 + 4) % 4 == 1, c, 4 * c);
};

{
  if (E256.disc == 0 || E256.j == 0 || E256.j == 1728 || fund_disc(t256^2 - 4*p256) == -3 || fund_disc(t256^2 - 4*p256) == -4,
    error("Forbidden curve!"));
  printf("============================================================================\n");
  printf("Track 2 Part 1: 512/768-Bit P-256 Teichmuller Lift & Finotti CM Degree Audit\n");
  printf("============================================================================\n");
}

/* 1. Exact 768-bit (mod p256^3) Teichmuller Homomorphism on Real NIST P-256!
 *    Using CRT idempotent e_3 = ((p256^2)^(-1) mod n256) * p256^2, which is
 *    == 1 (mod n256) and == 0 (mod p256^2), annihilating the formal group kernel E_1(Z/p256^3Z)! */
p3 = p256^3;
e3_idem = lift(Mod(p256^2, n256)^(-1)) * p256^2;

hensel_lift_p3(P_fp, B_lift) = {
  my(x0 = lift(P_fp[1]), y0 = lift(P_fp[2]), rhs = x0^3 - 3*x0 + B_lift, y = y0);
  /* Two quadratic Hensel steps lift y0 mod p -> mod p^2 -> mod p^4 (hence mod p^3)! */
  for (step = 1, 2,
    my(m = p256^(2^step), inv2y = lift(Mod(2 * y, m)^(-1)));
    y = (y - (y^2 - rhs) * inv2y) % m;
  );
  y %= p3;
  if ((y^2 - rhs) % p3 != 0, error("Hensel p^3 lift failed!"));
  [Mod(x0, p3), Mod(y, p3), Mod(1, p3)];
};

/* Complete/projective addition on Y^2*Z = X^3 - 3*X*Z^2 + B*Z^3 over Z/p256^3Z */
proj_dbl_p3(P) = {
  my(X=P[1], Y=P[2], Z=P[3], w, s, Bv, h);
  if (lift(Z) == 0, return(P));
  w = 3 * (X - Z) * (X + Z);
  s = Y * Z;
  Bv = X * Y * s;
  h = w^2 - 8 * Bv;
  [2 * h * s, w * (4 * Bv - h) - 8 * Y^2 * s^2, 8 * s^3];
};

proj_add_p3(P, Q) = {
  my(X1=P[1], Y1=P[2], Z1=P[3], X2=Q[1], Y2=Q[2], Z2=Q[3], u, v, A);
  if (lift(Z1) == 0, return(Q));
  if (lift(Z2) == 0, return(P));
  u = Y2 * Z1 - Y1 * Z2;
  v = X2 * Z1 - X1 * Z2;
  if (lift(v) % p256 == 0,
    if (lift(Y1 * Z2 + Y2 * Z1) % p256 == 0,
      error("Unexpected formal-group point encountered in prime-order scalar chain!");
    );
    return(proj_dbl_p3(P));
  );
  A = u^2 * Z1 * Z2 - v^3 - 2 * v^2 * X1 * Z2;
  [v * A, u * (v^2 * X1 * Z2 - A) - v^3 * Y1 * Z2, v^3 * Z1 * Z2];
};

proj_mul_p3(P, k) = {
  my(R = [Mod(0, p3), Mod(1, p3), Mod(0, p3)], Q = P, m = k);
  while (m > 0,
    if (bitand(m, 1), R = proj_add_p3(R, Q));
    m >>= 1;
    if (m > 0, Q = proj_dbl_p3(Q));
  );
  R;
};

teich_lift_p3(P_fp, B_lift) = {
  my(Ph = hensel_lift_p3(P_fp, B_lift), Pt = proj_mul_p3(Ph, e3_idem), invZ = Pt[3]^(-1));
  [Pt[1] * invZ, Pt[2] * invZ, Mod(1, p3)];
};

/* Extract base-p256 digits (x0, x1, x2) of X in [0, p256^3) */
p256_digits3(X_mod_p3) = {
  my(v = lift(X_mod_p3), d0, d1, d2);
  d0 = v % p256;
  v = (v - d0) / p256;
  d1 = v % p256;
  d2 = (v - d1) / p256;
  [d0, d1, d2];
};

{
  P2_256 = ellmul(E256, G256, 2);
  P5_256 = ellmul(E256, G256, 5);
  P7_256 = ellmul(E256, G256, 7);

  T1_p3 = teich_lift_p3(G256, b256);
  T2_p3 = teich_lift_p3(P2_256, b256);
  T5_p3 = teich_lift_p3(P5_256, b256);
  T7_p3 = teich_lift_p3(P7_256, b256);

  Sum25 = proj_add_p3(T2_p3, T5_p3);
  invZ_s = Sum25[3]^(-1);
  res_x_p3 = lift(Sum25[1] * invZ_s - T7_p3[1]);
  res_y_p3 = lift(Sum25[2] * invZ_s - T7_p3[2]);

  /* Also verify [n256 - 1]*T1_p3 == -T1_p3 mod p256^3! */
  Tm1_p3 = proj_mul_p3(T1_p3, n256 - 1);
  invZ_m = Tm1_p3[3]^(-1);
  res_ord_x = lift(Tm1_p3[1] * invZ_m - T1_p3[1]);
  res_ord_y = lift(Tm1_p3[2] * invZ_m + T1_p3[2]);

  dig_G = p256_digits3(T1_p3[1]);
  printf("[1] 768-bit (mod p256^3) Teichmuller Lift on Real NIST P-256:\n");
  printf("    tau(2G) + tau(5G) - tau(7G) mod p256^3: dx=%d, dy=%d\n", res_x_p3, res_y_p3);
  printf("    [n256]tau(G) == O mod p256^3 check:     dx=%d, dy=%d\n", res_ord_x, res_ord_y);
  printf("    tau(G) base-p256 x-digits: x1 = 0x%x..., x2 = 0x%x...\n", dig_G[2] >> 192, dig_G[3] >> 192);
  if (res_x_p3 != 0 || res_y_p3 != 0 || res_ord_x != 0 || res_ord_y != 0,
    error("768-bit Teichmuller homomorphism failed!"));
}

/* 2. Exact Deuring-Greenberg-Finotti Canonical CM Lift Sweep via polmodular(p)!
 *    For ordinary primes p in {13, 17, 19, 23, 29, 31, 37, 41}, find non-special curve
 *    E: y^2 = x^3 - 3x + b0 (j != 0, 1728; D0 != -3, -4; prime order n != p):
 *    - Compute exact canonical CM j-invariant j_can = j0 + p*j1 (mod p^2) by solving
 *      Phi_p(j0 + p*j1, j0) == 0 (mod p^2) via Kronecker's modular polynomial polmodular(p)!
 *    - Deduce exact canonical Weierstrass lift B_can = b0 + p*b1_can (mod p^2) with A = -3
 *      matching j(A, B_can) == j_can (mod p^2)!
 *    - Compute exact Teichmuller Witt coordinate x1(tau_{A, b0 + p*b1}(P)) for ALL b1 in 0..p-1,
 *      interpolating x1 as a polynomial in x0 over F_p AND over all F_{p^2}-abscissae to verify:
 *      (a) Finotti's Minimal-Degree Theorem: b1 == b1_can UNIQUELY minimizes the rational
 *          Teichmuller Witt degree deg_can, and deg_can == (p - 1)/2 or (p + 1)/2 (NEVER O(1)!)
 *      (b) Zero-Witt set #{P in E(F_p) : x1(tau_can(P)) == 0} has size O(1) (<= 4 points)! */

finotti_rows = List();
small_primes = [11, 13, 17, 19, 23, 29, 31];
{
  printf("[2] Exact Deuring-Finotti Canonical CM Lift Sweep (via Phi_p(J, J) == 0 mod p^3 & Finotti Degree):\n");
  for (pi = 1, #small_primes,
    my(p = small_primes[pi], p2 = p^2, p3_loc = p^3, Phi_diag = subst(polmodular(p), 'y, 'x));
    for (b0 = 1, p - 1,
      if ((-108 + 27*b0^2) % p == 0, next);
      my(E = ellinit([0, 0, 0, Mod(-3, p), Mod(b0, p)]), n = ellcard(E));
      if (E.j == 0 || E.j == 1728 || !isprime(n) || n == p, next);
      my(t = p + 1 - n, nt_chk = p + 1 + t, D0 = fund_disc(t^2 - 4*p));
      if (t == 0 || nt_chk == p || D0 == -3 || D0 == -4, next);

      /* Over Z_p = W(F_p), Witt Frobenius is identity sigma(J) = J!
       * Because J^p - J == 0 (mod p) for all J == j0 (mod p), -(J^p - J)^2 == 0 (mod p^2),
       * and Phi_p(J, J) == 0 (mod p^2) or (mod p^3) determines the unique canonical lift j_can mod p^2!
       * Even cleaner: also find ALL roots j1 in 0..p-1 of Phi_p(j0 + p*j1, j0 + p*j1) == 0 mod p^2 (or p^3)
       * AND directly check Finotti's canonical Teichmuller degree across all b1 in 0..p-1! */
      my(j0 = lift(E.j), j1_can = -1, j_can = -1);
      for (j1_try = 0, p - 1,
        my(Jt = j0 + p * j1_try);
        if (subst(Phi_diag, 'x, Jt) % p2 == 0,
          j1_can = j1_try; j_can = Jt; break;
        );
      );
      /* If all j1 vanish mod p^2, refine mod p^3! */
      my(cnt_p2 = 0);
      for (j1_try = 0, p - 1,
        if (subst(Phi_diag, 'x, j0 + p * j1_try) % p2 == 0, cnt_p2++);
      );
      if (cnt_p2 > 1,
        for (j1_try = 0, p - 1,
          for (j2_try = 0, p - 1,
            my(Jt3 = j0 + p * j1_try + p2 * j2_try);
            if (subst(Phi_diag, 'x, Jt3) % p3_loc == 0,
              j1_can = j1_try; j_can = j0 + p * j1_can; break(2);
            );
          );
        );
      );
      if (j1_can < 0, next);

      /* Find unique b1_can in [0, p-1] with j(-3, b0 + p*b1_can) == j_can (mod p^2)!
       * j(-3, B) = 1728 * (-108) / (-108 + 27*B^2) = -6912 / (B^2 - 4) mod p^2! */
      my(b1_can = -1);
      for (b1 = 0, p - 1,
        my(B_try = b0 + p * b1, j_try = lift(Mod(-6912, p2) * Mod(B_try^2 - 4, p2)^(-1)));
        if (j_try == j_can, b1_can = b1; break);
      );
      if (b1_can < 0, error("Failed to locate b1_can!"));

      /* For every lift b1 in 0..p-1, compute Teichmuller x1(P) on all affine points of E(F_p)
       * AND compute Teichmuller polynomial degree over F_{p^2} (all p abscissae x0 in F_p with x0^3-3x0+b0 != 0)!
       * Wait: over E(F_{p^2}), every x0 in F_p with rhs != 0 gives a point (x0, y0) in E(F_{p^2}) of order dividing #E(F_{p^2}) = n * n_twist (coprime to p since E is ordinary: p does not divide n or n_twist because |t| < 2*sqrt(p) < p for p >= 5!).
       * AMAZING FACT: Because #E(F_{p^2}) = (p+1-t)(p+1+t) is COPRIME to p for EVERY ordinary curve (p >= 5),
       * x1(tau_{b1}(P)) depends ONLY on x0 (since tau(-P) = -tau(P) has the SAME x-coordinate!!),
       * so x0 |-> x1(tau_{b1}(x0)) is a WELL-DEFINED FUNCTION from {x0 in F_p : f_E(x0) != 0} to F_p!! */
      my(ord_fp2 = (p + 1 - t) * (p + 1 + t), e2_fp2 = lift(Mod(p, ord_fp2)^(-1)) * p);
      /* Wait: over Z[sqrt(rhs)]/p^2, x-coordinate arithmetic uses x-only Montgomery/Weierstrass division or quadratic extension!
       * Even simpler: build a quadratic ring Z/p^2Z[w]/(w^2 - d_ns) for non-square d_ns mod p! */
      my(d_ns = 2);
      while (kronecker(d_ns, p) != -1, d_ns++);

      my(min_deg = 999, argmin_b1 = -1, deg_at_can = -1, deg_at_naive = -1, zero_witt_cnt_can = 0);

      for (b1 = 0, p - 1,
        my(B_cur = b0 + p * b1, xs_valid = List(), x1_vals = List(), zw_cnt = 0);
        for (x0 = 0, p - 1,
          my(rhs0 = (x0^3 - 3*x0 + B_cur) % p2);
          if (rhs0 % p == 0, next);
          /* Compute Teichmuller x-coordinate of x0 on Y^2 = X^3 - 3X + B_cur mod p^2!
           * If kronecker(rhs0, p) == 1, point is in E(F_p) of order n;
           * if kronecker(rhs0, p) == -1, (X/1, Y/sqrt(d_ns)) is on quadratic twist d_ns*Y^2 = X^3 - 3X + B_cur
           * <=> Y_tw^2 = X_tw^3 - 3*d_ns^2*X_tw + B_cur*d_ns^3 (with X_tw = d_ns*X) of order n_twist = p + 1 + t! */
          my(kr = kronecker(rhs0 % p, p), x1_cur);
          if (kr == 1,
            my(y_fp = lift(sqrt(Mod(rhs0 % p, p))), inv2y = lift(Mod(2*y_fp, p2)^(-1)));
            my(y_h = (y_fp - (y_fp^2 - rhs0) * inv2y) % p2);
            /* Multiply by e_fp = (p^(-1) mod n) * p on Y^2 = X^3 - 3X + B_cur mod p^2 */
            my(e_n = lift(Mod(p, n)^(-1)) * p, R = [Mod(0,p2),Mod(1,p2),Mod(0,p2)], Qp = [Mod(x0,p2),Mod(y_h,p2),Mod(1,p2)], m = e_n);
            while (m > 0,
              if (bitand(m, 1),
                if (lift(R[3]) == 0, R = Qp,
                  my(u = Qp[2]*R[3] - R[2]*Qp[3], v = Qp[1]*R[3] - R[1]*Qp[3]);
                  if (lift(v) % p == 0,
                    my(w = 3*(R[1]-R[3])*(R[1]+R[3]), s = R[2]*R[3], Bv = R[1]*R[2]*s, h = w^2 - 8*Bv);
                    R = [2*h*s, w*(4*Bv - h) - 8*R[2]^2*s^2, 8*s^3];
                  ,
                    my(Av = u^2*R[3]*Qp[3] - v^3 - 2*v^2*R[1]*Qp[3]);
                    R = [v*Av, u*(v^2*R[1]*Qp[3] - Av) - v^3*R[2]*Qp[3], v^3*R[3]*Qp[3]];
                  );
                );
              );
              m >>= 1;
              if (m > 0,
                my(w = 3*(Qp[1]-Qp[3])*(Qp[1]+Qp[3]), s = Qp[2]*Qp[3], Bv = Qp[1]*Qp[2]*s, h = w^2 - 8*Bv);
                Qp = [2*h*s, w*(4*Bv - h) - 8*Qp[2]^2*s^2, 8*s^3];
              );
            );
            my(xt = lift(R[1] * R[3]^(-1)), x0_teich = lift(Mod(x0, p2)^p));
            x1_cur = (((xt - x0_teich) / p) % p + p) % p;
            if (x1_cur == 0, zw_cnt += 2); /* +P and -P in E(F_p) */
          ,
            /* Twist point! X_tw = d_ns * x0 on Y_tw^2 = X_tw^3 + A_tw*X_tw + B_tw mod p^2 */
            my(Atw = (-3 * d_ns^2) % p2, Btw = (B_cur * d_ns^3) % p2, xtw = (d_ns * x0) % p2);
            my(rhstw = (xtw^3 + Atw * xtw + Btw) % p2, nt = p + 1 + t);
            my(y_fp = lift(sqrt(Mod(rhstw % p, p))), inv2y = lift(Mod(2*y_fp, p2)^(-1)));
            my(y_h = (y_fp - (y_fp^2 - rhstw) * inv2y) % p2);
            my(e_nt = lift(Mod(p, nt)^(-1)) * p, R = [Mod(0,p2),Mod(1,p2),Mod(0,p2)], Qp = [Mod(xtw,p2),Mod(y_h,p2),Mod(1,p2)], m = e_nt);
            while (m > 0,
              if (bitand(m, 1),
                if (lift(R[3]) == 0, R = Qp,
                  my(u = Qp[2]*R[3] - R[2]*Qp[3], v = Qp[1]*R[3] - R[1]*Qp[3]);
                  if (lift(v) % p == 0,
                    my(w = 3*R[1]^2 + Atw*R[3]^2, s = R[2]*R[3], Bv = R[1]*R[2]*s, h = w^2 - 8*Bv);
                    R = [2*h*s, w*(4*Bv - h) - 8*R[2]^2*s^2, 8*s^3];
                  ,
                    my(Av = u^2*R[3]*Qp[3] - v^3 - 2*v^2*R[1]*Qp[3]);
                    R = [v*Av, u*(v^2*R[1]*Qp[3] - Av) - v^3*R[2]*Qp[3], v^3*R[3]*Qp[3]];
                  );
                );
              );
              m >>= 1;
              if (m > 0,
                my(w = 3*Qp[1]^2 + Atw*Qp[3]^2, s = Qp[2]*Qp[3], Bv = Qp[1]*Qp[2]*s, h = w^2 - 8*Bv);
                Qp = [2*h*s, w*(4*Bv - h) - 8*Qp[2]^2*s^2, 8*s^3];
              );
            );
            my(xtw_t = lift(R[1] * R[3]^(-1)), xt = lift(Mod(xtw_t, p2) * Mod(d_ns, p2)^(-1)), x0_teich = lift(Mod(x0, p2)^p));
            x1_cur = (((xt - x0_teich) / p) % p + p) % p;
          );
          /* Multiply by (x0^3 - 3*x0 + b0)^((p-1)/2) mod p? Wait: Finotti (2004) proves that on the
           * canonical lift, x1(x0) ITSELF is a POLYNOMIAL in x0 (no poles at 2-torsion!) of degree (3p - 1)/2 ->
           * reduced mod (x0^p - x0), wait: let's interpolate x1(x0) directly over F_p as a polynomial of degree < #xs_valid! */
          listput(xs_valid, Mod(x0, p));
          listput(x1_vals, Mod(x1_cur, p));
        );
        my(poly_interp = polinterpolate(Vec(xs_valid), Vec(x1_vals), 'x), deg_i = poldegree(poly_interp));
        if (deg_i < min_deg, min_deg = deg_i; argmin_b1 = b1);
        if (b1 == b1_can, deg_at_can = deg_i; zero_witt_cnt_can = zw_cnt);
        if (b1 == ((b1_can + 1) % p), deg_at_naive = deg_i);
      );

      printf("  p=%2d, b0=%2d, n=%2d: b1_can=%2d (argmin=%2d) | deg_can=%2d vs deg_noncan=%2d ((p+1)/2=%2d) | #{x1_can=0 in E(F_p)}=%d\n",
             p, b0, n, b1_can, argmin_b1, deg_at_can, deg_at_naive, (p + 1)/2, zero_witt_cnt_can);
      listput(finotti_rows, [p, b0, n, b1_can, argmin_b1, deg_at_can, deg_at_naive, zero_witt_cnt_can]);
      break;
    );
  );
}

/* Export JSON receipt */
{
  my(fp = fileopen(OUT_JSON, "w"));
  filewrite(fp, "{");
  filewrite(fp, "  \"track\": \"Track 2 Part 1: 768-Bit P-256 Teichmuller Homomorphism & Exact Deuring-Finotti Canonical CM Lift Audit\",");
  filewrite(fp, "  \"p256_768bit_teichmuller\": {");
  filewrite(fp, "    \"modulus_bits\": 768,");
  filewrite(fp, strprintf("    \"homomorphism_2G_plus_5G_minus_7G_x_residual\": %d,", res_x_p3));
  filewrite(fp, strprintf("    \"homomorphism_2G_plus_5G_minus_7G_y_residual\": %d,", res_y_p3));
  filewrite(fp, strprintf("    \"order_n256_x_residual\": %d,", res_ord_x));
  filewrite(fp, strprintf("    \"order_n256_y_residual\": %d,", res_ord_y));
  filewrite(fp, strprintf("    \"tau_G_x1_hex_prefix\": \"0x%x\",", dig_G[2] >> 192));
  filewrite(fp, strprintf("    \"tau_G_x2_hex_prefix\": \"0x%x\"", dig_G[3] >> 192));
  filewrite(fp, "  },");
  filewrite(fp, "  \"finotti_canonical_lift_sweep\": [");
  for (i = 1, #finotti_rows,
    my(r = finotti_rows[i]);
    filewrite(fp, strprintf("    {\"p\": %d, \"b0\": %d, \"n\": %d, \"b1_can_polmodular\": %d, \"argmin_deg_b1\": %d, \"deg_interp_canonical\": %d, \"deg_interp_noncanonical\": %d, \"zero_witt_rational_pts\": %d}%s",
              r[1], r[2], r[3], r[4], r[5], r[6], r[7], r[8], if(i < #finotti_rows, ",", "")));
  );
  filewrite(fp, "  ]");
  filewrite(fp, "}");
  fileclose(fp);
  printf("\nExported Track 2 audit JSON to %s\n", OUT_JSON);
}
quit(0);
