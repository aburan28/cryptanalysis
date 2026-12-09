/* ============================================================================
 * p256_intrinsic_cm.gp
 * Real 256-Bit NIST P-256 Intrinsic CM & Twist-Torsion Smoothness Audit
 * Workstream 1: Intrinsic Frobenius CM O_K = Z[pi_p], Twist-Torsion Elkies
 *               Kernels, Velu Isogenies, Couveignes-Lercier Periods, and
 *               Principal Smooth-Ideal Commutativity Obstruction.
 * ============================================================================ */

default(breakloop, 0);
default(parisizemax, 512*1024*1024);
default(realprecision, 38);

json_str(s) = Str("\"", s, "\"");
json_int_str(n) = Str("\"", n, "\"");

vec_to_json_strs(v) = {
  my(s = "[");
  for(i = 1, #v,
    if(i > 1, s = Str(s, ", "));
    s = Str(s, json_int_str(v[i]));
  );
  Str(s, "]");
};

vec_to_json_ints(v) = {
  my(s = "[");
  for(i = 1, #v,
    if(i > 1, s = Str(s, ", "));
    s = Str(s, v[i]);
  );
  Str(s, "]");
};

proj_mult_order(lam, l) = {
  my(cur = Mod(lam, l), d = 1);
  while(cur != Mod(1, l) && cur != Mod(-1, l),
    cur *= Mod(lam, l);
    d++;
  );
  d;
};

velu_from_roots(p, a_in, b_in, S, P_pt) = {
  my(a = Mod(a_in, p), b = Mod(b_in, p), v = Mod(0, p), w = Mod(0, p));
  my(px = Mod(P_pt[1], p), py = Mod(P_pt[2], p));
  my(X = px, Y_fac = Mod(1, p));
  for(i = 1, #S,
    my(xq = Mod(S[i], p));
    my(vq = 6*xq^2 + 2*a);
    my(uq = 4*(xq^3 + a*xq + b));
    v += vq;
    w += uq + xq*vq;
    my(dx = px - xq, inv1 = 1/dx, inv2 = inv1^2, inv3 = inv2*inv1);
    X += vq*inv1 + uq*inv2;
    Y_fac -= vq*inv2 + 2*uq*inv3;
  );
  my(A_new = a - 5*v, B_new = b - 7*w);
  [lift(A_new), lift(B_new), [lift(X), lift(py * Y_fac)]];
};

poly_from_roots_modp(rts, p) = {
  my(pol = Mod(1, p));
  for(i = 1, #rts, pol *= ('x - Mod(rts[i], p)));
  pol;
};

get_twist_abscissae_prime(all_abs, l) = {
  my(step = 34905 / l, m = (l - 1) / 2, v = vector(m));
  for(j = 1, m,
    v[j] = all_abs[j * step];
  );
  vecsort(v);
};

run_audit() = {
  my(p256, a256, b256, n256, Gx, Gy, E256, G256, j256, t256, mov_ok, pk, pm);
  my(D_cm, f_Dcm, D_cm_expected_primes, prod_chk, f_conductor, D0_cm);
  my(nt256, f_nt, nt_primes, nt_exps, p241);
  my(completely_split_primes_le_200, elkies_primes_le_50);
  my(d_tw, Et, T_34905, x_try, all_17452_abscissae, inv_d_tw, Cur);
  my(abs_3, abs_5, abs_13, abs_179, k3_twist, k5_twist, k13_twist, k179_twist, div179);
  my(velu_records, l_list, S_list, K_list, cl_records, cl_primes);
  my(L1_euler, L1_dirichlet, h_est_euler, log2_h_euler, h_est_dirich, log2_h_dirich);
  my(min_nonscalar_endomorphism_deg, x_test_256, Q256);
  my(iso13_1, E13_mid, G_mid, Q_mid, div13_mid, xp13_mid, xn5_mid, k13_dual, iso13_2, E13_end);
  my(u2_iso, u_iso, G_end_raw, Q_end_raw, G_cycle, Q_cycle, G_13, Q_13, cycle_sign, out_path);

  /* 1. NIST P-256 Parameters & Mandatory Safety Assertions */
  p256 = 2^256 - 2^224 + 2^192 + 2^96 - 1;
  a256 = -3;
  b256 = 0x5ac635d8aa3a93e7b3ebbd55769886bc651d06b0cc53b0f63bce3c3e27d2604b;
  n256 = 0xffffffff00000000ffffffffffffffffbce6faada7179e84f3b9cac2fc632551;
  Gx   = 0x6b17d1f2e12c4247f8bce6e563a440f277037d812deb33a0f4a13945d898c296;
  Gy   = 0x4fe342e2fe1a7f9b8ee7eb4a7c0f9e162bce33576b315ececbb6406837bf51f5;

  E256 = ellinit([Mod(a256, p256), Mod(b256, p256)]);
  G256 = [Mod(Gx, p256), Mod(Gy, p256)];

  if(!isprime(p256), error("FAIL: p256 not prime"));
  if(!isprime(n256), error("FAIL: n256 not prime"));
  if(E256.disc == 0, error("FAIL: singular curve"));
  j256 = lift(E256.j);
  if(j256 == 0 || j256 == 1728, error("FAIL: excluded j in {0, 1728}"));
  if(!ellisoncurve(E256, G256), error("FAIL: G256 not on E256"));
  if(ellmul(E256, G256, n256) != [0], error("FAIL: [n256]G256 != O"));

  t256 = p256 + 1 - n256;
  if(Mod(t256, p256) == 0, error("FAIL: supersingular"));
  if(Mod(t256, p256) == 1, error("FAIL: anomalous"));

  mov_ok = 1;
  pk = Mod(1, n256);
  pm = Mod(p256, n256);
  for(k = 1, 1000,
    pk *= pm;
    if(pk == 1, mov_ok = 0; break);
  );
  if(!mov_ok, error("FAIL: low MOV embedding degree <= 1000"));

  D_cm = t256^2 - 4*p256;
  f_Dcm = factor(D_cm);
  D_cm_expected_primes = [3, 5, 456597257999, 1428624589419343516204097, 46523541035814968339936406074986559003387];
  if(Vec(f_Dcm[2..6, 1]) != D_cm_expected_primes, error("FAIL: factor(D_cm) != expected"));
  prod_chk = -1;
  for(i = 1, #D_cm_expected_primes,
    if(!isprime(D_cm_expected_primes[i]), error("FAIL: D_cm factor not prime"));
    prod_chk *= D_cm_expected_primes[i];
  );
  if(prod_chk != D_cm, error("FAIL: D_cm factorization mismatch"));
  if(D_cm % 4 != 1, error("FAIL: D_cm not 1 mod 4"));
  f_conductor = 1;
  D0_cm = D_cm;
  if(D0_cm == -3 || D0_cm == -4, error("FAIL: excluded CM discriminant D0 in {-3, -4}"));

  print("[PASS] Part 1.1: NIST P-256 curve & CM discriminant assertions verified.");

  /* 2. Quadratic Twist Order Factorization & Rational Elkies Splitting Audit */
  nt256 = p256 + 1 + t256;
  f_nt = factor(nt256);
  nt_primes = Vec(f_nt[, 1]);
  nt_exps   = Vec(f_nt[, 2]);
  if(#nt_primes != 5 || nt_exps != [1, 1, 1, 1, 1], error("FAIL: unexpected twist factor structure"));
  for(i = 1, #nt_primes,
    if(!isprime(nt_primes[i]), error("FAIL: twist factor not prime"));
  );
  p241 = nt_primes[5];
  if(nt_primes[1] != 3 || nt_primes[2] != 5 || nt_primes[3] != 13 || nt_primes[4] != 179,
    error("FAIL: unexpected small twist primes")
  );
  if(3 * 5 * 13 * 179 * p241 != nt256, error("FAIL: twist product mismatch"));

  completely_split_primes_le_200 = List();
  elkies_primes_le_50 = List();
  forprime(l = 3, 200,
    my(kr = kronecker(D_cm, l));
    if(kr >= 0,
      my(rts = lift(polrootsmod(Mod(1, l)*'x^2 - Mod(t256, l)*'x + Mod(p256, l))));
      my(ords = apply(r -> proj_mult_order(r, l), rts));
      if(l <= 50, listput(elkies_primes_le_50, [l, kr, rts, ords]));
      for(j = 1, #rts,
        my(d = ords[j]);
        my(is_minus1 = (Mod(rts[j], l) == Mod(-1, l)));
        my(div_twist = (nt256 % l == 0));
        if((d == 1) != is_minus1, error("FAIL: d==1 != (lam == -1 mod l)"));
        if(is_minus1 && !div_twist, error("FAIL: lam == -1 but l does not divide #E^t"));
        if(d == 1, listput(completely_split_primes_le_200, l));
      );
    );
  );
  if(Vec(completely_split_primes_le_200) != [3, 5, 13, 179],
    error("FAIL: completely split primes <= 200 != [3, 5, 13, 179]")
  );
  print("[PASS] Part 1.2: Twist order certified (3*5*13*179*p241) and d_l=1 <=> l|#E^t verified for all l<=200.");

  /* 3. Explicit Twist-Torsion Abscissae (98 Prime-Order + 17,452 Cyclic) */
  d_tw = 2;
  while(kronecker(d_tw, p256) != -1, d_tw++);
  Et = ellinit([Mod(a256 * d_tw^2, p256), Mod(b256 * d_tw^3, p256)]);

  T_34905 = [0];
  x_try = 1;
  while(1,
    my(rhs = Mod(x_try, p256)^3 + Et.a4 * Mod(x_try, p256) + Et.a6);
    if(kronecker(lift(rhs), p256) == 1,
      my(y_try = sqrt(rhs));
      my(Pt = [Mod(x_try, p256), y_try]);
      my(Cand = ellmul(Et, Pt, p241));
      if(ellmul(Et, Cand, 34905) != [0], error("FAIL: twist card mismatch!"));
      if(ellmul(Et, Cand, 34905/3) != [0] &&
         ellmul(Et, Cand, 34905/5) != [0] &&
         ellmul(Et, Cand, 34905/13) != [0] &&
         ellmul(Et, Cand, 34905/179) != [0],
        T_34905 = Cand;
        break;
      );
    );
    x_try++;
  );

  all_17452_abscissae = vector(17452);
  inv_d_tw = Mod(1, p256) / Mod(d_tw, p256);
  Cur = [0];
  for(k = 1, 17452,
    Cur = elladd(Et, Cur, T_34905);
    my(x_E = lift(Cur[1] * inv_d_tw));
    all_17452_abscissae[k] = x_E;
    my(rhs_E = lift(Mod(x_E, p256)^3 + Mod(a256, p256)*Mod(x_E, p256) + Mod(b256, p256)));
    if(kronecker(rhs_E, p256) != -1, error("FAIL: twist torsion abscissa lifted to E(F_p)!"));
  );
  if(#Set(all_17452_abscissae) != 17452, error("FAIL: 17452 abscissae not all distinct"));

  abs_3   = get_twist_abscissae_prime(all_17452_abscissae, 3);
  abs_5   = get_twist_abscissae_prime(all_17452_abscissae, 5);
  abs_13  = get_twist_abscissae_prime(all_17452_abscissae, 13);
  abs_179 = get_twist_abscissae_prime(all_17452_abscissae, 179);
  if(#abs_3 + #abs_5 + #abs_13 + #abs_179 != 98, error("FAIL: total prime twist abscissae != 98"));

  k3_twist   = poly_from_roots_modp(abs_3, p256);
  k5_twist   = poly_from_roots_modp(abs_5, p256);
  k13_twist  = poly_from_roots_modp(abs_13, p256);
  k179_twist = poly_from_roots_modp(abs_179, p256);

  for(idx = 1, 3,
    my(l = [3, 5, 13][idx]);
    my(kt = [k3_twist, k5_twist, k13_twist][idx]);
    my(divp = elldivpol(E256, l));
    my(xp = lift(Mod('x, divp)^p256) * Mod(1, p256));
    my(g = gcd(divp, xp - 'x));
    g /= pollead(g);
    if(g != kt, error(Str("FAIL: gcd(psi_", l, ", x^p-x) != twist kernel poly")));
  );
  div179 = elldivpol(E256, 179);
  if(div179 % k179_twist != 0, error("FAIL: k179_twist does not divide psi_179"));

  print("[PASS] Part 1.3: All 98 prime-order (1+2+6+89) and all 17,452 cyclic twist-torsion abscissae certified.");

  /* 4. Explicit Velu l-Isogenies on Real G256 for l in {3, 5, 13, 179} */
  velu_records = List();
  l_list = [3, 5, 13, 179];
  S_list = [abs_3, abs_5, abs_13, abs_179];
  K_list = [k3_twist, k5_twist, k13_twist, k179_twist];
  for(idx = 1, 4,
    my(l = l_list[idx], S = S_list[idx], kl = K_list[idx]);
    my(vr = velu_from_roots(p256, a256, b256, S, [Gx, Gy]));
    my(A_l = vr[1], B_l = vr[2], G_l_coords = vr[3]);
    my(E_l = ellinit([Mod(A_l, p256), Mod(B_l, p256)]));
    my(G_l = [Mod(G_l_coords[1], p256), Mod(G_l_coords[2], p256)]);

    if(E_l.disc == 0, error("FAIL: singular Velu codomain"));
    my(j_l = lift(E_l.j));
    if(j_l == 0 || j_l == 1728, error("FAIL: excluded j on Velu codomain"));
    if(!ellisoncurve(E_l, G_l), error("FAIL: phi_l(G256) not on E_l"));
    if(G_l == [0], error("FAIL: phi_l(G256) == O"));
    if(ellmul(E_l, G_l, n256) != [0], error("FAIL: [n256] phi_l(G256) != O"));

    my(iso_gp = ellisogeny(E256, kl));
    my(G_gp = ellisogenyapply(iso_gp[2], G256));
    if(iso_gp[1][4] != Mod(A_l, p256) || iso_gp[1][5] != Mod(B_l, p256) || G_gp != G_l,
      error(Str("FAIL: pointwise Velu mismatch with ellisogeny at l=", l))
    );
    my(mod_ok = 1);
    if(l <= 23,
      my(Phi = polmodular(l));
      mod_ok = (subst(subst(Phi, 'x, E256.j), 'y, E_l.j) == 0);
      if(!mod_ok, error("FAIL: Phi_l(j0, j_l) != 0"));
    );
    listput(velu_records, [l, A_l, B_l, j_l, G_l_coords[1], G_l_coords[2], mod_ok && l <= 23]);
  );
  print("[PASS] Part 1.4: Explicit Velu l-isogenies certified on real G256 for l in {3, 5, 13, 179}.");

  /* 5. Couveignes-Lercier Gaussian Elliptic Periods for l in {11, 13, 17, 23} */
  cl_records = List();
  cl_primes = [11, 13, 17, 23];
  for(idx = 1, #cl_primes,
    my(l = cl_primes[idx]);
    my(divp = elldivpol(E256, l));
    my(xp = lift(Mod('x, divp)^p256) * Mod(1, p256));
    my(rts = lift(polrootsmod(Mod(1, l)*'x^2 - Mod(t256, l)*'x + Mod(p256, l))));
    my(Phi = polmodular(l));
    for(r_i = 1, #rts,
      my(lam = rts[r_i]);
      my(d_ord = proj_mult_order(lam, l));
      my(e_orbits = (l - 1) / (2 * d_ord));
      my(xn = ellxn(E256, lam));
      my(kl = gcd(divp, xp * xn[2] - xn[1]));
      kl /= pollead(kl);
      if(poldegree(kl) != (l - 1)/2, error("FAIL: unexpected Elkies kernel degree"));

      my(iso = ellisogeny(E256, kl));
      my(E_img = ellinit(iso[1]));
      my(G_img = ellisogenyapply(iso[2], G256));
      if(subst(subst(Phi, 'x, E256.j), 'y, E_img.j) != 0, error("FAIL: CL Phi_l != 0"));
      if(ellmul(E_img, G_img, n256) != [0], error("FAIL: CL [n256]phi(G) != O"));

      my(fac = factor(kl));
      my(periods = vector(matsize(fac)[1]));
      for(m = 1, matsize(fac)[1],
        my(fm = fac[m, 1]);
        fm /= pollead(fm);
        if(poldegree(fm) != d_ord, error("FAIL: orbit factor degree != d_ord"));
        periods[m] = lift(-polcoeff(fm, d_ord - 1));
      );
      periods = vecsort(periods);
      my(full_trace = lift(-polcoeff(kl, (l - 1)/2 - 1)));
      my(sum_p = Mod(0, p256));
      for(m = 1, #periods, sum_p += Mod(periods[m], p256));
      if(lift(sum_p) != full_trace, error("FAIL: sum of CL periods != kernel trace"));

      listput(cl_records, [l, lam, d_ord, e_orbits, full_trace, periods, lift(E_img.j)]);
    );
  );
  print("[PASS] Part 1.5: Couveignes-Lercier Gaussian elliptic periods computed for l in {11, 13, 17, 23}.");

  /* 6. Analytic Class Number h(O_K) & O_K-Commutativity Obstruction Verification */
  L1_euler = 1.0;
  forprime(l = 2, 200000, L1_euler /= (1.0 - kronecker(D_cm, l) / l));
  L1_dirichlet = 0.0;
  for(m = 1, 200000, L1_dirichlet += kronecker(D_cm, m) * 1.0 / m);

  h_est_euler = sqrt(-D_cm) / Pi * L1_euler;
  log2_h_euler = log(h_est_euler) / log(2);
  h_est_dirich = sqrt(-D_cm) / Pi * L1_dirichlet;
  log2_h_dirich = log(h_est_dirich) / log(2);

  min_nonscalar_endomorphism_deg = (1 + (-D_cm)) / 4;

  x_test_256 = 0x29a4f81c73e90512bb71d483910467a8c91e3b450192837465a1b2c3d4e5f607;
  Q256 = ellmul(E256, G256, x_test_256);

  iso13_1 = ellisogeny(E256, k13_twist);
  E13_mid = ellinit(iso13_1[1]);
  G_mid   = ellisogenyapply(iso13_1[2], G256);
  Q_mid   = ellisogenyapply(iso13_1[2], Q256);

  div13_mid = elldivpol(E13_mid, 13);
  xp13_mid  = lift(Mod('x, div13_mid)^p256) * Mod(1, p256);
  xn5_mid   = ellxn(E13_mid, 5);
  k13_dual  = gcd(div13_mid, xp13_mid * xn5_mid[2] - xn5_mid[1]);
  k13_dual /= pollead(k13_dual);
  iso13_2   = ellisogeny(E13_mid, k13_dual);
  E13_end   = ellinit(iso13_2[1]);
  if(E13_end.j != E256.j, error("FAIL: principal cycle (13) did not return to j(E256)!"));

  u2_iso = (E13_end.a6 / E256.a6) / (E13_end.a4 / E256.a4);
  u_iso  = sqrt(u2_iso);
  G_end_raw = ellisogenyapply(iso13_2[2], G_mid);
  Q_end_raw = ellisogenyapply(iso13_2[2], Q_mid);
  G_cycle = [G_end_raw[1] / u2_iso, G_end_raw[2] / (u_iso * u2_iso)];
  Q_cycle = [Q_end_raw[1] / u2_iso, Q_end_raw[2] / (u_iso * u2_iso)];

  G_13 = ellmul(E256, G256, 13);
  Q_13 = ellmul(E256, Q256, 13);
  cycle_sign = 0;
  if(G_cycle == G_13 && Q_cycle == Q_13, cycle_sign = 1);
  if(G_cycle == ellneg(E256, G_13) && Q_cycle == ellneg(E256, Q_13), cycle_sign = -1);
  if(cycle_sign == 0, error("FAIL: principal cycle did not act as +-[13] on (G256, Q256)!"));

  print("[PASS] Part 1.6: h(O_K) ~= 2^", Strprintf("%.4f", log2_h_euler),
        " and principal smooth-ideal cycle obstruction verified (sign=", cycle_sign, ").");

  /* 7. Write Complete Audit JSON to p256_cm_audit.json */
  out_path = "track1_intrinsic_cm_isogeny_smoothness/p256_cm_audit.json";
  extern(Str("rm -f ", out_path));

  write(out_path, "{");
  write(out_path, "  \"curve\": \"NIST P-256 (secp256r1)\",");
  write(out_path, Str("  \"p256\": ", json_int_str(p256), ","));
  write(out_path, Str("  \"a256\": ", a256, ","));
  write(out_path, Str("  \"b256\": ", json_int_str(b256), ","));
  write(out_path, Str("  \"n256\": ", json_int_str(n256), ","));
  write(out_path, Str("  \"Gx\": ", json_int_str(Gx), ","));
  write(out_path, Str("  \"Gy\": ", json_int_str(Gy), ","));
  write(out_path, Str("  \"t256\": ", json_int_str(t256), ","));
  write(out_path, Str("  \"j256\": ", json_int_str(j256), ","));
  write(out_path, Str("  \"disc_E256_mod_p\": ", json_int_str(lift(E256.disc)), ","));
  write(out_path, "  \"safety_assertions\": {");
  write(out_path, "    \"p256_is_prime\": true,");
  write(out_path, "    \"n256_is_prime\": true,");
  write(out_path, "    \"disc_nonzero\": true,");
  write(out_path, "    \"j_not_0_or_1728\": true,");
  write(out_path, "    \"D0_not_minus3_or_minus4\": true,");
  write(out_path, "    \"not_supersingular\": true,");
  write(out_path, "    \"not_anomalous\": true,");
  write(out_path, "    \"mov_embedding_degree_gt_1000\": true");
  write(out_path, "  },");
  write(out_path, "  \"intrinsic_cm_order\": {");
  write(out_path, Str("    \"Delta_CM\": ", json_int_str(D_cm), ","));
  write(out_path, Str("    \"Delta_CM_mod_4\": ", D_cm % 4, ","));
  write(out_path, Str("    \"conductor_f\": ", f_conductor, ","));
  write(out_path, Str("    \"fundamental_D0\": ", json_int_str(D0_cm), ","));
  write(out_path, "    \"Z_pi_equals_maximal_O_K\": true,");
  write(out_path, Str("    \"Delta_CM_prime_factors\": ", vec_to_json_strs(D_cm_expected_primes), ","));
  write(out_path, "    \"all_Delta_CM_factors_certified_prime\": true,");
  write(out_path, Str("    \"L1_chi_euler_l_le_200000\": ", Strprintf("%.15f", L1_euler), ","));
  write(out_path, Str("    \"L1_chi_dirichlet_m_le_200000\": ", Strprintf("%.15f", L1_dirichlet), ","));
  write(out_path, Str("    \"log2_h_O_K_euler\": ", Strprintf("%.8f", log2_h_euler), ","));
  write(out_path, Str("    \"log2_h_O_K_dirichlet\": ", Strprintf("%.8f", log2_h_dirich), ","));
  write(out_path, Str("    \"min_nonscalar_endomorphism_degree\": ", json_int_str(min_nonscalar_endomorphism_deg)));
  write(out_path, "  },");
  write(out_path, "  \"quadratic_twist_torsion\": {");
  write(out_path, Str("    \"twist_order_nt256\": ", json_int_str(nt256), ","));
  write(out_path, Str("    \"twist_prime_factors\": ", vec_to_json_strs(nt_primes), ","));
  write(out_path, "    \"all_5_twist_factors_certified_prime\": true,");
  write(out_path, "    \"small_twist_torsion_cofactor\": 34905,");
  write(out_path, "    \"cyclic_twist_torsion_abscissae_count\": 17452,");
  write(out_path, "    \"all_17452_distinct_and_nonresidue_on_E256\": true,");
  write(out_path, Str("    \"completely_split_elkies_primes_le_200\": ", vec_to_json_ints(Vec(completely_split_primes_le_200)), ","));
  write(out_path, "    \"prime_order_elkies_twist_abscissae_total_count\": 98,");
  write(out_path, "    \"abscissae_by_prime\": {");
  write(out_path, Str("      \"3\": ", vec_to_json_strs(abs_3), ","));
  write(out_path, Str("      \"5\": ", vec_to_json_strs(abs_5), ","));
  write(out_path, Str("      \"13\": ", vec_to_json_strs(abs_13), ","));
  write(out_path, Str("      \"179\": ", vec_to_json_strs(abs_179)));
  write(out_path, "    }");
  write(out_path, "  },");
  write(out_path, "  \"velu_isogeny_verifications\": [");
  for(i = 1, #velu_records,
    my(r = velu_records[i], comma = if(i < #velu_records, ",", ""));
    write(out_path, "    {");
    write(out_path, Str("      \"ell\": ", r[1], ","));
    write(out_path, Str("      \"A_codomain\": ", json_int_str(r[2]), ","));
    write(out_path, Str("      \"B_codomain\": ", json_int_str(r[3]), ","));
    write(out_path, Str("      \"j_codomain\": ", json_int_str(r[4]), ","));
    write(out_path, Str("      \"phi_G256_x\": ", json_int_str(r[5]), ","));
    write(out_path, Str("      \"phi_G256_y\": ", json_int_str(r[6]), ","));
    write(out_path, "      \"n256_times_phi_G256_is_O\": true,");
    write(out_path, Str("      \"modular_poly_verified\": ", if(r[7], "true", "false")));
    write(out_path, Str("    }", comma));
  );
  write(out_path, "  ],");
  write(out_path, "  \"couveignes_lercier_elliptic_periods\": [");
  for(i = 1, #cl_records,
    my(r = cl_records[i], comma = if(i < #cl_records, ",", ""));
    write(out_path, "    {");
    write(out_path, Str("      \"ell\": ", r[1], ","));
    write(out_path, Str("      \"frobenius_eigenvalue_mod_ell\": ", r[2], ","));
    write(out_path, Str("      \"orbit_degree_d_ell\": ", r[3], ","));
    write(out_path, Str("      \"num_orbits_e_ell\": ", r[4], ","));
    write(out_path, Str("      \"kernel_trace_s1\": ", json_int_str(r[5]), ","));
    write(out_path, Str("      \"Fp_gaussian_elliptic_periods\": ", vec_to_json_strs(r[6]), ","));
    write(out_path, Str("      \"codomain_j\": ", json_int_str(r[7]), ","));
    write(out_path, "      \"modular_poly_and_subgroup_order_verified\": true");
    write(out_path, Str("    }", comma));
  );
  write(out_path, "  ],");
  write(out_path, "  \"principal_ideal_commutativity_obstruction\": {");
  write(out_path, "    \"tested_cycle\": \"(13) = (13, pi_p - 12) * (13, pi_p - 5)\",");
  write(out_path, Str("    \"induced_scalar_on_E_Fp\": ", 13 * cycle_sign, ","));
  write(out_path, "    \"G256_and_Q256_verified\": true,");
  write(out_path, "    \"resulting_dlp_equation_mod_n256\": \"0 * x == 0 (mod n256)\",");
  write(out_path, "    \"linearly_independent_constraints_gained\": 0");
  write(out_path, "  }");
  write(out_path, "}");

  print("[DONE] Wrote ", out_path);
};

run_audit();
quit;
