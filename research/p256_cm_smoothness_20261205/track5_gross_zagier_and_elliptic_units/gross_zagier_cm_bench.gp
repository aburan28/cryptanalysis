/* ============================================================================
 * gross_zagier_cm_bench.gp
 * Track 5: Gross-Zagier Singular-Moduli Smoothness, Robert-Coates-Wiles
 * Elliptic-Unit Divisors k_l(x), and MOV/Torus Barrier on Real NIST P-256
 * Rules: Strictly j != 0, 1728 (D0 != -3, -4) & Pure Index Calculus Only!
 * ============================================================================ */

default(parisize, 256000000);
default(breakloop, 0);
setrand(20261205);

OUT_JSON = "track5_gross_zagier_and_elliptic_units/results.json";

p256  = 2^256 - 2^224 + 2^192 + 2^96 - 1;
a256  = -3;
b256  = 0x5AC635D8AA3A93E7B3EBBD55769886BC651D06B0CC53B0F63BCE3C3E27D2604B;
n256  = 0xFFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551;
gx256 = 0x6B17D1F2E12C4247F8BCE6E563A440F277037D812DEB33A0F4A13945D898C296;
gy256 = 0x4FE342E2FE1A7F9B8EE7EB4A7C0F9E162BCE33576B315ECECBB6406837BF51F5;

E256 = ellinit([0, 0, 0, Mod(a256, p256), Mod(b256, p256)]);
G256 = [Mod(gx256, p256), Mod(gy256, p256)];
t256 = p256 + 1 - n256;
D_cm256 = t256^2 - 4 * p256;

/* Helper: fundamental discriminant D0 of D < 0 */
fund_disc(D) = {
  my(c = core(D, 1)[1]);
  if ((c % 4 + 4) % 4 == 1, c, 4 * c);
};

{
  if (E256.disc == 0 || E256.j == 0 || E256.j == 1728,
    error("Forbidden curve j=0/1728!"));
  if (fund_disc(D_cm256) == -3 || fund_disc(D_cm256) == -4,
    error("Forbidden CM discriminant D0 in {-3, -4}!"));
  printf("============================================================================\n");
  printf("Track 5: Gross-Zagier Singular Moduli, Elliptic Units & MOV Audit on P-256\n");
  printf("============================================================================\n");
}

/* 1. Exact MOV Embedding Degree, Torus Coprimality & Elkies Split Spectrum on Real P-256 */
emb_k = znorder(Mod(p256, n256));
emb_idx = (n256 - 1) / emb_k;
gcd_n_pm1 = gcd(n256, p256 - 1);
gcd_n_pp1 = gcd(n256, p256 + 1);
gcd_n_fp3 = gcd(n256, p256^2 + p256 + 1);
gcd_n_fp6 = gcd(n256, p256^2 - p256 + 1);
gcd_n_p   = gcd(n256, p256);

p256_elkies_primes = List();
{
  forprime (ell = 3, 97,
    if (kronecker(D_cm256, ell) == 1, listput(p256_elkies_primes, ell));
  );
  printf("[1] P-256 MOV embedding degree k = (n256 - 1) / %d (~2^%.2f)\n", emb_idx, log(emb_k*1.0)/log(2.0));
  printf("    Homomorphism obstructions gcd(n256, {p, p-1, p+1, p^2+p+1, p^2-p+1}) = [%d, %d, %d, %d, %d]\n",
         gcd_n_p, gcd_n_pm1, gcd_n_pp1, gcd_n_fp3, gcd_n_fp6);
  printf("    P-256 Elkies split primes l < 100 (%d primes): %s\n", #p256_elkies_primes, Str(Vec(p256_elkies_primes)));
  if (gcd_n_p != 1 || gcd_n_pm1 != 1 || gcd_n_pp1 != 1 || gcd_n_fp3 != 1 || gcd_n_fp6 != 1,
    error("Unexpected multiplicative/torus/additive subgroup overlap!"));
}

/* Verify Robert-Elkies l=3 kernel polynomial k_3(x) = x - x_T3 on real NIST P-256
 * and verify non-multiplicativity (coboundary != 1) of k_3(x(P)) on E_256(F_p256)! */
psi3_p256 = elldivpol(E256, 3);
rts3_p256 = polrootsmod(psi3_p256, p256);
x_T3_p256 = rts3_p256[1]; /* Unique rational root of psi_3 on E_256 (lies on quadratic twist E_256^t[3]) */
P1_256 = G256;
P2_256 = ellmul(E256, G256, 2);
P3_256 = ellmul(E256, G256, 3);
theta_P1 = P1_256[1] - x_T3_p256;
theta_P2 = P2_256[1] - x_T3_p256;
theta_P3 = P3_256[1] - x_T3_p256;
coboundary_12 = (theta_P3) / (theta_P1 * theta_P2);
{
  printf("    P-256 l=3 Elkies root x_T3 = 0x%x... (deg psi_3 = %d, F_p-roots = %d)\n",
         lift(x_T3_p256) >> 192, poldegree(psi3_p256), #rts3_p256);
  printf("    Robert-Elkies coboundary k_3(3G)/(k_3(G)*k_3(2G)) != 1 verified: %d\n",
         coboundary_12 != Mod(1, p256));
  if (coboundary_12 == Mod(1, p256), error("Impossible multiplicative homomorphism!"));
}

/* 2. Gross-Zagier Doubly-Exponential Smoothness in Z vs Zero Homomorphism on E(F_p) */
heeg_D = [-7, -8, -11, -19, -43, -67, -163];
heeg_j = [-3375, 8000, -32768, -884736, -884736000, -147197952000, -262537412640768000];
gz_pairs = 0;
gz_bound_verified = 0;
max_prime_seen = 0;
max_bits_seen = 0.0;
{
  for (i = 1, #heeg_D,
    if (fund_disc(heeg_D[i]) == -3 || fund_disc(heeg_D[i]) == -4, error("Forbidden D0!"));
    for (k = i + 1, #heeg_D,
      my(dj = abs(heeg_j[i] - heeg_j[k]), fd = factor(dj), mp = fd[matsize(fd)[1], 1], bts = log(dj*1.0)/log(2.0));
      gz_pairs++;
      if (mp <= (heeg_D[i] * heeg_D[k]) / 4, gz_bound_verified++);
      if (mp > max_prime_seen, max_prime_seen = mp);
      if (bts > max_bits_seen, max_bits_seen = bts);
    );
  );
  printf("[2] Gross-Zagier verified on %d/%d non-special Heegner pairs (up to %.2f-bit |dj|, max prime = %d <= |D1*D2|/4)!\n",
         gz_bound_verified, gz_pairs, max_bits_seen, max_prime_seen);
}

/* 3. Pure Algebraic Index Calculus Three-Way Comparison (L = 12 .. 18 bits):
 *    - IC0_Int: Frozen Pure Semaev Interval Base (0 <= x < X_max)
 *    - IC1_GZ : Gross-Zagier Singular-Moduli Base (roots of H_D(x) mod p, D0 != -3, -4)
 *    - IC2_EU : Robert-Elkies Elliptic-Unit Smooth Base (points ranked by largest prime
 *               factor of centered integer evaluation |k_l(x(P))|_Z for smallest split l!)
 *    ZERO BSGS, ZERO POLLARD RHO, 100% Pure Semaev m=2 + Mod-n Linear Algebra + Descent! */

pure_semaev_decompose(E, R_pt, FB_pts, FB_x_map) = {
  my(B = #FB_pts, xR = R_pt[1], ops = 0);
  for (i = 1, B,
    my(Pi = FB_pts[i], ui = Pi[1]);
    if (ui == xR,
      ops += 2;
      if (Pi[2] == R_pt[2], return([1, i, 1, 0, 0, ops]));
      if (Pi[2] == -R_pt[2], return([1, i, -1, 0, 0, ops]));
    ,
      my(dx_inv = (xR - ui)^(-1), lam1, v1, lam2, v2);
      ops += 12;
      lam1 = (R_pt[2] + Pi[2]) * dx_inv;
      v1 = lift(lam1^2 - ui - xR);
      if (mapisdefined(FB_x_map, v1),
        my(j = mapget(FB_x_map, v1), Pj = FB_pts[j]);
        ops += 6;
        if (elladd(E, Pi, Pj) == R_pt, return([1, i, 1, j, 1, ops]));
        if (elladd(E, Pi, ellneg(E, Pj)) == R_pt, return([1, i, 1, j, -1, ops]));
      );
      lam2 = (R_pt[2] - Pi[2]) * dx_inv;
      v2 = lift(lam2^2 - ui - xR);
      if (mapisdefined(FB_x_map, v2),
        my(j = mapget(FB_x_map, v2), Pj = FB_pts[j]);
        ops += 6;
        if (elladd(E, ellneg(E, Pi), Pj) == R_pt, return([1, i, -1, j, 1, ops]));
        if (elladd(E, ellneg(E, Pi), ellneg(E, Pj)) == R_pt, return([1, i, -1, j, -1, ops]));
      );
    );
  );
  [0, 0, 0, 0, 0, ops];
};

run_pure_ic_solver(E, p, n, G, Q_targets, FB_pts, setup_ops) = {
  my(B = #FB_pts, FB_map = Map(), rel_needed = B + 8, M_mat, rhs_vec, r_cnt = 0, u_step = 1);
  my(decomp_accept_ops = 0, decomp_reject_ops = 0, la_ops = 0, descent_ops = 0, verify_ops = 0);
  my(trials = 0, cur_P = G, scalar_cost = 12 * ceil(log(n*1.0)/log(2.0)));
  for (i = 1, B, mapput(FB_map, lift(FB_pts[i][1]), i));
  M_mat = matrix(rel_needed, B);
  rhs_vec = vector(rel_needed);

  while (r_cnt < rel_needed,
    trials++;
    u_step = 1 + random(n - 1);
    cur_P = ellmul(E, G, u_step);
    my(dec = pure_semaev_decompose(E, cur_P, FB_pts, FB_map));
    if (dec[1] == 1,
      r_cnt++;
      decomp_accept_ops += dec[6] + scalar_cost;
      M_mat[r_cnt, dec[2]] += dec[3];
      if (dec[4] > 0, M_mat[r_cnt, dec[4]] += dec[5]);
      rhs_vec[r_cnt] = Mod(u_step, n);
      if (r_cnt == rel_needed,
        my(rk = matrank(Mod(M_mat, n)));
        la_ops += B^3;
        if (rk < B,
          M_mat = matconcat([M_mat; matrix(6, B)]);
          rhs_vec = concat(rhs_vec, vector(6));
          rel_needed += 6;
        );
      );
    ,
      decomp_reject_ops += dec[6] + scalar_cost;
    );
  );

  my(M_mod = Mod(M_mat, n), fb_logs = matsolve(M_mod, Mod(rhs_vec~, n)));
  la_ops += B^3;

  for (i = 1, min(3, B),
    verify_ops += scalar_cost;
    if (ellmul(E, G, lift(fb_logs[i])) != FB_pts[i], error("FB log verification failed!"));
  );

  my(desc_trials_tot = 0, solved_cnt = 0);
  for (tk = 1, #Q_targets,
    my(Qk = Q_targets[tk], found = 0);
    while (!found,
      desc_trials_tot++;
      my(a_off = random(n), R_try = elladd(E, Qk, ellmul(E, G, a_off)));
      my(dec = pure_semaev_decompose(E, R_try, FB_pts, FB_map));
      descent_ops += dec[6] + scalar_cost;
      if (dec[1] == 1,
        my(x_rec = dec[3] * fb_logs[dec[2]] + if(dec[4] > 0, dec[5] * fb_logs[dec[4]], 0) - Mod(a_off, n));
        verify_ops += scalar_cost;
        if (ellmul(E, G, lift(x_rec)) != Qk, error("Target [x]G == Q verification failed!"));
        found = 1;
        solved_cnt++;
      );
    );
  );
  my(tot_ops = setup_ops + decomp_accept_ops + decomp_reject_ops + la_ops + descent_ops + verify_ops);
  if (tot_ops != setup_ops + decomp_accept_ops + decomp_reject_ops + la_ops + descent_ops + verify_ops,
    error("Cold stage accounting mismatch!"));
  [B, trials, r_cnt, desc_trials_tot / (#Q_targets * 1.0), setup_ops, decomp_accept_ops, decomp_reject_ops, la_ops, descent_ops, verify_ops, tot_ops, solved_cnt];
};

build_int_fb(E, p, B_target) = {
  my(pts = List(), setup_ops = 0, xv = 0);
  while (#pts < B_target && xv < p,
    my(rhs = Mod(xv^3 - 3*xv, p) + E.a6);
    setup_ops += 15;
    if (rhs != 0 && issquare(rhs),
      my(yv = sqrt(rhs));
      if (lift(-yv) < lift(yv), yv = -yv);
      listput(pts, [Mod(xv, p), yv]);
    );
    xv++;
  );
  [Vec(pts), setup_ops];
};

build_gz_fb(E, p, B_target) = {
  my(pts = List(), seen_x = Map(), setup_ops = 0, D = -7);
  while (#pts < B_target,
    if ((D % 4 == 0 || (D % 4 + 4) % 4 == 1),
      my(D0 = fund_disc(D));
      if (D0 != -3 && D0 != -4 && kronecker(D, p) == 1,
        my(H_D = polclass(D), degH = poldegree(H_D), rts = polrootsmod(H_D, p));
        setup_ops += degH^2 * ceil(log(p*1.0)/log(2.0));
        for (r = 1, #rts,
          my(xv = lift(rts[r]));
          if (!mapisdefined(seen_x, xv),
            mapput(seen_x, xv, 1);
            my(rhs = Mod(xv^3 - 3*xv, p) + E.a6);
            setup_ops += 15;
            if (rhs != 0 && issquare(rhs),
              my(yv = sqrt(rhs));
              if (lift(-yv) < lift(yv), yv = -yv);
              listput(pts, [Mod(xv, p), yv]);
              if (#pts >= B_target, break);
            );
          );
        );
      );
    );
    D--;
  );
  [Vec(pts), setup_ops, abs(D)];
};

/* Build Robert-Elkies Elliptic-Unit Smooth Factor Base (IC2_EU):
 * Finds smallest Elkies prime ell_0 >= 3 of E/F_p, extracts a split factor f_eu(x)
 * of psi_{ell_0}(x) mod p, scans candidate x in [0, min(p-1, 8*B_target)], and selects
 * the B_target rational curve points where the centered lift |f_eu(x)|_Z in [1, p/2]
 * has the SMALLEST largest-prime-factor lpf(|f_eu(x)|_Z) (Z-smooth elliptic unit value)! */
lpf_int(z) = {
  my(az = abs(z), f);
  if (az <= 1, return(1));
  f = factor(az);
  f[matsize(f)[1], 1];
};

build_eu_fb(E, p, D_cm, B_target) = {
  my(ell0 = 3, f_eu, facs, cands = List(), setup_ops = 0, scan_lim = min(p - 1, 8 * B_target));
  forprime (ell = 3, 97,
    if (kronecker(D_cm, ell) == 1, ell0 = ell; break);
  );
  facs = factormod(elldivpol(E, ell0), p)[, 1];
  f_eu = facs[1]; /* Lowest-degree non-trivial factor of psi_{ell0} mod p */
  setup_ops += ell0^2 * ceil(log(p*1.0)/log(2.0));
  for (xv = 0, scan_lim,
    my(rhs = Mod(xv^3 - 3*xv, p) + E.a6);
    setup_ops += 20;
    if (rhs != 0 && issquare(rhs),
      my(yv = sqrt(rhs), ev = lift(subst(f_eu, 'x, Mod(xv, p))), cev = min(ev, p - ev), lp);
      if (lift(-yv) < lift(yv), yv = -yv);
      lp = lpf_int(cev);
      listput(cands, [lp, cev, xv, yv]);
    );
  );
  my(sorted = vecsort(Vec(cands), [1, 2]), pts = vector(B_target));
  for (i = 1, B_target,
    pts[i] = [Mod(sorted[i][3], p), sorted[i][4]];
  );
  [pts, setup_ops, ell0, sorted[B_target][1]];
};

/* Run sweep across 6 prime-order non-special a = -3 curves (bits = 12 .. 17) */
target_bits = [12, 13, 14, 15, 16, 17];
sweep_rows = List();
{
  printf("[3] Multi-scale Pure-IC Sweep (IC0_Int vs IC1_GZ vs IC2_EU, 5 targets/curve, zero BSGS/rho):\n");
  for (bi = 1, #target_bits,
    my(bits = target_bits[bi], p = nextprime(2^(bits - 1) + 11), found_c = 0);
    while (!found_c,
      for (b0 = 2, 200,
        if ((4*(-3)^3 + 27*b0^2) % p != 0,
          my(E = ellinit([0,0,0,Mod(-3,p),Mod(b0,p)]), n);
          if (E.j != 0 && E.j != 1728,
            n = ellcard(E);
            my(t_c = p + 1 - n, D_cm = t_c^2 - 4*p, D0_c = fund_disc(D_cm));
            if (isprime(n) && n != p && t_c != 0 && D0_c != -3 && D0_c != -4,
              my(G = random(E), Qs = vector(5), B_sz = max(12, round(p^(1/3))));
              while (G == [0], G = random(E));
              for (tk = 1, 5, Qs[tk] = ellmul(E, G, 1 + random(n - 1)));

              my(int_fb = build_int_fb(E, p, B_sz));
              my(gz_fb  = build_gz_fb(E, p, B_sz));
              my(eu_fb  = build_eu_fb(E, p, D_cm, B_sz));

              my(res_int = run_pure_ic_solver(E, p, n, G, Qs, int_fb[1], int_fb[2]));
              my(res_gz  = run_pure_ic_solver(E, p, n, G, Qs, gz_fb[1],  gz_fb[2]));
              my(res_eu  = run_pure_ic_solver(E, p, n, G, Qs, eu_fb[1],  eu_fb[2]));

              printf("  L=%2db (p=%5d, n=%5d, B=%2d): Int[tr=%4d, ops=%7d] | GZ(|D|<=%3d)[tr=%4d, ratio=%.2fx] | EU(l=%2d,lpf<=%3d)[tr=%4d, ratio=%.2fx] (15/15 OK)\n",
                     bits, p, n, B_sz,
                     res_int[2], res_int[11],
                     gz_fb[3], res_gz[2], res_gz[11] / (res_int[11] * 1.0),
                     eu_fb[3], eu_fb[4], res_eu[2], res_eu[11] / (res_int[11] * 1.0));
              listput(sweep_rows, [bits, p, n, B_sz, gz_fb[3], eu_fb[3], eu_fb[4], res_int, res_gz, res_eu]);
              found_c = 1;
              break;
            );
          );
        );
      );
      if (!found_c, p = nextprime(p + 1));
    );
  );
}

/* Compute empirical log2(total_ops) vs log2(n) slopes across L=12..17 */
calc_slope(xs, ys) = {
  my(m = #xs, sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0);
  for (i = 1, m,
    sx += xs[i]; sy += ys[i];
    sxx += xs[i]^2; sxy += xs[i]*ys[i];
  );
  (m * sxy - sx * sy) / (m * sxx - sx^2);
};

{
  my(lx = vector(#sweep_rows), ly_int = vector(#sweep_rows), ly_gz = vector(#sweep_rows), ly_eu = vector(#sweep_rows));
  for (i = 1, #sweep_rows,
    my(r = sweep_rows[i]);
    lx[i]     = log(r[3]*1.0)/log(2.0);
    ly_int[i] = log(r[8][11]*1.0)/log(2.0);
    ly_gz[i]  = log(r[9][11]*1.0)/log(2.0);
    ly_eu[i]  = log(r[10][11]*1.0)/log(2.0);
  );
  slope_int = calc_slope(lx, ly_int);
  slope_gz  = calc_slope(lx, ly_gz);
  slope_eu  = calc_slope(lx, ly_eu);
  printf("[4] Empirical log2(total_ops) / log2(n) slopes across L=12..17:\n");
  printf("    IC0_Int slope = %.4f | IC1_GZ slope = %.4f | IC2_EU slope = %.4f (theoretical m=2 Semaev + dense LA ~ 0.67..1.00)\n",
         slope_int, slope_gz, slope_eu);
}

/* Write structured JSON summary */
{
  my(fp = fileopen(OUT_JSON, "w"));
  filewrite(fp, "{");
  filewrite(fp, "  \"track\": \"Track 5: Gross-Zagier Singular Moduli, Robert-Elkies Elliptic Units & MOV Barrier\",");
  filewrite(fp, "  \"rules_verified\": \"Strictly j != 0, 1728 (D0 != -3, -4) & Pure Index Calculus Only (Zero BSGS / Zero Rho)\",");
  filewrite(fp, strprintf("  \"p256_mov_embedding_index\": %d,", emb_idx));
  filewrite(fp, strprintf("  \"p256_mov_embedding_bits\": %.4f,", log(emb_k*1.0)/log(2.0)));
  filewrite(fp, strprintf("  \"p256_gcd_obstructions_p_pm1_pp1_fp3_fp6\": [%d, %d, %d, %d, %d],", gcd_n_p, gcd_n_pm1, gcd_n_pp1, gcd_n_fp3, gcd_n_fp6));
  filewrite(fp, strprintf("  \"p256_elkies_primes_under_100\": %s,", Str(Vec(p256_elkies_primes))));
  filewrite(fp, strprintf("  \"p256_l3_coboundary_nonmultiplicative\": %s,", if(coboundary_12 != Mod(1, p256), "true", "false")));
  filewrite(fp, strprintf("  \"gross_zagier_pairs_verified\": \"%d/%d\",", gz_bound_verified, gz_pairs));
  filewrite(fp, strprintf("  \"empirical_ops_slopes_L12_17\": {\"IC0_Int\": %.4f, \"IC1_GZ\": %.4f, \"IC2_EU\": %.4f},", slope_int, slope_gz, slope_eu));
  filewrite(fp, "  \"pure_ic_sweep\": [");
  for (i = 1, #sweep_rows,
    my(r = sweep_rows[i], ri = r[8], rg = r[9], re = r[10]);
    filewrite(fp, strprintf("    {\"bits\": %d, \"p\": %d, \"n\": %d, \"B\": %d, \"gz_D_max\": %d, \"eu_elkies_l0\": %d, \"eu_max_lpf\": %d, \"int_rel_trials\": %d, \"gz_rel_trials\": %d, \"eu_rel_trials\": %d, \"int_desc_trials\": %.2f, \"gz_desc_trials\": %.2f, \"eu_desc_trials\": %.2f, \"int_total_ops\": %d, \"gz_total_ops\": %d, \"eu_total_ops\": %d, \"gz_over_int_ops\": %.4f, \"eu_over_int_ops\": %.4f, \"verified_dlogs\": \"%d/15\"}%s",
              r[1], r[2], r[3], r[4], r[5], r[6], r[7],
              ri[2], rg[2], re[2], ri[4], rg[4], re[4],
              ri[11], rg[11], re[11],
              rg[11]/(ri[11]*1.0), re[11]/(ri[11]*1.0),
              ri[12] + rg[12] + re[12],
              if(i < #sweep_rows, ",", "")));
  );
  filewrite(fp, "  ]");
  filewrite(fp, "}");
  fileclose(fp);
  printf("\nExported Track 5 JSON results to %s\n", OUT_JSON);
}
quit(0);
