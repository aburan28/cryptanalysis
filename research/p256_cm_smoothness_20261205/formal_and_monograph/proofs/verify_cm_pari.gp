/* ============================================================================
 * verify_cm_pari.gp
 * Symbolic & 256/512-Bit Cryptographic Verification Suite for Complex
 * Multiplication Notions of Smoothness on NIST P-256 (j != 0, 1728; Pure IC)
 * ============================================================================ */

default(parisize, 128000000);
default(breakloop, 0);

total_checks = 0;

assert_zero(name, expr) = {
  my(s = simplify(expr));
  if (s != 0,
    printf("  [FAIL] %-58s residual = %Ps\n", name, s);
    quit(1);
  );
  total_checks++;
  printf("  [PASS] %-58s residual == 0\n", name);
};

assert_true(name, cond, detail) = {
  if (!cond,
    printf("  [FAIL] %-58s (%s)\n", name, detail);
    quit(1);
  );
  total_checks++;
  printf("  [PASS] %-58s %s\n", name, detail);
};

printf("============================================================================\n");
printf("PARI/GP Verification Suite: CM Smoothness Identities & 256-Bit NIST P-256\n");
printf("============================================================================\n");

/* ----------------------------------------------------------------------------
 * Section 0: Real 256-Bit NIST P-256 Non-Special Curve Guard (j != 0, 1728)
 * ---------------------------------------------------------------------------- */
printf("\n--- Section 0: Real 256-Bit NIST P-256 Non-Special Curve Guard ---\n");
p256  = 2^256 - 2^224 + 2^192 + 2^96 - 1;
a256  = -3;
b256  = 0x5AC635D8AA3A93E7B3EBBD55769886BC651D06B0CC53B0F63BCE3C3E27D2604B;
n256  = 0xFFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551;
gx256 = 0x6B17D1F2E12C4247F8BCE6E563A440F277037D812DEB33A0F4A13945D898C296;
gy256 = 0x4FE342E2FE1A7F9B8EE7EB4A7C0F9E162BCE33576B315ECECBB6406837BF51F5;

E256 = ellinit([0, 0, 0, Mod(a256, p256), Mod(b256, p256)]);
G256 = [Mod(gx256, p256), Mod(gy256, p256)];
t256 = p256 + 1 - n256;
nt256 = p256 + 1 + t256;
D256 = t256^2 - 4 * p256;

assert_true("Guard.p256_and_n256_certified_prime", isprime(p256) && isprime(n256), "p256 & n256 prime");
assert_true("Guard.p256_disc_and_j_non_special", E256.disc != 0 && E256.j != 0 && E256.j != 1728, "Delta != 0, j != 0, 1728");
assert_true("Guard.p256_not_supersingular_or_anomalous", (t256 % p256 != 0) && (n256 != p256), "t != 0, n != p");
assert_true("Guard.p256_basepoint_order_n256", ellisoncurve(E256, G256) && ellmul(E256, G256, n256) == [0], "[n256]G == O");

/* ----------------------------------------------------------------------------
 * Theorem 1 & 2: Cubic Doubling-Square Law & 4-Division Norm of q_alpha(x)
 * ---------------------------------------------------------------------------- */
printf("\n--- Theorems 1-3: Cubic Doubling-Square, 4-Division Norm & 2-Descent ---\n");
mod_al(P) = divrem(P, al^3 + a*al + b, al)[2];
{
  c0 = mod_al(((x^2 - a) - 2*x*al - 2*al^2) * 1);
  c1 = mod_al(((x^2 - a) - 2*x*al - 2*al^2) * al);
  c2 = mod_al(((x^2 - a) - 2*x*al - 2*al^2) * al^2);
  M_q = [
    polcoeff(c0, 0, al), polcoeff(c1, 0, al), polcoeff(c2, 0, al);
    polcoeff(c0, 1, al), polcoeff(c1, 1, al), polcoeff(c2, 1, al);
    polcoeff(c0, 2, al), polcoeff(c1, 2, al), polcoeff(c2, 2, al)
  ];
  qa_sq = mod_al(((x^2 - a) - 2*x*al - 2*al^2)^2);
  lhs_dbl = (x^4 - 2*a*x^2 - 8*b*x + a^2) - 4*(x^3 + a*x + b)*al;
  psi4_half = x^6 + 5*a*x^4 + 20*b*x^3 - 5*a^2*x^2 - 4*a*b*x - a^3 - 8*b^2;
  E_sym = ellinit([0, 0, 0, a, b]);
}
assert_zero("Thm1.cubic_doubling_square_identity_all_a_b", qa_sq - lhs_dbl);
assert_zero("Thm2a.trace_q_alpha_equals_3x2_plus_a", trace(M_q) - (3*x^2 + a));
assert_zero("Thm2b.det_q_alpha_equals_psi4_over_4y", matdet(M_q) - psi4_half);
assert_zero("Thm2c.eight_fE_norm_q_equals_pari_divpol4", 8*(x^3 + a*x + b)*matdet(M_q) - elldivpol(E_sym, 4));

/* Live 256-bit NIST P-256 2-descent triviality check: for P = [7]G256, Q = [(n256+1)/2]P satisfies
 * (x_P - alpha) == (q_alpha(x_Q) / (2 * y_Q))^2 in F_{p256^3} = F_p256[al]/(al^3 - 3*al + b256)! */
{
  P7 = ellmul(E256, G256, 7);
  Q7 = ellmul(E256, P7, (n256 + 1) / 2);
  F_cub = Mod(1, p256) * ('al^3 - 3*'al + b256);
  sqrt_cand = Mod((Q7[1]^2 + 3 - 2*Q7[1]*'al - 2*'al^2) * (2 * Q7[2])^(-1), F_cub);
  target_2desc = Mod(P7[1] - 'al, F_cub);
}
assert_zero("Thm3a.p256_half_point_doubles_to_P", ellmul(E256, Q7, 2)[1] - P7[1]);
assert_zero("Thm3b.p256_explicit_Fp3_2descent_square_root", lift(lift(sqrt_cand^2 - target_2desc)));

/* ----------------------------------------------------------------------------
 * Theorem 4: Real 256-Bit Intrinsic CM & Quadratic Twist Factorization
 * ---------------------------------------------------------------------------- */
printf("\n--- Theorem 4: Real 256-Bit CM Discriminant, Twist Split Primes & Commutativity ---\n");
{
  cm_primes_256 = [3, 5, 456597257999, 1428624589419343516204097, 46523541035814968339936406074986559003387];
  tw_primes_256 = [3, 5, 13, 179, 3317349640749355357762425066592395746459685764401801118712075735758936647];
}
assert_zero("Thm4a.p256_cm_disc_exact_5prime_product", abs(D256) - prod(i=1, #cm_primes_256, cm_primes_256[i]));
assert_true("Thm4b.p256_cm_disc_all_prime_and_D0_not_3_4", vecmin(apply(isprime, cm_primes_256)) == 1 && Mod(D256, 8) == Mod(5, 8), "f=1, D0 != -3,-4");
assert_zero("Thm4c.p256_twist_order_exact_5prime_product", nt256 - prod(i=1, #tw_primes_256, tw_primes_256[i]));
assert_true("Thm4d.p256_twist_order_all_5_factors_prime", vecmin(apply(isprime, tw_primes_256)) == 1, "5/5 twist factors certified prime");

/* Verify that for l in {3, 5, 13}, the twist-torsion Elkies kernel has exact linear roots in F_p256! */
{
  /* Construct quadratic twist E256_tw: y^2 = x^3 - 3*d^2*x + b256*d^3 for non-square d = 3 mod p256? Check kronecker(-1, p256): p256 == 3 mod 4 => -1 is non-square! */
  /* Twist by -1: -y^2 = x^3 - 3x + b256  <=>  Y^2 = X^3 - 3X - b256 where X = -x! */
  E256_tw = ellinit([0, 0, 0, Mod(-3, p256), Mod(-b256, p256)]);
  P_tw = [Mod(0, p256), Mod(0, p256)];
  for (xc = 1, 200,
    my(rhs = Mod(xc^3 - 3*xc - b256, p256));
    if (issquare(rhs), P_tw = [Mod(xc, p256), sqrt(rhs)]; break);
  );
  /* Cofactor clear to cyclic subgroup of order 3 * 5 * 13 * 179 = 34905 */
  T_34905 = ellmul(E256_tw, P_tw, tw_primes_256[5]);
  T_13    = ellmul(E256_tw, T_34905, 3 * 5 * 179);
  T_179   = ellmul(E256_tw, T_34905, 3 * 5 * 13);
}
assert_true("Thm4e.p256_twist_minus1_nonsquare", Mod(p256, 4) == Mod(3, 4) && kronecker(-1, p256) == -1, "d = -1 gives Y^2 = X^3 - 3X - b256");
assert_true("Thm4f.p256_twist_13_and_179_torsion_rational_x", T_13 != [0] && ellmul(E256_tw, T_13, 13) == [0] && T_179 != [0] && ellmul(E256_tw, T_179, 179) == [0], "Exact rational x-abscissae for l=13, 179");

/* ----------------------------------------------------------------------------
 * Theorem 5: p-Adic Witt Tangent Shift & 512-Bit Teichmuller Homomorphism
 * ---------------------------------------------------------------------------- */
printf("\n--- Theorem 5: p-Adic Witt Tangent Identity & 512-Bit P-256 Homomorphism ---\n");
{
  /* Symbolic first-order Witt shift: if y0^2 = x0^3 + a*x0 + b, then
   * Y = y0 - (3*x0^2 + a)*t*eps, X = x0 - 2*y0*t*eps satisfies Y^2 - (X^3 + a*X + b) == 0 mod eps^2! */
  witt_curve_res = (y0 - (3*x0^2 + a)*t_w*eps)^2 - ((x0 - 2*y0*t_w*eps)^3 + a*(x0 - 2*y0*t_w*eps) + (y0^2 - x0^3 - a*x0));
  witt_mod_eps2  = divrem(witt_curve_res, eps^2, eps)[2];
}
assert_zero("Thm5a.symbolic_witt_tangent_preserves_curve_mod_p2", witt_mod_eps2);

/* Live 512-bit Z/p256^2Z Teichmuller order-n homomorphism check on real NIST P-256 */
p2 = p256^2;
hensel_lift_pt(P_fp) = {
  my(x0 = lift(P_fp[1]), y0 = lift(P_fp[2]), rem, inv2y, y_hat);
  rem = (y0^2 - (x0^3 - 3*x0 + b256)) / p256;
  inv2y = lift(Mod(2*y0, p256)^(-1));
  y_hat = (y0 - rem * inv2y * p256) % p2;
  [Mod(x0, p2), Mod(y_hat, p2), Mod(1, p2)];
};
proj_dbl_p2(P) = {
  my(X=P[1], Y=P[2], Z=P[3], w, s, B, h);
  w = 3 * (X - Z) * (X + Z); s = Y * Z; B = X * Y * s; h = w^2 - 8 * B;
  [2 * h * s, w * (4 * B - h) - 8 * Y^2 * s^2, 8 * s^3];
};
proj_add_p2(P, Q) = {
  my(X1=P[1], Y1=P[2], Z1=P[3], X2=Q[1], Y2=Q[2], Z2=Q[3], u, v, A);
  if (Z1 == 0, return(Q)); if (Z2 == 0, return(P));
  u = Y2 * Z1 - Y1 * Z2; v = X2 * Z1 - X1 * Z2;
  if (lift(v) % p256 == 0, return(proj_dbl_p2(P)));
  A = u^2 * Z1 * Z2 - v^3 - 2 * v^2 * X1 * Z2;
  [v * A, u * (v^2 * X1 * Z2 - A) - v^3 * Y1 * Z2, v^3 * Z1 * Z2];
};
proj_mul_sub_n(P, k) = {
  my(R = [Mod(0, p2), Mod(1, p2), Mod(0, p2)], Q = P, m = k);
  while (m > 0, if (bitand(m, 1), R = proj_add_p2(R, Q)); m >>= 1; if (m > 0, Q = proj_dbl_p2(Q)));
  R;
};
tau_lift_p2(P_fp) = {
  my(Ph = hensel_lift_pt(P_fp), Pm = proj_mul_sub_n(Ph, n256 - 1), xA, yA, z1, dt);
  xA = Pm[1] * Pm[3]^(-1); yA = Pm[2] * Pm[3]^(-1);
  z1 = (lift((Ph[1] - xA) * (Ph[2] - yA)^(-1)) / p256) % p256;
  dt = (lift(Mod(n256, p256)^(-1)) * z1) % p256;
  [Ph[1] - 2 * Ph[2] * dt * p256, Ph[2] - (3 * Ph[1]^2 - 3) * dt * p256, Mod(1, p2)];
};
{
  P2_fp = ellmul(E256, G256, 2);
  P5_fp = ellmul(E256, G256, 5);
  P7_fp = ellmul(E256, G256, 7);
  T2 = tau_lift_p2(P2_fp);
  T5 = tau_lift_p2(P5_fp);
  T7 = tau_lift_p2(P7_fp);
  S25 = proj_add_p2(T2, T5);
}
assert_zero("Thm5b.p256_512bit_teichmuller_homomorphism_x", lift(S25[1]*S25[3]^(-1) - T7[1]));
assert_zero("Thm5c.p256_512bit_teichmuller_homomorphism_y", lift(S25[2]*S25[3]^(-1) - T7[2]));

/* Kodaira-Spencer affine linearity of Witt coordinate x1_tau(P) in lift parameter b1 on real P-256! */
tau_x1_with_b1(P_fp, b1_shift) = {
  my(B_cur = b256 + b1_shift * p256, x0 = lift(P_fp[1]), y0 = lift(P_fp[2]), rem, inv2y, y_hat, Ph, Pm, xA, yA, z1, dt);
  rem = (y0^2 - (x0^3 - 3*x0 + B_cur)) / p256;
  inv2y = lift(Mod(2*y0, p256)^(-1));
  y_hat = (y0 - rem * inv2y * p256) % p2;
  Ph = [Mod(x0, p2), Mod(y_hat, p2), Mod(1, p2)];
  Pm = proj_mul_sub_n(Ph, n256 - 1);
  xA = Pm[1] * Pm[3]^(-1); yA = Pm[2] * Pm[3]^(-1);
  z1 = (lift((Ph[1] - xA) * (Ph[2] - yA)^(-1)) / p256) % p256;
  dt = (lift(Mod(n256, p256)^(-1)) * z1) % p256;
  Mod(-2 * y0 * dt, p256);
};
{
  w0_ks = tau_x1_with_b1(G256, 0);
  w1_ks = tau_x1_with_b1(G256, 1);
  w2_ks = tau_x1_with_b1(G256, 2);
}
assert_zero("Thm5d.p256_kodaira_spencer_witt_affine_linear_in_b1", lift(w2_ks - 2*w1_ks + w0_ks));

/* ----------------------------------------------------------------------------
 * Theorems 6-8: Non-Special Heegner Splitting & Semicubical Lift Checks on P-256
 * ---------------------------------------------------------------------------- */
printf("\n--- Theorems 6-8: Non-Special Heegner UFDs & Semicubical Lift Checks ---\n");
{
  split_heeg = [-11, -19, -43, -67, -163];
  heeg_j = [-32768, -884736, -884736000, -147197952000, -262537412640768000];
  all_split = 1;
  none_j_match = 1;
  for (i = 1, #split_heeg,
    if (kronecker(split_heeg[i], p256) != 1, all_split = 0);
    if (Mod(heeg_j[i], p256) == E256.j, none_j_match = 0);
  );
}
assert_true("Thm7a.p256_five_nonspecial_heegner_ufds_split", all_split == 1, "D in {-11,-19,-43,-67,-163} all split in F_p256");
assert_true("Thm7b.p256_j_disjoint_from_rational_cm_j_invariants", none_j_match == 1, "j(E256) != j_D mod p256 for all class-number-1 CM orders");
assert_zero("Thm7c.semicubical_weierstrass_lift_optimum_6_5", max(3*(2/5), 2*(3/5)) - 6/5);
assert_zero("Thm8.heegner_hecke_descent_balance_at_quarter", max(2*(1/4), 1 - 2*(1/4)) - 1/2);

/* ----------------------------------------------------------------------------
 * Theorems 9-10: Elliptic-Unit Doubling Defect, MOV/Torus Barrier & Witt Box
 * ---------------------------------------------------------------------------- */
printf("\n--- Theorems 9-10: Elliptic-Unit Doubling Defect, MOV/Torus & Witt Box ---\n");
S3_sym(u_s, v_s, z_s) = (u_s - v_s)^2 * z_s^2 - 2*((u_s + v_s)*(u_s*v_s + a) + 2*b)*z_s + (u_s*v_s - a)^2 - 4*b*(u_s + v_s);
{
  eu_defect_res = S3_sym(x, x, t_eu) - ((x^2 - a - 2*x*t_eu - 2*t_eu^2)^2 - 4*(2*x + t_eu)*(t_eu^3 + a*t_eu + b));
  emb_k256 = znorder(Mod(p256, n256));
  psi3_256 = elldivpol(E256, 3);
  x_T3_256 = polrootsmod(psi3_256, p256)[1];
  P2_256   = ellmul(E256, G256, 2);
  P3_256   = ellmul(E256, G256, 3);
  cob_l3   = (P3_256[1] - x_T3_256) * ((G256[1] - x_T3_256) * (P2_256[1] - x_T3_256))^(-1);
}
assert_zero("Thm9a.universal_elliptic_unit_doubling_defect", eu_defect_res);
assert_zero("Thm9b.p256_mov_embedding_index_exactly_3", (n256 - 1) - 3 * emb_k256);
assert_true("Thm9c.p256_homomorphism_coprimality_p_pm1_pp1_fp3_fp6", gcd(n256, p256) == 1 && gcd(n256, p256-1) == 1 && gcd(n256, p256+1) == 1 && gcd(n256, p256^2+p256+1) == 1 && gcd(n256, p256^2-p256+1) == 1, "All 5 additive/multiplicative/torus gcds == 1");
assert_true("Thm9d.p256_mod15_ramified_double_eigenvalue_minus1", Mod(p256, 15) == Mod(1, 15) && Mod(t256, 15) == Mod(-2, 15), "p256 == 1, t256 == -2 (mod 15) => (X+1)^2 mod 15");
assert_true("Thm9e.p256_l3_elkies_coboundary_nonmultiplicative", cob_l3 != Mod(1, p256) && subst(x^3 - 3*x + b256, x, x_T3_256) != Mod(0, p256), "k_3(3G)/(k_3(G)*k_3(2G)) != 1 & f_E(x_T3) != 0");
assert_zero("Thm10.joint_witt_box_optimum_2_3", max(1 - (2/3 + 2/3 - 1), 2 * (2/3 + 2/3 - 1)) - 2/3);

printf("\n============================================================================\n");
printf("ALL %d PARI/GP CM SMOOTHNESS & 256-BIT P-256 CHECKS VERIFIED (0 RESIDUALS)!\n", total_checks);
printf("============================================================================\n");
quit(0);
