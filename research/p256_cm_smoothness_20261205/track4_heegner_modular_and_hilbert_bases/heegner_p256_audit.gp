/* ============================================================================
 * heegner_p256_audit.gp
 * Track 4 Part 1: Honda-Tate / Eichler-Shimura Modular Parametrization Barrier
 * on Real 256-Bit NIST P-256 & Precomputed Non-Special Heegner Header Generator
 * Rules: Strictly j != 0, 1728 (D0 != -3, -4) & Pure Index Calculus Only!
 * ============================================================================ */

default(parisize, 256000000);
default(breakloop, 0);

OUT_JSON = "track4_heegner_modular_and_hilbert_bases/heegner_p256_audit.json";
HEEG_H   = "track4_heegner_modular_and_hilbert_bases/heegner_classpolys.h";

p256 = 2^256 - 2^224 + 2^192 + 2^96 - 1;
a256 = -3;
b256 = 0x5AC635D8AA3A93E7B3EBBD55769886BC651D06B0CC53B0F63BCE3C3E27D2604B;
n256 = 0xFFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551;
E256 = ellinit([0, 0, 0, Mod(a256, p256), Mod(b256, p256)]);
t256 = p256 + 1 - n256;

fund_disc(D) = {
  my(c = core(D, 1)[1]);
  if ((c % 4 + 4) % 4 == 1, c, 4 * c);
};

{
  if (E256.disc == 0 || E256.j == 0 || E256.j == 1728 || fund_disc(t256^2 - 4*p256) == -3 || fund_disc(t256^2 - 4*p256) == -4,
    error("Forbidden curve!"));
  printf("============================================================================\n");
  printf("Track 4 Part 1: Modular Curve X_0(N) & Heegner Barrier Audit on NIST P-256\n");
  printf("============================================================================\n");
}

/* 1. Test non-special genus-1 modular / low-conductor elliptic curves over Q
 *    (excluding j = 0, 1728 curves such as X_0(27), X_0(32), X_0(36)) reduced mod p256! */
{
  mod_curves = [
    ["X0(11)", [0, -1, 1, -10, -20]],
    ["X0(14)", [1, 0, 1, 4, -6]],
    ["X0(15)", [1, 1, 1, -10, -10]],
    ["X0(17)", [1, -1, 1, -1, -14]],
    ["X0(19)", [0, 1, 1, -9, -15]],
    ["X0(20)", [0, 1, 0, 4, 4]],
    ["X0(21)", [1, 0, 0, -4, -1]],
    ["X0(24)", [0, -1, 0, -4, 4]],
    ["37a1",   [0, 0, 1, -1, 0]],
    ["43a1",   [0, 1, 1, 0, 0]],
    ["X0(49)", [1, -1, 0, -2, -1]]
  ];
}

j_matches = 0;
isogeny_trace_matches = 0;
audited_mod_curves = List();
{
  for (i = 1, #mod_curves,
    my(nm = mod_curves[i][1], ainv = mod_curves[i][2], EQ = ellinit(ainv), Ep);
    if (EQ.j == 0 || EQ.j == 1728, next); /* Strictly exclude j=0, 1728 */
    Ep = ellinit(ainv * Mod(1, p256));
    if (Ep.disc == 0 || Ep.j == 0 || Ep.j == 1728, next);
    my(jm = (Ep.j == E256.j));
    /* Note: by Tate's isogeny theorem, Ep and E256 are F_p256-isogenous iff ellap(Ep) == +/- t256 (up to quadratic twist)!
     * Test whether [n256]P == O or [p256 + 1 + t256]P == O on a deterministic point of Ep! */
    my(P_test = [0], ord_match = 0);
    for (xc = 1, 200,
      my(pts = ellordinate(Ep, Mod(xc, p256)));
      if (#pts > 0, P_test = [Mod(xc, p256), pts[1]]; break);
    );
    if (ellmul(Ep, P_test, n256) == [0] || ellmul(Ep, P_test, p256 + 1 + t256) == [0],
      ord_match = 1; isogeny_trace_matches++;
    );
    if (jm, j_matches++);
    listput(audited_mod_curves, [nm, lift(Ep.j) >> 192, jm, ord_match]);
  );
  printf("[1] Audited %d non-special low-level modular curves mod p256: j-matches=%d, F_p256-isogeny matches=%d\n",
         #audited_mod_curves, j_matches, isogeny_trace_matches);
  if (j_matches != 0 || isogeny_trace_matches != 0, error("Unexpected modular match on P-256!"));
}

/* 2. Precompute exact integer Hilbert class polynomials H_D(X) for ALL non-special
 *    imaginary quadratic discriminants |D| <= 400 where D splits in Q(sqrt(-11))? Wait:
 *    Heegner condition on X_0(11) is: D == square (mod 4*11 = 44), i.e. kronecker(D, 11) != -1
 *    (specifically kronecker(D, 11) == 1 for unramified Heegner discriminants on X_0(11)!)
 *    AND D0(D) not in {-3, -4}!
 *    Let's export all non-special discriminants D in [-600, -7] with kronecker(D, 11) == 1
 *    and D0(D) != -3, -4 to heegner_classpolys.h so heegner_hecke_ic_bench.c can construct
 *    exact Heegner CM factor bases B_Heeg of arbitrary size up to ~100 on X_0(11)! */

heeg_list = List();
total_class_deg = 0;
{
  my(fh = fileopen(HEEG_H, "w"));
  filewrite(fh, "/* Auto-generated exact Hilbert class polynomials H_D(X) for non-special X_0(11) Heegner discriminants */");
  filewrite(fh, "#ifndef HEEGNER_CLASSPOLYS_H");
  filewrite(fh, "#define HEEGNER_CLASSPOLYS_H");
  filewrite(fh, "");
  filewrite(fh, "typedef struct { int D; int deg; const char *coeffs[24]; } HeegnerPolySpec;");
  filewrite(fh, "static const HeegnerPolySpec HEEG_X011_POLYS[] = {");

  my(cnt_D = 0);
  forstep (D = -7, -680, -1,
    my(r4 = (D % 4 + 4) % 4);
    if (r4 != 0 && r4 != 1, next);
    my(D0 = fund_disc(D));
    if (D0 == -3 || D0 == -4, next);
    if (kronecker(D, 11) != 1, next);
    my(H = polclass(D), dg = poldegree(H));
    if (dg > 20, next);
    cnt_D++;
    total_class_deg += dg;
    listput(heeg_list, [D, D0, dg]);
    filewrite1(fh, strprintf("  {%d, %d, {", D, dg));
    for (k = 0, dg,
      if (k > 0, filewrite1(fh, ", "));
      filewrite1(fh, strprintf("\"%Ps\"", polcoeff(H, k)));
    );
    filewrite(fh, "}},");
  );
  filewrite(fh, "  {0, 0, {0}}");
  filewrite(fh, "};");
  filewrite(fh, "#endif");
  fileclose(fh);
  printf("[2] Exported %d non-special X_0(11) Heegner class polynomials (cumulative h(D) = %d) to %s\n",
         #heeg_list, total_class_deg, HEEG_H);
}

/* 3. Export structured JSON audit */
{
  my(fp = fileopen(OUT_JSON, "w"));
  filewrite(fp, "{");
  filewrite(fp, "  \"track\": \"Track 4 Part 1: NIST P-256 Modular Level Obstruction & Non-Special Heegner Class-Poly Export\",");
  filewrite(fp, strprintf("  \"low_conductor_modular_curves_tested\": %d,", #audited_mod_curves));
  filewrite(fp, strprintf("  \"p256_j_matches\": %d,", j_matches));
  filewrite(fp, strprintf("  \"p256_fp_isogeny_matches\": %d,", isogeny_trace_matches));
  filewrite(fp, "  \"semicubical_conductor_lower_bound_p256\": \"N(E_lift) = Omega(p256^(6/5)) >= 2^307.2 (Theorem 7a)\",");
  filewrite(fp, strprintf("  \"exported_x011_nonspecial_heegner_discriminants\": %d,", #heeg_list));
  filewrite(fp, strprintf("  \"cumulative_heegner_class_number\": %d", total_class_deg));
  filewrite(fp, "}");
  fileclose(fp);
  printf("Exported Track 4 P-256 audit JSON to %s\n", OUT_JSON);
}
quit(0);
