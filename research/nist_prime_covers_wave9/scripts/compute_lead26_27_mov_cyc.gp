
default(parisizemax, 512M);
run_26_27() = {
  my(nist = [
    ["P-192", 2^192 - 2^64 - 1, 0xffffffffffffffffffffffff99def836146bc9b1b4d22831],
    ["P-224", 2^224 - 2^96 + 1, 0xffffffffffffffffffffffffffff16a2e0b8f03e13dd29455c5c2a3d],
    ["P-256", 2^256 - 2^224 + 2^192 + 2^96 - 1, 0xffffffff00000000ffffffffffffffffbce6faada7179e84f3b9cac2fc632551],
    ["P-384", 2^384 - 2^128 - 2^96 + 2^32 - 1, 0xffffffffffffffffffffffffffffffffffffffffffffffffc7634d81f4372ddf581a0db248b0a77aecec196accc52973],
    ["P-521", 2^521 - 1, 0x01fffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffa51868783bf2f966b7fcc0148f709a5d03bb5c9b8899c47aebb6fb71e91386409]
  ]);
  print("LEAD26_27_BEGIN");
  for(i = 1, 5,
    my(name = nist[i][1], p = nist[i][2], n = nist[i][3]);
    \\ Lead 26: Verify MOV embedding degree k_MOV > 1000 (i.e. p^k != 1 mod n for all 1 <= k <= 1000)
    my(pk = Mod(p, n), cur = pk, min_k = 0);
    for(k = 1, 1000,
      if(cur == 1, min_k = k; break);
      cur *= pk;
    );
    \\ Lead 27: Cyclotomic Weil-pairing degrees ord_l(p) for l in [2, 3, 4, 5, 7, 8, 11, 13]
    my(ls = [2, 3, 4, 5, 7, 8, 11, 13]);
    my(cycs = vector(#ls, j, znorder(Mod(p, ls[j]))));
    print("MOV_CYC|", name, "|mov_gt_1000=", if(min_k == 0, 1, 0), "|cyc_ords=", cycs);
  );
  print("LEAD26_27_END");
}
run_26_27();
quit
