
default(parisizemax, 1G);
get_nist() = {
  [
    ["P-192", 2^192 - 2^64 - 1, 0x64210519e59c80e70fa7e9ab72243049feb8deecc146b9b1, 0xffffffffffffffffffffffff99def836146bc9b1b4d22831],
    ["P-224", 2^224 - 2^96 + 1, 0xb4050a850c04b3abf54132565044b0b7d7bfd8ba270b39432355ffb4, 0xffffffffffffffffffffffffffff16a2e0b8f03e13dd29455c5c2a3d],
    ["P-256", 2^256 - 2^224 + 2^192 + 2^96 - 1, 0x5ac635d8aa3a93e7b3ebbd55769886bc651d06b0cc53b0f63bce3c3e27d2604b, 0xffffffff00000000ffffffffffffffffbce6faada7179e84f3b9cac2fc632551],
    ["P-384", 2^384 - 2^128 - 2^96 + 2^32 - 1, 0xb3312fa7e23ee7e4988e056be3f82d19181d9c6efe8141120314088f5013875ac656398d8a2ed19d2a85c8edd3ec2aef, 0xffffffffffffffffffffffffffffffffffffffffffffffffc7634d81f4372ddf581a0db248b0a77aecec196accc52973],
    ["P-521", 2^521 - 1, 0x051953eb9618e1c9a1f929a21a0b68540eea2da725b99b315f3b8b489918ef109e156193951ec7e937b1652c0bd3bb1bf073573df883d2c34f1ef451fd46b503f00, 0x01fffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffa51868783bf2f966b7fcc0148f709a5d03bb5c9b8899c47aebb6fb71e91386409]
  ];
}
deg_part(f, p) = { my(fac = factormod(f, p)); vecsort(vector(matsize(fac)[1], i, poldegree(fac[i,1]))); }
frob_order_mod_l(p, tp, l) = {
  my(M = Mod([0, -p; 1, tp], l), I = Mod([1, 0; 0, 1], l), P = M, k = 1);
  while(P != I && k <= l^2, P = P * M; k++);
  k;
}
run_lead17() = {
  my(nist = get_nist(), phi17 = polmodular(17, 0, 'X, 'Y), phi19 = polmodular(19, 0, 'X, 'Y));
  my(ls = [17, 19, 23, 29, 31]);
  print("LEAD17_BEGIN");
  for(i = 1, 5,
    my(name = nist[i][1], p = nist[i][2], b = nist[i][3], n = nist[i][4], tp = p + 1 - n);
    my(E = ellinit([0,0,0,Mod(-3,p),Mod(b,p)]));
    my(ords = vector(#ls, k, frob_order_mod_l(p, tp, ls[k])));
    print("GL2_HI|", name, "|frob_ords=", ords, "|phi17=", deg_part(subst(phi17, 'Y, E.j), p), "|phi19=", deg_part(subst(phi19, 'Y, E.j), p));
  );
  print("LEAD17_END");
}
run_lead17();
quit
