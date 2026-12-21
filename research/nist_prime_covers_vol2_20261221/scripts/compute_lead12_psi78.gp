
default(parisizemax, 1G);
get_nist() = {
  [
    ["P-192", 2^192 - 2^64 - 1, 0x64210519e59c80e70fa7e9ab72243049feb8deecc146b9b1],
    ["P-224", 2^224 - 2^96 + 1, 0xb4050a850c04b3abf54132565044b0b7d7bfd8ba270b39432355ffb4],
    ["P-256", 2^256 - 2^224 + 2^192 + 2^96 - 1, 0x5ac635d8aa3a93e7b3ebbd55769886bc651d06b0cc53b0f63bce3c3e27d2604b],
    ["P-384", 2^384 - 2^128 - 2^96 + 2^32 - 1, 0xb3312fa7e23ee7e4988e056be3f82d19181d9c6efe8141120314088f5013875ac656398d8a2ed19d2a85c8edd3ec2aef],
    ["P-521", 2^521 - 1, 0x051953eb9618e1c9a1f929a21a0b68540eea2da725b99b315f3b8b489918ef109e156193951ec7e937b1652c0bd3bb1bf073573df883d2c34f1ef451fd46b503f00]
  ];
}
deg_part(f, p) = {
  my(fac = factormod(f, p));
  vecsort(vector(matsize(fac)[1], i, poldegree(fac[i,1])));
}
run_lead12() = {
  my(nist = get_nist(), phi7_poly = polmodular(7, 0, 'X, 'Y));
  print("LEAD12_BEGIN");
  for(i = 1, 5,
    my(name = nist[i][1], p = nist[i][2], b = nist[i][3]);
    my(E = ellinit([0,0,0,Mod(-3,p),Mod(b,p)]));
    my(psi4 = elldivpol(E, 4, x), psi8 = elldivpol(E, 8, x));
    my(psi8p = psi8 / gcd(psi8, psi4));
    my(psi7 = elldivpol(E, 7, x));
    my(phi7 = subst(phi7_poly, 'Y, E.j));
    print("DIV78|", name, "|psi7=", deg_part(psi7, p), "|phi7=", deg_part(phi7, p), "|psi8p=", deg_part(psi8p, p));
  );
  print("LEAD12_END");
}
run_lead12();
quit
