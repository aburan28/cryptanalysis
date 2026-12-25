
default(parisizemax, 512M);
tohex(n) = {
  if(n == 0, return("0x0"));
  my(d = digits(abs(n), 16), ch = Vec("0123456789abcdef"));
  concat("0x", concat(vector(#d, i, ch[d[i]+1])));
}
run_lead24() = {
  my(nist = [
    ["P-192", 2^192 - 2^64 - 1, 0xffffffffffffffffffffffff99def836146bc9b1b4d22831],
    ["P-224", 2^224 - 2^96 + 1, 0xffffffffffffffffffffffffffff16a2e0b8f03e13dd29455c5c2a3d],
    ["P-256", 2^256 - 2^224 + 2^192 + 2^96 - 1, 0xffffffff00000000ffffffffffffffffbce6faada7179e84f3b9cac2fc632551],
    ["P-384", 2^384 - 2^128 - 2^96 + 2^32 - 1, 0xffffffffffffffffffffffffffffffffffffffffffffffffc7634d81f4372ddf581a0db248b0a77aecec196accc52973],
    ["P-521", 2^521 - 1, 0x01fffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffa51868783bf2f966b7fcc0148f709a5d03bb5c9b8899c47aebb6fb71e91386409]
  ]);
  print("LEAD24_BEGIN");
  for(i = 1, 5,
    my(name = nist[i][1], p = nist[i][2], n = nist[i][3], tp = p + 1 - n);
    \\ Hensel lift unit root of f(T) = T^2 - tp*T + p = 0 mod p^3 starting from a0 = tp mod p
    my(a0 = tp % p);
    \\ f(a) = a^2 - tp*a + p; f'(a) = 2*a - tp
    my(a = Mod(a0, p^3));
    a = a - (a^2 - tp*a + p) / (2*a - tp);
    a = a - (a^2 - tp*a + p) / (2*a - tp);
    my(ok = ((a^2 - tp*a + p) == 0));
    my(al = lift(a), d0 = al % p, d1 = (al \ p) % p, d2 = (al \ p^2) % p);
    print("PADIC3|", name, "|ok=", ok, "|a0=", tohex(d0), "|a1=", tohex(d1), "|a2=", tohex(d2));
  );
  print("LEAD24_END");
}
run_lead24();
quit
