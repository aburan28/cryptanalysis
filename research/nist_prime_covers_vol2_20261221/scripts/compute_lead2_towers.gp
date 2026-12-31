
default(parisizemax, 1G);

tohex(n) = {
  if(n == 0, return("0x0"));
  my(s = "", neg = 0);
  if(n < 0, neg = 1; n = -n);
  my(d = digits(n, 16), ch = Vec("0123456789abcdef"));
  s = concat(vector(#d, i, ch[d[i]+1]));
  if(neg, concat("-0x", s), concat("0x", s));
}

get_nist() = {
  [
    ["P-192", 2^192 - 2^64 - 1, 0x64210519e59c80e70fa7e9ab72243049feb8deecc146b9b1, 0xffffffffffffffffffffffff99def836146bc9b1b4d22831],
    ["P-224", 2^224 - 2^96 + 1, 0xb4050a850c04b3abf54132565044b0b7d7bfd8ba270b39432355ffb4, 0xffffffffffffffffffffffffffff16a2e0b8f03e13dd29455c5c2a3d],
    ["P-256", 2^256 - 2^224 + 2^192 + 2^96 - 1, 0x5ac635d8aa3a93e7b3ebbd55769886bc651d06b0cc53b0f63bce3c3e27d2604b, 0xffffffff00000000ffffffffffffffffbce6faada7179e84f3b9cac2fc632551],
    ["P-384", 2^384 - 2^128 - 2^96 + 2^32 - 1, 0xb3312fa7e23ee7e4988e056be3f82d19181d9c6efe8141120314088f5013875ac656398d8a2ed19d2a85c8edd3ec2aef, 0xffffffffffffffffffffffffffffffffffffffffffffffffc7634d81f4372ddf581a0db248b0a77aecec196accc52973],
    ["P-521", 2^521 - 1, 0x051953eb9618e1c9a1f929a21a0b68540eea2da725b99b315f3b8b489918ef109e156193951ec7e937b1652c0bd3bb1bf073573df883d2c34f1ef451fd46b503f00, 0x01fffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffa51868783bf2f966b7fcc0148f709a5d03bb5c9b8899c47aebb6fb71e91386409]
  ];
}

\\ Walk non-backtracking chain on X_0(l^k) starting from j0 along a given first neighbor j1!
walk_tower(phi_l, j0, j1, p, steps) = {
  my(chain = List([j0, j1]), prev = j0, curr = j1, next_j, poly, rts, cands);
  for(k = 2, steps,
    poly = subst(phi_l, 'Y, curr);
    rts = polrootsmod(poly, p);
    cands = List();
    for(ri = 1, #rts,
      if(rts[ri] != prev, listput(cands, rts[ri]));
    );
    if(#cands == 0,
      \\ Closed a ramified 2-cycle (prev == only root)!
      listput(chain, prev);
      break;
    );
    next_j = cands[1];
    listput(chain, next_j);
    prev = curr;
    curr = next_j;
  );
  Vec(chain);
}

run_lead2() = {
  my(nist = get_nist());
  \\ Precompute modular polynomials for l in [2, 3, 5, 7, 11, 13, 17, 19, 23]
  my(tower_primes = [2, 3, 5, 7, 11, 13, 17, 19, 23]);
  my(phi_cache = vector(#tower_primes, i, polmodular(tower_primes[i], 0, 'X, 'Y)));
  print("TOWER_BEGIN");
  for(i = 1, 5,
    my(name = nist[i][1], p = nist[i][2], b = nist[i][3], n = nist[i][4]);
    my(tp = p + 1 - n, Dpi = tp^2 - 4*p);
    my(E = ellinit([0, 0, 0, Mod(-3, p), Mod(b, p)]));
    my(j0 = E.j);

    \\ Volcano & splitting spectrum for all primes l <= 97
    my(elkies = List(), atkin = List(), ramified = List(), volc_gt0 = List());
    forprime(l = 2, 97,
      my(vl = valuation(Dpi, l), kr = kronecker(Dpi, l));
      if(vl >= 2,
        listput(volc_gt0, [l, vl]);
      , if(vl == 1,
        listput(ramified, l);
      , if(kr == 1,
        listput(elkies, l);
      ,
        listput(atkin, l);
      )));
    );
    print("SPECTRUM|", name, "|elkies=", Vec(elkies), "|ramified=", Vec(ramified), "|volc_ge2=", Vec(volc_gt0), "|n_atkin=", #atkin);

    \\ Walk X_0(l^k) towers for every l in tower_primes where Phi_l(X, j0) has F_p roots!
    for(pi = 1, #tower_primes,
      my(l = tower_primes[pi], phi_l = phi_cache[pi]);
      my(poly0 = subst(phi_l, 'Y, j0));
      my(rts0 = polrootsmod(poly0, p));
      if(#rts0 > 0,
        my(vl = valuation(Dpi, l), kr = kronecker(Dpi, l));
        print("TOWER_HEAD|", name, "|l=", l, "|v_l=", vl, "|kr=", kr, "|n_roots=", #rts0);
        for(ri = 1, min(#rts0, 2),
          my(ch = walk_tower(phi_l, j0, rts0[ri], p, 4));
          \\ Verify every step satisfies Phi_l(j_k, j_{k-1}) == 0 mod p!
          my(all_ok = 1, distinct_cnt = #Set(ch));
          for(ci = 2, #ch,
            if(subst(subst(phi_l, 'X, ch[ci]), 'Y, ch[ci-1]) != 0, all_ok = 0);
          );
          my(is_2cycle = (#ch == 3 && ch[3] == ch[1]));
          print("TOWER_WALK|", name, "|l=", l, "|branch=", ri, "|steps=", #ch - 1,
                "|distinct=", distinct_cnt, "|is_2cycle=", is_2cycle, "|phi_ok=", all_ok,
                "|j_chain=", vector(#ch, k, tohex(lift(ch[k]))));
        );
      );
    );
  );
  print("TOWER_END");
}

run_lead2();
quit
