
default(parisizemax, 1G);
tohex(n) = {
  if(n == 0, return("0x0"));
  my(d = digits(abs(n), 16), ch = Vec("0123456789abcdef"));
  concat("0x", concat(vector(#d, i, ch[d[i]+1])));
}
walk_tower(phi_l, j0, j1, p, steps) = {
  my(chain = List([j0, j1]), prev = j0, curr = j1);
  for(k = 2, steps,
    my(rts = polrootsmod(subst(phi_l, 'Y, curr), p), nxt = 0);
    for(ri = 1, #rts, if(rts[ri] != prev, nxt = rts[ri]; break));
    if(nxt == 0, break);
    listput(chain, nxt); prev = curr; curr = nxt;
  );
  Vec(chain);
}
run_lead20() = {
  my(targets = [
    ["P-192", 2^192 - 2^64 - 1, 0x64210519e59c80e70fa7e9ab72243049feb8deecc146b9b1, 13],
    ["P-224", 2^224 - 2^96 + 1, 0xb4050a850c04b3abf54132565044b0b7d7bfd8ba270b39432355ffb4, 11],
    ["P-256", 2^256 - 2^224 + 2^192 + 2^96 - 1, 0x5ac635d8aa3a93e7b3ebbd55769886bc651d06b0cc53b0f63bce3c3e27d2604b, 11],
    ["P-384", 2^384 - 2^128 - 2^96 + 2^32 - 1, 0xb3312fa7e23ee7e4988e056be3f82d19181d9c6efe8141120314088f5013875ac656398d8a2ed19d2a85c8edd3ec2aef, 19],
    ["P-521", 2^521 - 1, 0x051953eb9618e1c9a1f929a21a0b68540eea2da725b99b315f3b8b489918ef109e156193951ec7e937b1652c0bd3bb1bf073573df883d2c34f1ef451fd46b503f00, 7]
  ]);
  print("LEAD20_BEGIN");
  for(i = 1, 5,
    my(name = targets[i][1], p = targets[i][2], b = targets[i][3], l = targets[i][4]);
    my(E = ellinit([0,0,0,Mod(-3,p),Mod(b,p)]), j0 = E.j, phi_l = polmodular(l, 0, 'X, 'Y));
    my(rts = polrootsmod(subst(phi_l, 'Y, j0), p));
    for(bi = 1, min(#rts, 2),
      my(ch = walk_tower(phi_l, j0, rts[bi], p, 16), ok = 1);
      for(ci = 2, #ch, if(subst(subst(phi_l, 'X, ch[ci]), 'Y, ch[ci-1]) != 0, ok = 0));
      print("TOWER16|", name, "|l=", l, "|branch=", bi, "|steps=", #ch-1, "|distinct=", #Set(ch), "|phi_ok=", ok, "|j16=", tohex(lift(ch[#ch])));
    );
  );
  print("LEAD20_END");
}
run_lead20();
quit
