
default(parisizemax, 512M);
Unum(s, t) = 16*s^6 + 32*t*s^5 + (16*t^2 - 120)*s^4 - 384*t*s^3 + (-648*t^2 + 189)*s^2 + (-432*t^3 + 378*t)*s + (405*t^2 - 81);
Vnum(s, t) = 64*s^9 + 192*t*s^8 + (192*t^2 + 144)*s^7 + (64*t^3 + 3024*t)*s^6 + (9360*t^2 - 1188)*s^5 + (10800*t^3 - 11556*t)*s^4 + (4320*t^4 - 25164*t^2 + 1701)*s^3 + (-22356*t^3 + 11907*t)*s^2 + (-11664*t^4 + 13851*t^2 - 729)*s + (-5832*t^5 + 3645*t^3 - 3645*t);
run_lead21() = {
  my(nist = [
    ["P-192", 2^192 - 2^64 - 1, 0x64210519e59c80e70fa7e9ab72243049feb8deecc146b9b1],
    ["P-224", 2^224 - 2^96 + 1, 0xb4050a850c04b3abf54132565044b0b7d7bfd8ba270b39432355ffb4],
    ["P-256", 2^256 - 2^224 + 2^192 + 2^96 - 1, 0x5ac635d8aa3a93e7b3ebbd55769886bc651d06b0cc53b0f63bce3c3e27d2604b],
    ["P-384", 2^384 - 2^128 - 2^96 + 2^32 - 1, 0xb3312fa7e23ee7e4988e056be3f82d19181d9c6efe8141120314088f5013875ac656398d8a2ed19d2a85c8edd3ec2aef],
    ["P-521", 2^521 - 1, 0x051953eb9618e1c9a1f929a21a0b68540eea2da725b99b315f3b8b489918ef109e156193951ec7e937b1652c0bd3bb1bf073573df883d2c34f1ef451fd46b503f00]
  ]);
  print("LEAD21_BEGIN");
  for(i = 1, 5,
    my(name = nist[i][1], p = nist[i][2], b = Mod(nist[i][3], p), cnt = 0, s_hits = List());
    for(si = 0, 15,
      my(s = Mod(si, p), poly = 4*Vnum(s, t)^2 - b^2*Unum(s, t)^3);
      my(rts = polrootsmod(poly, p));
      if(#rts > 0, cnt += #rts; listput(s_hits, [si, #rts]));
    );
    print("DEG4_CENSUS|", name, "|s_range=0..15|total_Fp_covers=", cnt, "|hits=", Vec(s_hits));
  );
  print("LEAD21_END");
}
run_lead21();
quit
