default(parisizemax, 1G);

tohex(n) = {
  if(n == 0, return("0x0"));
  my(s = "", neg = 0);
  if(n < 0, neg = 1; n = -n);
  my(d = digits(n, 16), ch = Vec("0123456789abcdef"));
  s = concat(vector(#d, i, ch[d[i]+1]));
  if(neg, concat("-0x", s), concat("0x", s));
}
hexpoly(vec, p) = { sum(i=1, #vec, Mod(vec[i], p) * X^(i-1)); }
deg_part(f, p) = {
  my(fac = factormod(f, p));
  vecsort(vector(matsize(fac)[1], i, poldegree(fac[i,1])));
}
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

run_lead4_5() = {
  print("LEAD4_BEGIN");
  my(p_P192 = 0xfffffffffffffffffffffffffffffffeffffffffffffffff);
  my(F4_P192 = hexpoly([0x17961806e0b2f15b3cedebe5721010b5eb14a8ffa2b7a2de, 0xd5df5261486f7281641ecabe8f1b93f77357d66a082dd284, 0xb8732537949a0280527e4028628b4cd743b9129b955ef98b, 0x55c1efb4439f37126a4e83a92a948c7f9872820c2e004ef4, 0x3f86f598cfbebb3998451e5fb2d863f38e97085323fe075b, 0xd15d94fccaf51e41cc7a7f4bb4b876a5f5f149c94d19f68a, 0xe97e194ab7fd37764d87934ca5ccc2933757cc940fec7299], p_P192));
  my(dp4 = deg_part(F4_P192, p_P192));
  print("RICHELOT_UNIV|P-192|F6_deg_part=", dp4, "|has_Fp_richelot=", if(dp4==[2,2,2] || dp4==[1,1,2,2] || dp4==[1,1,1,1,2] || dp4==[1,1,1,1,1,1], 1, 0));
  my(p_P224 = 0xffffffffffffffffffffffffffffffff000000000000000000000001);
  my(F4_P224 = hexpoly([0xc9d6ebc684eef0f9cd181f787b3d35667f5fd3dc58690109ff1cf4a, 0x45c53a1b6b8ef3d97bac62ad983a205d54ff7179c9588c277f06a1c, 0x2bae7068bb8a6dd5fe63801ad79cf05cad6de0e86abc2d3c1b3579e6, 0x9608adccb4030cd03a0ab401848957451b512baf7248b8e544ed03cf, 0xaeb9c1a2ee29b757f98e006b5e73c172b5b783a1aaf0b4f06cd5e798, 0x28185471525a2d5b5b3a052532d1d011837ca97b9a3a2983d986e209, 0x7cf4aec5cd60b67e04d57faf79292ee8f7b65d46bfcb784bae5f924f], p_P224));
  my(dp4 = deg_part(F4_P224, p_P224));
  print("RICHELOT_UNIV|P-224|F6_deg_part=", dp4, "|has_Fp_richelot=", if(dp4==[2,2,2] || dp4==[1,1,2,2] || dp4==[1,1,1,1,2] || dp4==[1,1,1,1,1,1], 1, 0));
  my(dpp = deg_part(hexpoly([0xe63b60504cbf09d8799f4dbf8ffaeb8b7817b17a87aff94c37326d96, 0xc10c3bd21a6ea69dcb5e2d2e46559cd4aa452e0c28ba203e59a19c68, 0x87b176912b21073b3817e03627131e3d25b4a7cdddbcbc946aaf1e01, 0xf6d793c9c91c61d8d0a16be06c0ddd7837ef64c7a79ddefefdf755e4, 0x92460fd4a0e3817a40812319f00b17939325ea3952e4b26597f91183, 0x0, 0x4c01bb9456945763c30e383dec1326ac56299408a6003c1beab7a857], p_P224), p_P224));
  print("RICHELOT_POLY|P-224|idx=1|F6_deg_part=", dpp);
  my(dpp = deg_part(hexpoly([0xc7b366e118ee36ba7e50bdef4bfeb9145e374f1928cfd757c5463162, 0x78d7ac660b00ac63570cf4e87c5c01c9a26ac0ec418f62fe5ce09ca4, 0x26b0b51c3f005fc5694016484516aba904e5f966cf16c537fab5ac5b, 0x815d64e513fe6b9ad513119db315cae5a6fb3124c991d93caa77b4f3, 0x344ab71da99856157742747e28de3beb1f2f5a83d474adca21f95d8f, 0x0, 0xd5920df6fb7e6f6e51db3737077efea80cd9c3ec1d27ee15ef693e04], p_P224), p_P224));
  print("RICHELOT_POLY|P-224|idx=2|F6_deg_part=", dpp);
  my(dpp = deg_part(hexpoly([0xbae04c83530cdeaa99b00ed05360e00a445e4c0161011b172b3ad028, 0xb8c2a2efdedb8f80a7502a1b869de9f3c30bfd401767d04dc076ffec, 0xd86c21a1b4b2ddf224101764a01ed74e1706a9239b39ac9cf925aaa0, 0x8d2f8c5a56dd62e7a0bad4f96ad078bb4bfe03885f24f1e2e0abb5c0, 0xa42609e1df178252e6fbdd94557393c8d664cfa04c1d8e4f1a22f7cd, 0x0, 0xbb867ff5628a07ed10da64d37979e4367ebec27ac6ed2c005f13c1a0], p_P224), p_P224));
  print("RICHELOT_POLY|P-224|idx=3|F6_deg_part=", dpp);
  my(dpp = deg_part(hexpoly([0x2ddf077e0d1a17dbaabda5892125a9664c16a8452b32d6184ce6f726, 0x1fd2a2b1e7b74c7e108a3353e8bcb419dfe477cd1eea5a49067e4344, 0xf53c217f47d79c4609305567814c640d7c627b71f4bb15b6cab7ec7c, 0x7ed7ed7d5c09a633571104a0e61339da3cab528b3504dd43f9d21243, 0x324657977cd484f5df40d080b80f617b96ef753c2a6a4a9cc7db41cf, 0x0, 0xde1433a29ff3ce82fa95ce816223159775472119676276a9eb0b1e8c], p_P224), p_P224));
  print("RICHELOT_POLY|P-224|idx=4|F6_deg_part=", dpp);
  my(p_P256 = 0xffffffff00000001000000000000000000000000ffffffffffffffffffffffff);
  my(F4_P256 = hexpoly([0x44e58e4b61c60f4b0e1d8c7f05ac2618ced33e0835df6bcf47d581e9fb749861, 0xb6882243e730a3055dca2a803b59dd824bf688fcca35b3478d6471a18910f638, 0xe5926cc3019f919352d75a782ccdd77a1da8244baac2b5c36677e531821b2999, 0x2862b7ae7601f5e3a4dd840aee3816b4e2996fec38b01ce0d5719c308653b7c9, 0xe281022c972b1c52b626c4f9ce91a872634eeecd2b5adeb9004103fc94018d13, 0xf62f2d9c1a06ef3f3c749f5e0c966855dc63035062e328f7bcb4f346bfb00988, 0x389be4608efac776bf19711304e56df1c281fa53dc8e7b1907bb5d12db66de23], p_P256));
  my(dp4 = deg_part(F4_P256, p_P256));
  print("RICHELOT_UNIV|P-256|F6_deg_part=", dp4, "|has_Fp_richelot=", if(dp4==[2,2,2] || dp4==[1,1,2,2] || dp4==[1,1,1,1,2] || dp4==[1,1,1,1,1,1], 1, 0));
  my(dpp = deg_part(hexpoly([0x26a1f3bba82cfdecdc8662ee856f3cb9321462ee0a9d1b0a881415800054ebba, 0x2c68abc54218e50042a8c3c0de781c9cfecc62c95835060e74b7ca8d840bf7ca, 0x18abeda67a0dd48e5debfaf95f2648c8ff551a6fdbabae0807f45415bb2317e2, 0x7fbf5aff71fb03cb63089665bf0a54628435f34c2a0fd99634fa39748df1aa94, 0xcc991598c1959ca31c06deb7cc084382035e5c3d54d97ade90c82df6d7f48876, 0x0, 0x5b34067dcf667aa17800141c23c0d3a9f4af8e969aae4d2fd81068978fd5efe1], p_P256), p_P256));
  print("RICHELOT_POLY|P-256|idx=1|F6_deg_part=", dpp);
  my(p_P384 = 0xfffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffeffffffff0000000000000000ffffffff);
  my(F4_P384 = hexpoly([0x8f23b6728e6e7905bfcb62001d9f2a1c5c66238b75b484bd3b90f82ec667445b01c73b45accdebcbc28c8f0dce987c1c, 0x87979e0d467c83dc7f82a36732e842924f8ecbe7d726b6ac11c3a361d14ac6a57bd5bc2ee746056747f78d1f984f7204, 0x5aad46fb34fa32725f35ee8cfa185c9b1c75acc695100e224ebf3c7d7b5446488181d0c20f5ece729a7b833a42a31b8c, 0xb289fea3736ccff26bdd7b4023cbbf2bf374438bf697030a9feb9673fd4498d9fb66a58245e00a7766d7a404c6d4eb3d, 0x6ab51becd3e8c9c97cd7ba33e861726c71d6b31a544038893afcf1f5ed511923060743093d7b39ca69ee0ce80a8c6e31, 0x426bedd3454afcda3eda5d3b961375a097d939d4e8796583c76b0bbaf1bc5431a29f6289aa01c59563a35258b1f40430, 0xeff82b0e611168a8e25e345911b6ea2eaa9ef9ac40cfd59913c24a878e032d247b7a8db7d1e394a8308d76533816ad5a], p_P384));
  my(dp4 = deg_part(F4_P384, p_P384));
  print("RICHELOT_UNIV|P-384|F6_deg_part=", dp4, "|has_Fp_richelot=", if(dp4==[2,2,2] || dp4==[1,1,2,2] || dp4==[1,1,1,1,2] || dp4==[1,1,1,1,1,1], 1, 0));
  my(p_P521 = 0x1ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff);
  my(F4_P521 = hexpoly([0x7a69258bb03519eec2f0c048b956a7f946d7c9ff28c5b33b26d7f26ba18b19309726da2e1e51f7fcf73d578a0c2495c04d84f1f3295a2f8437b76094c5b2301be8, 0x38a57ba5de1885714db7176edbe771e6089d7734d4474b4d2cdb8b78446067291a60ceca1ea287ae4a7244368a8f87cb2b59180c51e8881b279dfe442516e7d397, 0x3c96d29b649e622ba061ab0c6c8a3cb0ea06234594dc782409794f5c99c6be7622374d34f207a5d9a0f1761194b78b95f8819ab35990b8a58e6a19a8d0c97b1e41, 0xe830aa608f1cf27de00f3b4ba5166071d9dbe19d73f521d658f46b9a52fff72b4f126027e319c89b0db794267ec70ab29520bf5ed54c90ab06b0d78fc960cb5df5, 0x1dbc96240d60ab9dc81a86ad902fdee3bd46cd534d74242754bcfb53aca608c6e984d44313b359424b174bb8ee445b0d96b273a378b93756871adfd7cdd2830c732, 0x2c3296a0fc2e8d4fdb3ed8f2c537a52c4759071f7ebc21fb14d903d7b11e16b08ee4d595bd85ffc7629dee7bcedd38f067e049a5e68fa57725d781fbea6b16c42c, 0x115531e80319ebfb28020b9fce21a96f806cde607f2d5bfce9883bb47a67b54402f84bed7dc32260aa26c0f66abd96acff0dd7c609773c72a4a466e344825c3b8be], p_P521));
  my(dp4 = deg_part(F4_P521, p_P521));
  print("RICHELOT_UNIV|P-521|F6_deg_part=", dp4, "|has_Fp_richelot=", if(dp4==[2,2,2] || dp4==[1,1,2,2] || dp4==[1,1,1,1,2] || dp4==[1,1,1,1,1,1], 1, 0));
  print("LEAD4_END");
  print("LEAD5_BEGIN");

  my(phi3 = polmodular(3, 0, 'X, 'Y), p224 = 0xffffffffffffffffffffffffffffffff000000000000000000000001, j0_224 = Mod(0xc55630164a29a17b465f4a532fa010aabe1ffc9fdea639fc47307d75, 0xffffffffffffffffffffffffffffffff000000000000000000000001));
  my(nbs0 = polrootsmod(subst(phi3, 'Y, j0_224), p224));
  print("P224_VOLC_ROOT|j0=", tohex(lift(j0_224)), "|deg=", #nbs0);
  for(k = 1, #nbs0,
    my(jn = nbs0[k]);
    my(nbs1 = polrootsmod(subst(phi3, 'Y, jn), p224));
    my(role = if(#nbs1 == 4, "CRATER_HORIZONTAL", "FLOOR_LEAF"));
    print("P224_VOLC_NB|idx=", k, "|j=", tohex(lift(jn)), "|deg=", #nbs1, "|role=", role);
    if(#nbs1 == 4,
      for(m = 1, #nbs1,
        if(nbs1[m] != j0_224,
          my(nbs2 = polrootsmod(subst(phi3, 'Y, nbs1[m]), p224));
          print("P224_VOLC_CRATER2_NB|parent=", tohex(lift(jn)), "|j=", tohex(lift(nbs1[m])), "|deg=", #nbs2);
        );
      );
    );
  );

  my(phi_7 = polmodular(7, 0, 'X, 'Y));
  my(phi_11 = polmodular(11, 0, 'X, 'Y));
  my(phi_13 = polmodular(13, 0, 'X, 'Y));
  my(phi_17 = polmodular(17, 0, 'X, 'Y));
  my(phi_19 = polmodular(19, 0, 'X, 'Y));
  my(phi_23 = polmodular(23, 0, 'X, 'Y));
  my(phi_29 = polmodular(29, 0, 'X, 'Y));
  my(phi_31 = polmodular(31, 0, 'X, 'Y));

  my(p_cur = 0xfffffffffffffffffffffffffffffffeffffffffffffffff, j0_cur = Mod(0xfe40fc48ef4b5633d091b1a2707da063644b08bb896f560b, 0xfffffffffffffffffffffffffffffffeffffffffffffffff));
  my(rts = polrootsmod(subst(phi_13, 'Y, j0_cur), p_cur));
  for(bi = 1, min(#rts, 2),
    my(ch = walk_tower(phi_13, j0_cur, rts[bi], p_cur, 8));
    my(all_ok = 1);
    for(ci = 2, #ch,
      if(subst(subst(phi_13, 'X, ch[ci]), 'Y, ch[ci-1]) != 0, all_ok = 0);
    );
    print("DEEP_TOWER|P-192|l=13|branch=", bi, "|steps=", #ch-1, "|distinct=", #Set(ch), "|phi_ok=", all_ok, "|j8=", tohex(lift(ch[#ch])), "|j_chain=", vector(#ch, k, tohex(lift(ch[k]))));
  );


  my(p_cur = 0xfffffffffffffffffffffffffffffffeffffffffffffffff, j0_cur = Mod(0xfe40fc48ef4b5633d091b1a2707da063644b08bb896f560b, 0xfffffffffffffffffffffffffffffffeffffffffffffffff));
  my(rts = polrootsmod(subst(phi_23, 'Y, j0_cur), p_cur));
  for(bi = 1, min(#rts, 2),
    my(ch = walk_tower(phi_23, j0_cur, rts[bi], p_cur, 8));
    my(all_ok = 1);
    for(ci = 2, #ch,
      if(subst(subst(phi_23, 'X, ch[ci]), 'Y, ch[ci-1]) != 0, all_ok = 0);
    );
    print("DEEP_TOWER|P-192|l=23|branch=", bi, "|steps=", #ch-1, "|distinct=", #Set(ch), "|phi_ok=", all_ok, "|j8=", tohex(lift(ch[#ch])), "|j_chain=", vector(#ch, k, tohex(lift(ch[k]))));
  );


  my(p_cur = 0xffffffffffffffffffffffffffffffff000000000000000000000001, j0_cur = Mod(0xc55630164a29a17b465f4a532fa010aabe1ffc9fdea639fc47307d75, 0xffffffffffffffffffffffffffffffff000000000000000000000001));
  my(rts = polrootsmod(subst(phi_11, 'Y, j0_cur), p_cur));
  for(bi = 1, min(#rts, 2),
    my(ch = walk_tower(phi_11, j0_cur, rts[bi], p_cur, 8));
    my(all_ok = 1);
    for(ci = 2, #ch,
      if(subst(subst(phi_11, 'X, ch[ci]), 'Y, ch[ci-1]) != 0, all_ok = 0);
    );
    print("DEEP_TOWER|P-224|l=11|branch=", bi, "|steps=", #ch-1, "|distinct=", #Set(ch), "|phi_ok=", all_ok, "|j8=", tohex(lift(ch[#ch])), "|j_chain=", vector(#ch, k, tohex(lift(ch[k]))));
  );


  my(p_cur = 0xffffffff00000001000000000000000000000000ffffffffffffffffffffffff, j0_cur = Mod(0x1198954424ebb0f8479de43131caece8ee0a9b13a558c21e0b2f74e3fcd36aa3, 0xffffffff00000001000000000000000000000000ffffffffffffffffffffffff));
  my(rts = polrootsmod(subst(phi_11, 'Y, j0_cur), p_cur));
  for(bi = 1, min(#rts, 2),
    my(ch = walk_tower(phi_11, j0_cur, rts[bi], p_cur, 8));
    my(all_ok = 1);
    for(ci = 2, #ch,
      if(subst(subst(phi_11, 'X, ch[ci]), 'Y, ch[ci-1]) != 0, all_ok = 0);
    );
    print("DEEP_TOWER|P-256|l=11|branch=", bi, "|steps=", #ch-1, "|distinct=", #Set(ch), "|phi_ok=", all_ok, "|j8=", tohex(lift(ch[#ch])), "|j_chain=", vector(#ch, k, tohex(lift(ch[k]))));
  );


  my(p_cur = 0xffffffff00000001000000000000000000000000ffffffffffffffffffffffff, j0_cur = Mod(0x1198954424ebb0f8479de43131caece8ee0a9b13a558c21e0b2f74e3fcd36aa3, 0xffffffff00000001000000000000000000000000ffffffffffffffffffffffff));
  my(rts = polrootsmod(subst(phi_13, 'Y, j0_cur), p_cur));
  for(bi = 1, min(#rts, 2),
    my(ch = walk_tower(phi_13, j0_cur, rts[bi], p_cur, 8));
    my(all_ok = 1);
    for(ci = 2, #ch,
      if(subst(subst(phi_13, 'X, ch[ci]), 'Y, ch[ci-1]) != 0, all_ok = 0);
    );
    print("DEEP_TOWER|P-256|l=13|branch=", bi, "|steps=", #ch-1, "|distinct=", #Set(ch), "|phi_ok=", all_ok, "|j8=", tohex(lift(ch[#ch])), "|j_chain=", vector(#ch, k, tohex(lift(ch[k]))));
  );


  my(p_cur = 0xffffffff00000001000000000000000000000000ffffffffffffffffffffffff, j0_cur = Mod(0x1198954424ebb0f8479de43131caece8ee0a9b13a558c21e0b2f74e3fcd36aa3, 0xffffffff00000001000000000000000000000000ffffffffffffffffffffffff));
  my(rts = polrootsmod(subst(phi_17, 'Y, j0_cur), p_cur));
  for(bi = 1, min(#rts, 2),
    my(ch = walk_tower(phi_17, j0_cur, rts[bi], p_cur, 8));
    my(all_ok = 1);
    for(ci = 2, #ch,
      if(subst(subst(phi_17, 'X, ch[ci]), 'Y, ch[ci-1]) != 0, all_ok = 0);
    );
    print("DEEP_TOWER|P-256|l=17|branch=", bi, "|steps=", #ch-1, "|distinct=", #Set(ch), "|phi_ok=", all_ok, "|j8=", tohex(lift(ch[#ch])), "|j_chain=", vector(#ch, k, tohex(lift(ch[k]))));
  );


  my(p_cur = 0xffffffff00000001000000000000000000000000ffffffffffffffffffffffff, j0_cur = Mod(0x1198954424ebb0f8479de43131caece8ee0a9b13a558c21e0b2f74e3fcd36aa3, 0xffffffff00000001000000000000000000000000ffffffffffffffffffffffff));
  my(rts = polrootsmod(subst(phi_23, 'Y, j0_cur), p_cur));
  for(bi = 1, min(#rts, 2),
    my(ch = walk_tower(phi_23, j0_cur, rts[bi], p_cur, 8));
    my(all_ok = 1);
    for(ci = 2, #ch,
      if(subst(subst(phi_23, 'X, ch[ci]), 'Y, ch[ci-1]) != 0, all_ok = 0);
    );
    print("DEEP_TOWER|P-256|l=23|branch=", bi, "|steps=", #ch-1, "|distinct=", #Set(ch), "|phi_ok=", all_ok, "|j8=", tohex(lift(ch[#ch])), "|j_chain=", vector(#ch, k, tohex(lift(ch[k]))));
  );


  my(p_cur = 0xffffffff00000001000000000000000000000000ffffffffffffffffffffffff, j0_cur = Mod(0x1198954424ebb0f8479de43131caece8ee0a9b13a558c21e0b2f74e3fcd36aa3, 0xffffffff00000001000000000000000000000000ffffffffffffffffffffffff));
  my(rts = polrootsmod(subst(phi_29, 'Y, j0_cur), p_cur));
  for(bi = 1, min(#rts, 2),
    my(ch = walk_tower(phi_29, j0_cur, rts[bi], p_cur, 8));
    my(all_ok = 1);
    for(ci = 2, #ch,
      if(subst(subst(phi_29, 'X, ch[ci]), 'Y, ch[ci-1]) != 0, all_ok = 0);
    );
    print("DEEP_TOWER|P-256|l=29|branch=", bi, "|steps=", #ch-1, "|distinct=", #Set(ch), "|phi_ok=", all_ok, "|j8=", tohex(lift(ch[#ch])), "|j_chain=", vector(#ch, k, tohex(lift(ch[k]))));
  );


  my(p_cur = 0xfffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffeffffffff0000000000000000ffffffff, j0_cur = Mod(0x518a082af8607c03213839c2b6efae43d5cd8c65cd5865926ed9160babd0375237286aca1f65c23db03a303b04a2855b, 0xfffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffeffffffff0000000000000000ffffffff));
  my(rts = polrootsmod(subst(phi_19, 'Y, j0_cur), p_cur));
  for(bi = 1, min(#rts, 2),
    my(ch = walk_tower(phi_19, j0_cur, rts[bi], p_cur, 8));
    my(all_ok = 1);
    for(ci = 2, #ch,
      if(subst(subst(phi_19, 'X, ch[ci]), 'Y, ch[ci-1]) != 0, all_ok = 0);
    );
    print("DEEP_TOWER|P-384|l=19|branch=", bi, "|steps=", #ch-1, "|distinct=", #Set(ch), "|phi_ok=", all_ok, "|j8=", tohex(lift(ch[#ch])), "|j_chain=", vector(#ch, k, tohex(lift(ch[k]))));
  );


  my(p_cur = 0xfffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffeffffffff0000000000000000ffffffff, j0_cur = Mod(0x518a082af8607c03213839c2b6efae43d5cd8c65cd5865926ed9160babd0375237286aca1f65c23db03a303b04a2855b, 0xfffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffeffffffff0000000000000000ffffffff));
  my(rts = polrootsmod(subst(phi_31, 'Y, j0_cur), p_cur));
  for(bi = 1, min(#rts, 2),
    my(ch = walk_tower(phi_31, j0_cur, rts[bi], p_cur, 8));
    my(all_ok = 1);
    for(ci = 2, #ch,
      if(subst(subst(phi_31, 'X, ch[ci]), 'Y, ch[ci-1]) != 0, all_ok = 0);
    );
    print("DEEP_TOWER|P-384|l=31|branch=", bi, "|steps=", #ch-1, "|distinct=", #Set(ch), "|phi_ok=", all_ok, "|j8=", tohex(lift(ch[#ch])), "|j_chain=", vector(#ch, k, tohex(lift(ch[k]))));
  );


  my(p_cur = 0x1ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff, j0_cur = Mod(0x10dec9284c5dafd5ade693a4b878916bbf99b97b51a91684867740b8730466241c32a294645557b3915d9c1a5c1c9cf144f3b79a41c70f8bc76ed5928da5e3f69cd, 0x1ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff));
  my(rts = polrootsmod(subst(phi_7, 'Y, j0_cur), p_cur));
  for(bi = 1, min(#rts, 2),
    my(ch = walk_tower(phi_7, j0_cur, rts[bi], p_cur, 8));
    my(all_ok = 1);
    for(ci = 2, #ch,
      if(subst(subst(phi_7, 'X, ch[ci]), 'Y, ch[ci-1]) != 0, all_ok = 0);
    );
    print("DEEP_TOWER|P-521|l=7|branch=", bi, "|steps=", #ch-1, "|distinct=", #Set(ch), "|phi_ok=", all_ok, "|j8=", tohex(lift(ch[#ch])), "|j_chain=", vector(#ch, k, tohex(lift(ch[k]))));
  );


  my(p_cur = 0x1ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff, j0_cur = Mod(0x10dec9284c5dafd5ade693a4b878916bbf99b97b51a91684867740b8730466241c32a294645557b3915d9c1a5c1c9cf144f3b79a41c70f8bc76ed5928da5e3f69cd, 0x1ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff));
  my(rts = polrootsmod(subst(phi_13, 'Y, j0_cur), p_cur));
  for(bi = 1, min(#rts, 2),
    my(ch = walk_tower(phi_13, j0_cur, rts[bi], p_cur, 8));
    my(all_ok = 1);
    for(ci = 2, #ch,
      if(subst(subst(phi_13, 'X, ch[ci]), 'Y, ch[ci-1]) != 0, all_ok = 0);
    );
    print("DEEP_TOWER|P-521|l=13|branch=", bi, "|steps=", #ch-1, "|distinct=", #Set(ch), "|phi_ok=", all_ok, "|j8=", tohex(lift(ch[#ch])), "|j_chain=", vector(#ch, k, tohex(lift(ch[k]))));
  );


  my(p_cur = 0x1ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff, j0_cur = Mod(0x10dec9284c5dafd5ade693a4b878916bbf99b97b51a91684867740b8730466241c32a294645557b3915d9c1a5c1c9cf144f3b79a41c70f8bc76ed5928da5e3f69cd, 0x1ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff));
  my(rts = polrootsmod(subst(phi_17, 'Y, j0_cur), p_cur));
  for(bi = 1, min(#rts, 2),
    my(ch = walk_tower(phi_17, j0_cur, rts[bi], p_cur, 8));
    my(all_ok = 1);
    for(ci = 2, #ch,
      if(subst(subst(phi_17, 'X, ch[ci]), 'Y, ch[ci-1]) != 0, all_ok = 0);
    );
    print("DEEP_TOWER|P-521|l=17|branch=", bi, "|steps=", #ch-1, "|distinct=", #Set(ch), "|phi_ok=", all_ok, "|j8=", tohex(lift(ch[#ch])), "|j_chain=", vector(#ch, k, tohex(lift(ch[k]))));
  );


  my(p_cur = 0x1ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff, j0_cur = Mod(0x10dec9284c5dafd5ade693a4b878916bbf99b97b51a91684867740b8730466241c32a294645557b3915d9c1a5c1c9cf144f3b79a41c70f8bc76ed5928da5e3f69cd, 0x1ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff));
  my(rts = polrootsmod(subst(phi_19, 'Y, j0_cur), p_cur));
  for(bi = 1, min(#rts, 2),
    my(ch = walk_tower(phi_19, j0_cur, rts[bi], p_cur, 8));
    my(all_ok = 1);
    for(ci = 2, #ch,
      if(subst(subst(phi_19, 'X, ch[ci]), 'Y, ch[ci-1]) != 0, all_ok = 0);
    );
    print("DEEP_TOWER|P-521|l=19|branch=", bi, "|steps=", #ch-1, "|distinct=", #Set(ch), "|phi_ok=", all_ok, "|j8=", tohex(lift(ch[#ch])), "|j_chain=", vector(#ch, k, tohex(lift(ch[k]))));
  );


  my(p_cur = 0x1ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff, j0_cur = Mod(0x10dec9284c5dafd5ade693a4b878916bbf99b97b51a91684867740b8730466241c32a294645557b3915d9c1a5c1c9cf144f3b79a41c70f8bc76ed5928da5e3f69cd, 0x1ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff));
  my(rts = polrootsmod(subst(phi_29, 'Y, j0_cur), p_cur));
  for(bi = 1, min(#rts, 2),
    my(ch = walk_tower(phi_29, j0_cur, rts[bi], p_cur, 8));
    my(all_ok = 1);
    for(ci = 2, #ch,
      if(subst(subst(phi_29, 'X, ch[ci]), 'Y, ch[ci-1]) != 0, all_ok = 0);
    );
    print("DEEP_TOWER|P-521|l=29|branch=", bi, "|steps=", #ch-1, "|distinct=", #Set(ch), "|phi_ok=", all_ok, "|j8=", tohex(lift(ch[#ch])), "|j_chain=", vector(#ch, k, tohex(lift(ch[k]))));
  );

  print("LEAD5_END");
}
run_lead4_5();
quit
