
#set page(paper: "us-letter", margin: (x: 0.7in, y: 0.75in), numbering: "1")
#set text(font: "New Computer Modern", size: 9.5pt)
#set heading(numbering: "1.1.")
#show raw.where(block: true): it => block(fill: luma(246), inset: 6pt, radius: 3pt, width: 100%, text(size: 7.2pt, it))

#align(center)[
  #text(size: 17pt, weight: "bold")[NIST Prime Curves: Isogenies, Higher-Degree Covers, Modular Towers & Pure-IC Cover-Transfer Audit]
  #v(4pt)
  #text(size: 11.5pt, style: "italic")[Volume II — Certified $(4,4)$-Split Covers, $X_0(ell^k)$ Volcano Towers, and Coordinate-Only Empirical Cryptanalysis]
  #v(6pt)
  #text(size: 9pt, fill: luma(80))[Compiled UTC: 2026-12-21T16:44:22Z | PARI/GP 2.17.3 Certified (416/416 checks PASS) | 86/86 ECDLP Replays Verified]
]
#line(length: 100%, stroke: 0.6pt + luma(140))

= Executive Summary & Evidence Taxonomy

This Volume II monograph extends the 153-page NIST prime curves atlas into four new certified directions across all five NIST FIPS 186-4 prime curves (`P-192`, `P-224`, `P-256`, `P-384`, `P-521`, all of form $E: y^2 = x^3 - 3x + b$):

+ *Universal Primitive $(4,4)$-Split Genus-2 Covers (Theorem 2.1 & 2.2):* We derive a 1-parameter universal rational cover $x = P_4(X)/(X^2-1)^2$ governed by $4 V_("num")(s,t)^2 = b^2 U_("num")(s,t)^3$ and certify smooth $bb(F)_p$-rational genus-2 covers $C_(2,"deg4"): Y^2 = F_6(X) -> E$ for *all five* NIST prime curves (at $s in {0, 2}$), together with $upright("SL")_2(bb(F)_p)$-invariant Mestre--Igusa invariants and small-prime companion-curve Frobenius verification ($a_p(E^((4)')) equiv a_p(E) (mod 4)$, $a_p(E^((4)')) != plus.minus a_p(E)$). We also identify the polynomial-map special locus $x = P_4(X)$ governed identically by the 3-division polynomial $psi_3(u) = u^4 - 6u^2 + 4 b u - 3 = 0$ (4 covers over $bb(F)_p$ on P-224, 1 on P-256).
+ *Division Polynomials, Exact 5-Isogenies & Cyclic Degree-5 Covers (Theorem 2.3):* We certify $bb(F)_p[x]$ factorizations of $psi_2, psi_3, psi_4^*, psi_5$, and $Phi_5(X, j(E))$ across all five curves, extracting exact $bb(F)_p$-rational 5-isogeny kernels $h_5(x)$ and Vélu codomains $E^((5))$ on P-192, P-256, and P-521, and constructing explicit cyclic degree-5 tangent covers $C_(7,"deg5"): Z^5 = y - lambda_G x - c_(0,"tan")$ lifting $G <- (x_G, y_G, 0)$.
+ *Modular Curve Towers $X_0(ell^k)$ ($k = 1 dots 4$) & Volcano Structure:* Anchored by live FactorDB provenance for $|Delta_pi| = 4p - t_p^2$, we classify all primes $ell <= 97$, expose P-224's unique height-1 3-isogeny volcano ($v_3(Delta_pi) = 3$), certify exact ramified 2-cycle involutions on $X_0(ell^2)$ ($ell in {3, 5, 11}$), and trace 4-step non-backtracking $X_0(ell^k)$ $j$-invariant chains across both conjugate Elkies branches.
+ *Coordinate-Only Pure-IC Cover-Transfer Empirical Audit:* Under strict 12-rule empirical cryptanalysis compliance (coordinate-only inputs $(E, G, x(Q), y(Q))$, withheld planting keys, SHA-256 pre-solve commitments, full $(M, S, A, I, L, R)$ cost boundary, and exceptional-branch tests), we benchmark degree-3 Kuhn--Frey--Kani Cantor cover-transfer IC against direct Semaev $m=2$ on $E$ and negation-aware Pollard $rho$ across 10-, 12-, and 14-bit NIST-form prime curves. *Result (`DOMINATED_MECHANISM / SCOPED_NEGATIVE`):* cover-transfer smoothness matches generic genus-2 probability $2 B^2 / p^2$ ($0.83times$--$1.09times$, zero anomaly) and is dominated by Pollard $rho$ by $715times -> 3418times -> 17467times$ with empirical scaling exponent $1.392$ (vs. $0.901$ for direct Semaev $m=2$ and $0.268 -> 0.500$ for Pollard $rho$).

= Lead 1: Universal $(4,4)$-Split Genus-2 Covers, $psi_2dots psi_5$, and Degree-5 Structures

== Theorem 2.1 (Universal $bb(F)_p$-Rational $(4,4)$-Split Genus-2 Cover)

Let $E / bb(F)_p: y^2 = x^3 - 3x + b$ ($op("char") bb(F)_p > 5$, $4(-3)^3 + 27 b^2 != 0$). Set $Q_4(X) = (X^2 - 1)^2$ and $P_4(X) = c Q_4(X) + d_3 X^3 + d_2 X^2 + d_0$ with $d_2 = s d_3$, $d_0 = t d_3$. The derivative numerator $N(X) = P_4'(X)(X^2-1) - 4 X P_4(X)$ factors as $X dot C_2(X)$ where $C_2(X) = -d_3 X^3 - 2 d_2 X^2 - 3 d_3 X - (2 d_2 + 4 d_0)$ is independent of $c$. Whenever $(s, t) in bb(F)_p^2$ satisfies the algebraic curve equation
$ 4 V_"num"(s, t)^2 = b^2 U_"num"(s, t)^3 $
(with $(s+t)^2 != 1$), choosing $d_3 = plus.minus (-b)/3 (u(s,t))/(v(s,t))$ and $c = e_(2 y)/3$ yields an exact polynomial factorization
$ P_4(X)^3 - 3 P_4(X) Q_4(X)^2 + b Q_4(X)^3 = H_3(X)^2 F_6(X), wide H_3 = C_2 / op("lc")(C_2), $
defining a smooth genus-2 curve $C_(2,"deg4"): Y^2 = F_6(X)$ with a primitive degree-4 map $pi_(2,4): C_(2,"deg4") -> E$,
$ pi_(2,4)(X, Y) = ( (P_4(X))/((X^2 - 1)^2),quad (H_3(X) Y)/((X^2 - 1)^3) ). $

== Small-Prime Companion-Curve $(4,4)$-Splitting Certification

To certify that Theorem 2.1 produces genuine primitive $(4,4)$-split Jacobians $op("Jac")(C_(2,"deg4")) tilde.op E times E^((4)')$ (and not $(2,2)$- or $(3,3)$-degeneracies), we count $\# C_2(bb(F)_p)$ on four small prime curves $y^2 = x^3 - 3x + b$ and verify $a_p(E^((4)')) = a_p(C_2) - a_p(E) equiv a_p(E) (mod 4)$, $a_p(E^((4)')) != plus.minus a_p(E)$, and $upright("SL")_2(bb(F)_p)$-invariance of the Mestre--Igusa transvectant invariants:

#table(
  columns: (auto, auto, auto, auto, auto, auto, auto, auto),
  inset: 4pt, align: center,
  [*$p$*], [*$b$*], [*$s$*], [*$a_p(E)$*], [*$a_p(C_2)$*], [*$a_p(E^((4)'))$*], [*$(a_p(E)-a_p(E')) mod 4$*], [*$upright("SL")_2$ Inv.*],

  [1013], [3], [1], [25], [-34], [-59], [0], [PASS],
  [1019], [5], [0], [20], [16], [-4], [0], [PASS],
  [1021], [7], [1], [31], [18], [-13], [0], [PASS],
  [1031], [11], [1], [-22], [-80], [-58], [0], [PASS],
)


== Master Division-Polynomial, 5-Isogeny & Cover Splitting Table (All 5 NIST Curves)

#table(
  columns: (auto, auto, auto, auto, auto, auto, auto, auto),
  inset: 4pt, align: center,
  [*Curve*], [*$(4,4)$ $s$*], [*Poly-4 ($psi_3$)*], [*$psi_2$*], [*$psi_3$*], [*$psi_4^*$*], [*$psi_5$*], [*$Phi_5(X,j)$*],

  [*P-192*], [2], [0], [`[3]`], [`[4]`], [`[6]`], [`[2, 10]`], [`[1, 5]`],
  [*P-224*], [0], [4], [`[3]`], [`[1, 1, 1, 1]`], [`[3, 3]`], [`[3, 3, 3, 3]`], [`[3, 3]`],
  [*P-256*], [2], [1], [`[3]`], [`[1, 3]`], [`[6]`], [`[1, 1, 5, 5]`], [`[1, 5]`],
  [*P-384*], [0], [0], [`[3]`], [`[4]`], [`[6]`], [`[6, 6]`], [`[3, 3]`],
  [*P-521*], [2], [0], [`[3]`], [`[2, 2]`], [`[6]`], [`[1, 1, 5, 5]`], [`[1, 5]`],
)


== Certified Full-Hexadecimal Cover Equations & 5-Isogeny Kernels

Every coefficient below is certified in PARI/GP 2.17.3 (`verify_pari.gp`, 0 failures). Polynomials are listed from constant term $c_0$ to leading term $c_d$.

=== P-192

```
j(E)   = 0xfe40fc48ef4b5633d091b1a2707da063644b08bb896f560b
deg4 s = 2,  t = 0x25292b1edf26a9e338dcca09a76c7ed1d750bc900888d2ef,  sl2_ok = 1,  lifted_pt_ok = 1 (X=0x2)
F4[X^0] = 0x17961806e0b2f15b3cedebe5721010b5eb14a8ffa2b7a2de
F4[X^1] = 0xd5df5261486f7281641ecabe8f1b93f77357d66a082dd284
F4[X^2] = 0xb8732537949a0280527e4028628b4cd743b9129b955ef98b
F4[X^3] = 0x55c1efb4439f37126a4e83a92a948c7f9872820c2e004ef4
F4[X^4] = 0x3f86f598cfbebb3998451e5fb2d863f38e97085323fe075b
F4[X^5] = 0xd15d94fccaf51e41cc7a7f4bb4b876a5f5f149c94d19f68a
F4[X^6] = 0xe97e194ab7fd37764d87934ca5ccc2933757cc940fec7299
MestreInv[0] = 0x67cb9c37079f5e63ad94c94880de8424d7cfc448bbcfc964
MestreInv[1] = 0x497b3c499a6a0e35ca5e22b2ef3f682541b1941b590eab17
MestreInv[2] = 0x9d02bcfb561cdcde8bad69f94586c7a02b63bf424093c3c8
MestreInv[3] = 0x4d3d1f73ef02129dce6da6a8e0e9631edc9cf12f84f0b507
MestreInv[4] = 0xf744a3c6ba10c544f3d0a0665fa3d7f5140a3fd073edcbf
5-Isogeny h5[0] = 0x47d824a1269fe6a4fae3477d9bb11307b2b20aafcdac0557
5-Isogeny h5[1] = 0x1a0b47ef0f0dc7cbc74c49ac50ab9efb3d537993aa363455  (h5[2] = 0x1)
5-Isogeny j(E5) = 0x15c7ce9d3f6f3efc7855e67212c6e9c9d4e606b62c01d215  (Phi_5(j5, j0) == 0 CERTIFIED)
Cyc5 Tangent: lamG = 0x12111a86f713a566839b123ca392b2768f6fade78391ab32
Cyc5 Tangent: c0   = 0x6e06e584da53db7b4b9c58da2aa69b8ac7ca52eaf22b5284
```

=== P-224

```
j(E)   = 0xc55630164a29a17b465f4a532fa010aabe1ffc9fdea639fc47307d75
deg4 s = 0,  t = 0x13a282ed07e55d82e71df58c6e2375c40921cd4d1d9d91e13466b394,  sl2_ok = 1,  lifted_pt_ok = 1 (X=0x2)
F4[X^0] = 0xc9d6ebc684eef0f9cd181f787b3d35667f5fd3dc58690109ff1cf4a
F4[X^1] = 0x45c53a1b6b8ef3d97bac62ad983a205d54ff7179c9588c277f06a1c
F4[X^2] = 0x2bae7068bb8a6dd5fe63801ad79cf05cad6de0e86abc2d3c1b3579e6
F4[X^3] = 0x9608adccb4030cd03a0ab401848957451b512baf7248b8e544ed03cf
F4[X^4] = 0xaeb9c1a2ee29b757f98e006b5e73c172b5b783a1aaf0b4f06cd5e798
F4[X^5] = 0x28185471525a2d5b5b3a052532d1d011837ca97b9a3a2983d986e209
F4[X^6] = 0x7cf4aec5cd60b67e04d57faf79292ee8f7b65d46bfcb784bae5f924f
MestreInv[0] = 0x5acf607151f99576374f1b6f3336c78948332719ddba0b0d6b9074b
MestreInv[1] = 0x8f66ed0fec587b1e63797b637ec247fdc029d62b8f1f525a9b56b6fc
MestreInv[2] = 0xaee144e5803af6f5fcd21eeeaef9e453717034936a90fc1e65fe1796
MestreInv[3] = 0xff36c142d1242455b2f4426b5d926ff0f7208fb507edcc3d5b11024a
MestreInv[4] = 0x6ecc63fe9c8b1b1d167764cd16be81a6c070ad0dbe2e8d7cf71e93be
5-Isogeny over F_p: NONE (Atkin at l=5, splits over F_(p^3))
Cyc5 Tangent: lamG = 0x81894a5cd43e9f735cb032bfb02eac39918bf057099fd7957610f7ef
Cyc5 Tangent: c0   = 0x127bb577b6634229f8f09bf4b57a84bab9a361b47576ed8c6d130119
```

=== P-256

```
j(E)   = 0x1198954424ebb0f8479de43131caece8ee0a9b13a558c21e0b2f74e3fcd36aa3
deg4 s = 2,  t = 0xb5202a0f7648413789a48e744996517dfd859020d3fa49cd979be2e7df193e61,  sl2_ok = 1,  lifted_pt_ok = 1 (X=0x2)
F4[X^0] = 0x44e58e4b61c60f4b0e1d8c7f05ac2618ced33e0835df6bcf47d581e9fb749861
F4[X^1] = 0xb6882243e730a3055dca2a803b59dd824bf688fcca35b3478d6471a18910f638
F4[X^2] = 0xe5926cc3019f919352d75a782ccdd77a1da8244baac2b5c36677e531821b2999
F4[X^3] = 0x2862b7ae7601f5e3a4dd840aee3816b4e2996fec38b01ce0d5719c308653b7c9
F4[X^4] = 0xe281022c972b1c52b626c4f9ce91a872634eeecd2b5adeb9004103fc94018d13
F4[X^5] = 0xf62f2d9c1a06ef3f3c749f5e0c966855dc63035062e328f7bcb4f346bfb00988
F4[X^6] = 0x389be4608efac776bf19711304e56df1c281fa53dc8e7b1907bb5d12db66de23
MestreInv[0] = 0x1c227106532a43dd514ec16d3b8df3206a7dffd5f9b46387bd00af356d8d38ad
MestreInv[1] = 0x43bec1dc15561f41b9a61bf37809164a1ce87a263ba63337cb96b1bcbb8ee88e
MestreInv[2] = 0x85e88d974eafed3b9a50d103e231dfc4ee2400d40ca2f275bffb52b97b016827
MestreInv[3] = 0x8bbe56a7563e9cfcf9a94aa8e9c42e128c91eeff34719ded962098173a73f1b5
MestreInv[4] = 0xa9d1c1157ec0351bd62fbf0ff2e06d07dafaa72bee0a7e9d3e3ae550382e482
5-Isogeny h5[0] = 0x232424c2b2a9948699519033ccd6926f66da016a2af9179d980688dfb2f4307b
5-Isogeny h5[1] = 0x22712064dd85985c7f4be4f3ce06ee262e7b2278ae0ad9edc4ace28871d505b2  (h5[2] = 0x1)
5-Isogeny j(E5) = 0x44ea33bc96fd18c2cb5d1269e80c55a414efe367c406cef722bcd8af1ee4b29a  (Phi_5(j5, j0) == 0 CERTIFIED)
Cyc5 Tangent: lamG = 0xa249bcb3191802d3cb56fc75a8731f848e7b2caf080f3477a4e4d904a671af9d
Cyc5 Tangent: c0   = 0x58d75c5c75b80147410df10bb9f3bb18aee39bcd7d3eec987fea4cdc87fa312d
```

=== P-384

```
j(E)   = 0x518a082af8607c03213839c2b6efae43d5cd8c65cd5865926ed9160babd0375237286aca1f65c23db03a303b04a2855b
deg4 s = 0,  t = 0x43255e0cbd0d8aa3b7540bbc43b557abdbf1f1c34b17cab24ad5714302751e6b16fafb1592cd3eac06b74aa944af711f,  sl2_ok = 1,  lifted_pt_ok = 1 (X=0x2)
F4[X^0] = 0x8f23b6728e6e7905bfcb62001d9f2a1c5c66238b75b484bd3b90f82ec667445b01c73b45accdebcbc28c8f0dce987c1c
F4[X^1] = 0x87979e0d467c83dc7f82a36732e842924f8ecbe7d726b6ac11c3a361d14ac6a57bd5bc2ee746056747f78d1f984f7204
F4[X^2] = 0x5aad46fb34fa32725f35ee8cfa185c9b1c75acc695100e224ebf3c7d7b5446488181d0c20f5ece729a7b833a42a31b8c
F4[X^3] = 0xb289fea3736ccff26bdd7b4023cbbf2bf374438bf697030a9feb9673fd4498d9fb66a58245e00a7766d7a404c6d4eb3d
F4[X^4] = 0x6ab51becd3e8c9c97cd7ba33e861726c71d6b31a544038893afcf1f5ed511923060743093d7b39ca69ee0ce80a8c6e31
F4[X^5] = 0x426bedd3454afcda3eda5d3b961375a097d939d4e8796583c76b0bbaf1bc5431a29f6289aa01c59563a35258b1f40430
F4[X^6] = 0xeff82b0e611168a8e25e345911b6ea2eaa9ef9ac40cfd59913c24a878e032d247b7a8db7d1e394a8308d76533816ad5a
MestreInv[0] = 0xbcf5f54af3561252805a617a60e32ead2bc5009b20895e07ff9b18e450639dd8c3c00ed206f0e0569b29437ca94fdd93
MestreInv[1] = 0xd770a5b47f2a04daf396d3baaa9e6caa3f0f20c1699e738cfe1c69a6da0de585a016dc6fc9f12afd74bc57682d817bbf
MestreInv[2] = 0x135e78be504a616573aeca0854929d06352d6326e87626116ab4f2dd565aecb6b69b3d7ae2e0a3a1acd86c7159cb55f9
MestreInv[3] = 0xc621defcf7db87a77280470719d5acdee69de6ba254c6463983b913aba5833f2d0b38b093146ace1260face874911db5
MestreInv[4] = 0x6331c3ff828d18246323a399b5ca8a47d5f2b24cc16d803c47ed3826bc2c3d9134632ff40495a12bf4fe15a12a65c64f
5-Isogeny over F_p: NONE (Atkin at l=5, splits over F_(p^3))
Cyc5 Tangent: lamG = 0x398e9bb647af27db82eb6364cba7d64252ab4c5d3bfcb59ef3c1276583b9a0aea40fa5894752d433118ffc8f4795bddf
Cyc5 Tangent: c0   = 0xeeb78091ddd61bfa003ca74bf8f1830bc7a01389431d4b3fba078a863dff76da5223e0f490a19f498363c85c1b66d319
```

=== P-521

```
j(E)   = 0x10dec9284c5dafd5ade693a4b878916bbf99b97b51a91684867740b8730466241c32a294645557b3915d9c1a5c1c9cf144f3b79a41c70f8bc76ed5928da5e3f69cd
deg4 s = 2,  t = 0x1cc9484e033f22cb887b5149e0617d3adcdf8507e91c887a62d241315d01badeb618694ca02469e676cc1c7fc3451f09cbfebf91ae52d46180b2ad3de1225600d29,  sl2_ok = 1,  lifted_pt_ok = 1 (X=0x3)
F4[X^0] = 0x7a69258bb03519eec2f0c048b956a7f946d7c9ff28c5b33b26d7f26ba18b19309726da2e1e51f7fcf73d578a0c2495c04d84f1f3295a2f8437b76094c5b2301be8
F4[X^1] = 0x38a57ba5de1885714db7176edbe771e6089d7734d4474b4d2cdb8b78446067291a60ceca1ea287ae4a7244368a8f87cb2b59180c51e8881b279dfe442516e7d397
F4[X^2] = 0x3c96d29b649e622ba061ab0c6c8a3cb0ea06234594dc782409794f5c99c6be7622374d34f207a5d9a0f1761194b78b95f8819ab35990b8a58e6a19a8d0c97b1e41
F4[X^3] = 0xe830aa608f1cf27de00f3b4ba5166071d9dbe19d73f521d658f46b9a52fff72b4f126027e319c89b0db794267ec70ab29520bf5ed54c90ab06b0d78fc960cb5df5
F4[X^4] = 0x1dbc96240d60ab9dc81a86ad902fdee3bd46cd534d74242754bcfb53aca608c6e984d44313b359424b174bb8ee445b0d96b273a378b93756871adfd7cdd2830c732
F4[X^5] = 0x2c3296a0fc2e8d4fdb3ed8f2c537a52c4759071f7ebc21fb14d903d7b11e16b08ee4d595bd85ffc7629dee7bcedd38f067e049a5e68fa57725d781fbea6b16c42c
F4[X^6] = 0x115531e80319ebfb28020b9fce21a96f806cde607f2d5bfce9883bb47a67b54402f84bed7dc32260aa26c0f66abd96acff0dd7c609773c72a4a466e344825c3b8be
MestreInv[0] = 0x110c0a1ef80e0c9a98e80b5f07d0dd5f0a96e6720ef49964fd2ac53ff62f20b641b2dcdf13c613e504451f095dd47c64755590f1917ad3d6c66fa950f46af3640e
MestreInv[1] = 0x1e2cb53b181a8536dbcee95746afeeeff7daa0071a8bee7510e68a25947b22f97c0b4142fc35f3cce80483589c07520a3f0d63d6077858fd9aeb84acb1dcab72033
MestreInv[2] = 0xd61fe22e2ef2f6f1b4b55fda01a572aae357ce1eb037f44b43e4409e748f09662b2c287a69220e3c9ed3d6a167b1a992cef0e3eaf9b5f97dbc47b344213cb460c4
MestreInv[3] = 0x156ed2a4e68e22eb2a9b1b4a0d1d38220ef83c90418d91c1de97fe70acaccb6ca8af232c808ba987443151e57e65d03186e00c8ab9947e05d4c19c6d12667b83f61
MestreInv[4] = 0x1c0344b93d54036024a47efb883f0d61bce9b384a728b68480855c2fb65eccf30c3e2ddd4130975a4c02ded47c5791775c2db17023637e811b4968f30ec4373aabd
5-Isogeny h5[0] = 0xa38e11740988a2ee8e164e69b1d6dd2aa0c109edb61022603401f3ba91a380381251441b75d457ff97fd9c3caeab151a3673bafbb0eb5a631f2da4962e0710b859
5-Isogeny h5[1] = 0x1d80641cad8039caae160caa7d4395d27cf75b81e8ad7a0e5ea437cf9efe0167a4949ae28e4c7580a190cb77bf4f93a881c618016ee539ee6b6d81a71751ef6007d  (h5[2] = 0x1)
5-Isogeny j(E5) = 0x196feeeedea7da948204c3995a6a758a08b2f7e000eca59a42693bc597671b331269e7d3969de25a9fa5d53e7aae6dc494f809190dc498e39c02ead112fa4177fe8  (Phi_5(j5, j0) == 0 CERTIFIED)
Cyc5 Tangent: lamG = 0x347ba3c40c0c430b0802c88f5d36562faf732eef3a40bef18ec2451904506e0ff0405300f0d5bf5f354a0e75f61880f49b9e4c63a204f704634bc157cb01e52c8
Cyc5 Tangent: c0   = 0x1787b12678a2877633735a690c060aa2b3b766b54774fa45912b3c699071339cd80743e9414179c768b2875417ec7be1575e552c339bea2a6435e26362347fe13c9
```


= Lead 2: $X_0(ell^k)$ Modular Curve Towers, Volcanoes & FactorDB Provenance

== FactorDB Provenance for Endomorphism Discriminants $|Delta_pi| = 4p - t_p^2$

Queried live against `factordb.com/api` on 2026-12-21 prior to any factorization analysis:

#table(
  columns: (auto, auto, auto, auto, 1fr),
  inset: 4pt, align: left,
  [*Curve*], [*Bits*], [*Status*], [*FactorDB ID (`fid`)*], [*Small Prime Factors ($<= 20$ digits)*],

  [*P-192*], [194], [`FF`], [`1100000011841749587`], [`5, 11, 31`],
  [*P-224*], [226], [`FF`], [`1100000011841754580`], [`3^3, 29, 79, 7523, 40927, 11549194661`],
  [*P-256*], [258], [`FF`], [`1100000008921609430`], [`3, 5, 456597257999`],
  [*P-384*], [386], [`CF`], [`1100000009049695501`], [`17299349`],
  [*P-521*], [523], [`FF`], [`1100000008400056940`], [`5, 8000067766243453, 1173758523082355533, 41556388089068586871`],
)


#figure(
  image("figures/volcano_towers.svg", width: 98%),
  caption: [Complete $ell <= 97$ splitting and volcano spectrum across all five NIST prime curves. P-224 is uniquely situated at the surface (crater) of a height-1 3-isogeny volcano ($v_3(Delta_pi) = 3$, 4 rational 3-isogenies).]
)

== Certified $X_0(ell^k)$ Tower Walks ($k = 1 dots 4$)

Every step $j_(k-1) -> j_k$ satisfies $Phi_ell(j_k, j_(k-1)) equiv 0 (mod p)$ (100% independently replayed in PARI/GP). Ramified primes ($v_ell(Delta_pi) = 1$) form exact certified 2-cycle involutions $j_0 -> j_1 -> j_0$, whereas every Elkies prime yields 5 distinct non-backtracking $j$-invariants along both conjugate branches $frak(l), overline(frak(l))$.

#table(
  columns: (auto, auto, auto, auto, auto, auto, auto),
  inset: 4pt, align: center,
  [*Curve*], [*$ell$*], [*$v_ell(Delta_pi)$*], [*Type*], [*Branch*], [*Steps*], [*Distinct $j$ / Loop*],

  [*P-192*], [5], [1], [Ramified], [1], [2], [2 (2-cycle)],
  [*P-192*], [11], [1], [Ramified], [1], [2], [2 (2-cycle)],
  [*P-192*], [13], [0], [Elkies], [1], [4], [5 (Loop-free)],
  [*P-192*], [13], [0], [Elkies], [2], [4], [5 (Loop-free)],
  [*P-192*], [23], [0], [Elkies], [1], [4], [5 (Loop-free)],
  [*P-192*], [23], [0], [Elkies], [2], [4], [5 (Loop-free)],
  [*P-224*], [3], [3], [Volcano h=1], [1], [3], [3 (Loop-free)],
  [*P-224*], [3], [3], [Volcano h=1], [2], [2], [2 (2-cycle)],
  [*P-224*], [11], [0], [Elkies], [1], [4], [5 (Loop-free)],
  [*P-224*], [11], [0], [Elkies], [2], [4], [5 (Loop-free)],
  [*P-256*], [3], [1], [Ramified], [1], [2], [2 (2-cycle)],
  [*P-256*], [5], [1], [Ramified], [1], [2], [2 (2-cycle)],
  [*P-256*], [11], [0], [Elkies], [1], [4], [5 (Loop-free)],
  [*P-256*], [11], [0], [Elkies], [2], [4], [5 (Loop-free)],
  [*P-256*], [13], [0], [Elkies], [1], [4], [5 (Loop-free)],
  [*P-256*], [13], [0], [Elkies], [2], [4], [5 (Loop-free)],
  [*P-256*], [17], [0], [Elkies], [1], [4], [5 (Loop-free)],
  [*P-256*], [17], [0], [Elkies], [2], [4], [5 (Loop-free)],
  [*P-256*], [23], [0], [Elkies], [1], [4], [5 (Loop-free)],
  [*P-256*], [23], [0], [Elkies], [2], [4], [5 (Loop-free)],
  [*P-384*], [19], [0], [Elkies], [1], [4], [5 (Loop-free)],
  [*P-384*], [19], [0], [Elkies], [2], [4], [5 (Loop-free)],
  [*P-521*], [5], [1], [Ramified], [1], [2], [2 (2-cycle)],
  [*P-521*], [7], [0], [Elkies], [1], [4], [5 (Loop-free)],
  [*P-521*], [7], [0], [Elkies], [2], [4], [5 (Loop-free)],
  [*P-521*], [13], [0], [Elkies], [1], [4], [5 (Loop-free)],
  [*P-521*], [13], [0], [Elkies], [2], [4], [5 (Loop-free)],
  [*P-521*], [17], [0], [Elkies], [1], [4], [5 (Loop-free)],
  [*P-521*], [17], [0], [Elkies], [2], [4], [5 (Loop-free)],
  [*P-521*], [19], [0], [Elkies], [1], [4], [5 (Loop-free)],
  [*P-521*], [19], [0], [Elkies], [2], [4], [5 (Loop-free)],
)


= Lead 3: Coordinate-Only Pure-IC Cover-Transfer Empirical Audit

== Protocol & 12-Rule Compliance Summary

All three solver arms receive *strictly coordinate-only inputs* $(E, G, x(Q), y(Q))$ with zero access to the secret scalar $d$. Target scalars are generated from a withheld planting key and frozen via SHA-256 pre-solve commitments (`24/24` verified on reveal; output-root SHA-256: `743f1df20058004b39942aa0...`). All `6/6` exceptional-branch unit tests (`X = +-1` ramification, sign-flip negation, inverse addition, point doubling, infinity identity) pass. Operations are charged under one complete boundary: $M_("eq") = M + 0.8 S + 0.05 A + 30 I + 15 L + 30 R$.

#figure(
  image("figures/cost_scaling.svg", width: 92%),
  caption: [Measured median equivalent field multiplications ($log_2 M_("eq")$) across 10-, 12-, and 14-bit NIST-form prime curves ($E: y^2 = x^3 - 3x + b$, 8 paired coordinate-only targets per rung). Degree-3 cover-transfer Cantor IC scales as $O(p^(1.39))$ and is strictly dominated by both direct Semaev $m=2$ and negation-aware Pollard $rho$.]
)

== Rung-by-Rung Empirical Results

#table(
  columns: (auto, auto, auto, auto, auto, auto, auto),
  inset: 4pt, align: center,
  [*Rung*], [*Solved (A/B/C)*], [*Rho $M_("eq")$*], [*Semaev $M_("eq")$*], [*Cover-3 $M_("eq")$*], [*Cover/Rho (95% CI)*], [*Smooth / $2B^2/p^2$*],

  [*10-bit*], [8/8/8], [15,819.6], [53,799.7], [11,204,863.0], [715.5x [205.88, 1931.75]], [1.078x],
  [*12-bit*], [8/8/8], [21,160.2], [205,840.3], [68,552,918.5], [3,417.8x [2570.52, 3774.3]], [1.092x],
  [*14-bit*], [8/8/6], [33,246.8], [654,663.9], [531,961,590.9], [17467.1x [14276.05, 20196.44]], [0.825x],
)


*Scaling Exponents ($log_2 M_("eq")$ per field bit):* Negation-aware Pollard $rho$: `0.268` (approaching $0.500$ asymptotically once the 16-step Teske table amortizes); Direct Semaev $m=2$ on $E$: `0.901` (theoretical $1.000$); Degree-3 Cover-Transfer Cantor IC: `1.392` (theoretical $1.500$ at $B approx p^(1/2)$). Note: 2 of 8 instances at 14-bit were censored at the trial cap (`max_trials`); per Rule 5, censoring is reported transparently and is not mathematical failure.

*Algebraic & Empirical Verdict (`DOMINATED_MECHANISM / SCOPED_NEGATIVE`):* While the degree-3 Kuhn--Frey--Kani pullback $pi_(2,3)^*(R)$ followed by Cantor reduction produces verified, non-tautological relations $[3]R = P_1 + P_2$ on $E(bb(F)_p)$ from coordinate-only inputs, its smoothness probability matches the exact generic genus-2 rate $2B^2/p^2$ ($0.83times$--$1.09times$). Consequently, cover transfer onto $op("Jac")(C_2)$ inherits the full $O(p^(3/2))$ genus-2 index-calculus barrier (at $B tilde.op p^(1/2)$) plus polynomial arithmetic overhead, losing to Pollard $rho$ by four orders of magnitude already at 14 bits.


= Wave 2 Extensions: Leads 4, 5 & 6

== Lead 4: Galois Obstruction to $bb(F)_p$-Rational Richelot $(2,2)$ Descent

Factoring all 10 certified degree-4 $(4,4)$-split sextics $F_6(X)$ over $bb(F)_p[X]$ (5 universal Theorem 2.1 covers + 5 polynomial-map covers) proves an exact Galois obstruction: *0 of 10* admit an $bb(F)_p$-rational Richelot $(2,2)$-isogeny (`[3, 3]` on 8/10 covers; irreducible `[6]` on 2/10 covers). Because $E(bb(F)_p)[2] = {O}$ has irreducible 2-division cubic $psi_2(x)$, the free $C_3$-action of $op("Gal")(bb(F)_(p^3)/bb(F)_p)$ on the 6 Weierstrass points forbids any $bb(F)_p$-rational quadratic factor; Richelot descent requires $bb(F)_(p^3)$ (`[3, 3]`) or $bb(F)_(p^6)$ (`[6]`).

#table(
  columns: (auto, auto, auto, auto),
  inset: 4pt, align: center,
  [*Curve*], [*Cover Type*], [*$F_6(X)$ Partition over $bb(F)_p$*], [*$bb(F)_p$ Richelot $(2,2)$?*],

  [*P-192*], [Universal (Thm 2.1)], [`[3, 3]`], [NO],
  [*P-224*], [Universal (Thm 2.1)], [`[3, 3]`], [NO],
  [*P-224*], [Poly-4 #1], [`[3, 3]`], [NO],
  [*P-224*], [Poly-4 #2], [`[3, 3]`], [NO],
  [*P-224*], [Poly-4 #3], [`[3, 3]`], [NO],
  [*P-224*], [Poly-4 #4], [`[3, 3]`], [NO],
  [*P-256*], [Universal (Thm 2.1)], [`[3, 3]`], [NO],
  [*P-256*], [Poly-4 #1], [`[6]`], [NO],
  [*P-384*], [Universal (Thm 2.1)], [`[6]`], [NO],
  [*P-521*], [Universal (Thm 2.1)], [`[3, 3]`], [NO],
)


== Lead 5: Complete 8-Node P-224 3-Volcano & 30 Certified 8-Step $X_0(ell^8)$ Towers

Mapping the complete 3-isogeny connected component of P-224 ($v_3(Delta_pi) = 3$) certifies a 2-node ramified crater (`j0 <-> j_crater`, each of degree 4) with 3 descending floor leaves (`deg = 1`) hanging off each crater node (*8 nodes total*). Across all 5 NIST curves, all *30* 8-step $X_0(ell^8)$ Elkies walks (up to $ell = 31$) are loop-free (`9` distinct $j$-invariants, $Phi_ell(j_k, j_(k-1)) equiv 0 (mod p)$ verified for all 240 edges).

```
P-224 Crater Node 0 (deg=4): 0xc55630164a29a17b465f4a532fa010aabe1ffc9fdea639fc47307d75
P-224 Crater Node 1 (deg=4): 0x43048c83bb7d2335649775f3d8c5063d93072300292b080c1ef201cd
  Node 0 floor leaves (deg=1): 0x54db34b022c93670..., 0xc00e881582682daa..., 0xc6f4df4376388239...
  Node 1 floor leaves (deg=1): 0x8d84bcdb06b7c8cb..., 0x21e4973b0beefcf5..., 0x97b3b928ca8c1031...
```

== Lead 6: Coordinate-Only Degree-4 $(4,4)$-Split Cover-Transfer IC Benchmark (Arm D)

Using Theorem 2.1 covers $C_(2,"deg4"): Y^2 = F_6(X) -> E$, a single Cantor reduction step reduces the degree-4 fiber $U_4(X) = P_4(X) - x_R (X^2-1)^2$ to a degree-2 divisor $U_2(X)$. Because $pi_(2,4)(infinity_+) + pi_(2,4)(infinity_-) = P_infinity + (-P_infinity) = O$, the infinity divisor cancels identically, yielding verified coordinate-only relations $[4]R = plus.minus P_1 plus.minus P_2$ on $E(bb(F)_p)$. Paired head-to-head on the exact same 16 pre-committed 10- and 12-bit instances as Lead 3:

#table(
  columns: (auto, auto, auto, auto, auto, auto),
  inset: 4pt, align: center,
  [*Rung*], [*Arm D Solved*], [*Cover-4 $M_"eq"$*], [*Cover-4 / Rho*], [*Cover-4 / Cover-3*], [*Smooth / $2 B^2/p^2$*],

  [*10-bit*], [8/8], [8,572,157.8], [514.6x], [0.83x], [1.194x],
  [*12-bit*], [8/8], [88,089,179.1], [4,418.4x], [1.28x], [0.809x],
)


*Verdict (`DOMINATED_MECHANISM / SCOPED_NEGATIVE`):* All `16/16` coordinate-only targets solve and match Arm A on replay, confirming exact $[4]R$ pushforward with infinity cancellation; smoothness remains strictly generic (`1.19x` at 10-bit, `0.81x` at 12-bit) and cost is dominated by Pollard $rho$ by $515 times -> 4418 times$.


= Wave 3 Parallel Extensions: Leads 7, 8 & 9

== Lead 7: Exact Vélu $ell^k$-Isogeny Curve Chains & Base-Point Transport

Computing explicit Vélu curve models $(A_k, B_k)$, kernel polynomials $h_k(x)$, and pushed-forward base points $G_k = (phi_k compose dots compose phi_1)(G) in E_k(bb(F)_p)$ across *23 certified steps* on all five NIST prime curves verifies `[n]G_k == O` (`23/23` `on_ok = 1`, `ord_ok = 1`). Ramified 2-cycles ($ell = 5$ on P-192/256/521, $ell = 3$ on P-256) explicitly return to the original $j$-invariant at step 2 with scaled Weierstrass model.

#table(
  columns: (auto, auto, auto, auto, auto, 1fr),
  inset: 3.5pt, align: center,
  [*Curve*], [*$ell$*], [*Step $k$*], [*$deg h_k$*], [*$[n]G_k=O$*], [*$j(E_k)$ (prefix)*],

  [*P-192*], [5], [1], [2], [PASS], [`0x15c7ce9d3f6f3efc7855e672...`],
  [*P-192*], [5], [2], [2], [PASS], [`0xfe40fc48ef4b5633d091b1a2...`],
  [*P-192*], [5], [3], [2], [PASS], [`0x15c7ce9d3f6f3efc7855e672...`],
  [*P-224*], [3], [1], [1], [PASS], [`0x43048c83bb7d2335649775f3...`],
  [*P-224*], [3], [2], [1], [PASS], [`0x8d84bcdb06b7c8cb0c97b696...`],
  [*P-224*], [3], [3], [1], [PASS], [`0x43048c83bb7d2335649775f3...`],
  [*P-256*], [3], [1], [1], [PASS], [`0x85726f0ba76c40b5df1df6c8...`],
  [*P-256*], [3], [2], [1], [PASS], [`0x1198954424ebb0f8479de431...`],
  [*P-256*], [3], [3], [1], [PASS], [`0x85726f0ba76c40b5df1df6c8...`],
  [*P-256*], [5], [1], [2], [PASS], [`0x44ea33bc96fd18c2cb5d1269...`],
  [*P-256*], [5], [2], [2], [PASS], [`0x1198954424ebb0f8479de431...`],
  [*P-256*], [5], [3], [2], [PASS], [`0x44ea33bc96fd18c2cb5d1269...`],
  [*P-256*], [11], [1], [5], [PASS], [`0x1e83ce42e311c91e26e53422...`],
  [*P-256*], [11], [2], [5], [PASS], [`0xc0ec50b574b7a87606e413e3...`],
  [*P-256*], [11], [3], [5], [PASS], [`0x2fd45326c0e79b1f679ac624...`],
  [*P-384*], [19], [1], [9], [PASS], [`0x5c41a4629955eed756c9114c...`],
  [*P-384*], [19], [2], [9], [PASS], [`0x3d40720fb4d155664ccc7948...`],
  [*P-521*], [5], [1], [2], [PASS], [`0x196feeeedea7da948204c399...`],
  [*P-521*], [5], [2], [2], [PASS], [`0x10dec9284c5dafd5ade693a4...`],
  [*P-521*], [5], [3], [2], [PASS], [`0x196feeeedea7da948204c399...`],
  [*P-521*], [7], [1], [3], [PASS], [`0x6aa6b66b1766ed50c44f8833...`],
  [*P-521*], [7], [2], [3], [PASS], [`0xc40713bf4b23f2fca2006133...`],
  [*P-521*], [7], [3], [3], [PASS], [`0x2150600859383f35300c3a1a...`],
)


== Lead 8: Exact $bb(F)_(p^2)$ $L$-Polynomial Certification of $(4,4)$-Split Jacobians

To certify full $L$-polynomial factorization $L_(C_(2,"deg4"))(T) = L_E(T) L_(E^((4)'))(T)$ (both linear $s_1$ and quadratic $s_2$ coefficients), we count $\# C_2(bb(F)_p)$ and $\# C_2(bb(F)_(p^2))$ directly over $bb(F)_(p^2)$:

#table(
  columns: (auto, auto, auto, auto, auto, auto, auto, auto),
  inset: 4pt, align: center,
  [*$p$*], [*$b$*], [*$a_p(E)$*], [*$a_p(E')$*], [*$(a_p-a_p') mod 4$*], [*$N_2$ (obs)*], [*$N_2$ (pred)*], [*Exact Split*],

  [103], [3], [4], [-4], [0], [10990], [10990], [PASS],
  [107], [1], [-12], [12], [0], [11590], [11590], [PASS],
  [113], [3], [-6], [18], [0], [12862], [12862], [PASS],
)


== Lead 9: Coordinate-Only Genus-3 Cyclic Degree-3 Cover Audit ($C_(3,"deg3"): Z^3 = y - lambda_G x - c_0$)

Across all 16 pre-committed 10- and 12-bit NIST-form instances (32,000 coordinate-only samples), the Theorem 1.10 genus-3 cyclic degree-3 tangent cover exhibits exact lift rate `0.3519` for $p equiv 1 (mod 3)$ (theoretical $1/3$) and `0.9992` for $p equiv 2 (mod 3)$ (theoretical $1.0$). Secant-line hits on $C_(3,"deg3")$ (`2428`) form a strict subset of direct hits on $E$ (`2701`) with zero smoothness enhancement (`DOMINATED_MECHANISM / SCOPED_NEGATIVE`).


= Wave 4 Parallel Extensions: Native Rust Engine, Rank-Ceiling Theorem, Twists & $psi_7, psi_8^*$

== Lead 10: Native Rust Crate (`rust-cover-ic`) & Exact Rank-Ceiling Theorem

We implemented a zero-dependency native Rust crate (`rust-cover-ic/`, `rustc 1.100.1`, `--release`, multi-threaded via `std::thread::scope`, `cargo test --release` PASS) covering exact 64-bit prime-field arithmetic, short Weierstrass EC operations, univariate $bb(F)_p[X]$ polynomial arithmetic, negation-aware Pollard $rho$, direct Semaev $m=2$, and degree-3 cover-transfer Cantor IC.

*Theorem 2.4 (Rank-Ceiling Obstruction for Single-Subvariety Cover-Transfer IC).* Because $pi^*: E(bb(F)_p) -> op("Jac")(C_2)(bb(F)_p)$ is a group homomorphism, the entire pullback subgroup has at most $n/2 approx p/2$ distinct divisor classes modulo ${plus.minus 1}$. Under generic genus-2 smoothness $2 B^2 / p^2$, the *total* number of distinct smooth relations in the entire subgroup is capped at $(p/2)(2 B^2/p^2) = B^2/p < B$ for every non-trivial factor base $B < p$. Exhaustive Rust enumeration across 12- to 16-bit curves confirms this exact ceiling (`0.86x`--`1.13x` of $B^2/p$; rank strictly $< B$ in `12/12` configurations):

#table(
  columns: (auto, auto, auto, auto, auto, auto, auto),
  inset: 3.5pt, align: center,
  [*Bits ($p$)*], [*$B/p$*], [*$B$*], [*Distinct $x_R$*], [*Distinct Rels*], [*Rank ($< B$)*], [*Obs / $(B^2/p)$*],

  [12b (`3847`)], [0.1], [385], [1971], [33], [33], [0.856x],
  [12b (`3847`)], [0.25], [962], [1971], [271], [237], [1.127x],
  [12b (`3847`)], [0.1], [385], [1925], [37], [36], [0.96x],
  [12b (`3847`)], [0.25], [962], [1925], [226], [208], [0.939x],
  [14b (`10337`)], [0.1], [1034], [5160], [103], [103], [0.996x],
  [14b (`10337`)], [0.25], [2584], [5160], [618], [618], [0.957x],
)


== Lead 11: Quadratic-Twist Order $\# E^t(bb(F)_p) = p + 1 + t_p$ FactorDB Census

#table(
  columns: (auto, auto, auto, auto, 1fr),
  inset: 4pt, align: left,
  [*Curve*], [*Bits*], [*Status*], [*FactorDB ID (`fid`)*], [*Small Factors / Max Prime Digits*],

  [*P-192*], [193], [`FF`], [`1100000003630393839`], [`23` | max 29d],
  [*P-224*], [225], [`FF`], [`1100000008492206957`], [`3^2, 11, 47, 3015283, 40375823, 267983539294927` | max 36d],
  [*P-256*], [256], [`FF`], [`1100000001282410061`], [`3, 5, 13, 179` | max 73d],
  [*P-384*], [385], [`P`], [`1100000011841756057`], [`(prime twist!)` | max 116d],
  [*P-521*], [522], [`FF`], [`1100000004672387685`], [`5, 7, 69697531, 635884237` | max 139d],
)


== Lead 12: Higher Division-Polynomial Splitting ($psi_7, Phi_7, psi_8^*$)

#table(
  columns: (auto, 1fr, auto, 1fr),
  inset: 3.5pt, align: left,
  [*Curve*], [*$psi_7$ (deg 24)*], [*$Phi_7(X,j)$ (deg 8)*], [*$psi_8^*$ (deg 24)*],

  [*P-192*], [`[24]`], [`[8]`], [`[12, 12]`],
  [*P-224*], [`[12, 12]`], [`[4, 4]`], [`[6, 6, 6, 6]`],
  [*P-256*], [`[8, 8, 8]`], [`[8]`], [`[12, 12]`],
  [*P-384*], [`[8, 8, 8]`], [`[8]`], [`[12, 12]`],
  [*P-521*], [`[1, 1, 1, 3, 6, 6, 6]`], [`[1, 1, 6]`], [`[12, 12]`],
)


= Wave 5 Parallel Extensions: Rust `cover4` & Multi-Cover Union (Theorem 2.5), 16--20b Rho & $op("GL")_2(bb(F)_ell)$

== Lead 13: Native Rust Deg-4 Rank-Ceiling & 16--20 Bit Pollard $rho$ Asymptotics

All 4 Theorem 2.1 deg-4 identities verified natively in `rust-cover-ic/src/cover4.rs` (`verify_identity() == true`), confirming Theorem 2.4 (`rank < B`) on $(4,4)$-split covers as well. Native multi-threaded Pollard $rho$ across 16-, 18-, and 20-bit NIST-form curves:

#table(
  columns: (auto, auto, auto, auto, auto),
  inset: 3.5pt, align: center,
  [*Rung*], [*$p$*], [*Solved*], [*Median $M_"eq"$*], [*$log_2(M_"eq")$*],

  [16-bit], [`59723`], [4/4], [42,003.2], [15.358],
  [18-bit], [`155461`], [4/4], [51,943.7], [15.665],
  [20-bit], [`635639`], [4/4], [52,079.7], [15.668],
)


== Lead 14: Theorem 2.5 — Multi-Cover Shared-Factor-Base Union Conservation (`galois_sieve.rs`)

Uniting degree-3 and degree-4 covers onto *one shared factor base* $cal(F)_E subset E(bb(F)_p)$ ($B_E = 0.25 p$) confirms linear additivity ($op("rank")_"union" approx op("rank")_3 + op("rank")_4$, strictly $< B_E$) with zero super-additive synergy:

#table(
  columns: (auto, auto, auto, auto, auto, auto, auto),
  inset: 3.5pt, align: center,
  [*$p$*], [*$B_E$*], [*Rels (deg-3)*], [*Rels (deg-4)*], [*Rank 3*], [*Rank 4*], [*Union Rank ($< B_E$)*],

  [`641`], [160], [40], [47], [40], [37], [76],
  [`587`], [147], [27], [32], [27], [30], [55],
  [`881`], [220], [53], [56], [53], [46], [99],
  [`709`], [177], [46], [48], [41], [41], [82],
)


== Lead 15: Frobenius Order in $op("GL")_2(bb(F)_ell)$ ($ell in {2,3,5,7,11,13}$) & $Phi_(11), Phi_(13)$

#table(
  columns: (auto, auto, 1fr, 1fr),
  inset: 3.5pt, align: left,
  [*Curve*], [*Frob Orders $[2,3,5,7,11,13]$*], [*$Phi_(11)(X,j)$*], [*$Phi_(13)(X,j)$*],

  [*P-192*], [`[3, 8, 20, 48, 55, 12]`], [`[1, 11]`], [`[1, 1, 3, 3, 3, 3]`],
  [*P-224*], [`[3, 6, 6, 24, 10, 21]`], [`[1, 1, 10]`], [`[7, 7]`],
  [*P-256*], [`[3, 6, 10, 16, 10, 4]`], [`[1, 1, 5, 5]`], [`[1, 1, 4, 4, 4]`],
  [*P-384*], [`[3, 8, 12, 16, 40, 28]`], [`[4, 4, 4]`], [`[7, 7]`],
  [*P-521*], [`[3, 4, 10, 6, 6, 12]`], [`[3, 3, 3, 3]`], [`[1, 1, 12]`],
)


= Waves 6--10 Master Summary (Leads 16--30) & Pull Request Ledger

All ten waves (30 certified leads) executed in parallel with a zero-dependency 10-module native Rust crate (`rust-cover-ic/`, `cargo test --release` PASS, `wave10_master_audit`: `ALL_10_RUST_MODULES_PASS`) and PARI/GP 2.17.3 certifications, logged across dedicated PRs all passing `prepush_research_gate.py` (`STATUS: OK`):

#table(
  columns: (auto, auto, 1fr, auto),
  inset: 4pt, align: left,
  [*Wave*], [*Leads*], [*Key Certified Deliverables*], [*PR*],
  [*Waves 1--5*], [1--15], [Thm 2.1 $(4,4)$ covers, $X_0(ell^8)$, P-224 volcano, Richelot obstruction, Rust `cover_ic`/`cover4`/`galois_sieve`, Thm 2.4 & 2.5, $bb(F)_(p^2)$ $L$-poly, twist FactorDB], [PR \#3],
  [*Wave 6*], [16--18], [Rust `cover2_bielliptic.rs` Rank-Ceiling (12--16b), $Phi_(17)/Phi_(19)$ & $op("GL")_2(bb(F)_ell)$ ($ell <= 31$), P-521 $bb(F)_(p^2)$ 3-isogenies], [PR \#7],
  [*Wave 7*], [19--21], [Rust `tower_walk.rs` 16--22b DP Pollard $rho$ (`16/16` solved up to $p = 3.91 times 10^6$), 16-step $X_0(ell^(16))$ towers (`160/160` edges), 77 deg-4 covers in $s in [0..15]$], [PR \#9],
  [*Wave 8*], [22--24], [Rust `semaev_m3.rs` direct $S_3$ benchmark (`12/12` solved, `0.018s`), $p plus.minus 1$ FactorDB census, 5/5 $alpha_"unit" (mod p^3)$ Hensel lifts], [PR \#10],
  [*Wave 9*], [25--27], [Rust `k_cover_union.rs` $k=1..5$ linear rank additivity (`0.015s`), MOV $k > 1000$ (`5/5`), cyclotomic Weil-pairing degrees], [PR \#11],
  [*Wave 10*], [28--30], [Rust `wave10_master_audit` (`ALL_10_RUST_MODULES_PASS`), 10-wave SHA-256 master certificate (`28` JSON artifacts), Master Monograph PDF], [Wave 10 PR],
)

= Appendix A: Independent Replay Verification Certificate (All 10 Waves / Leads 1--30)

```
Status:                        ALL_PASS
PARI/GP Algebraic/Tower Checks: 416 passed, 0 failed
Rust Crate cargo test:         PASS (1/1, release) (48 native solves, 12 exhaustive Rank-Ceiling checks)
Lead 7 Velu Chain Steps:       23/23 PASS
Lead 8 F_(p^2) L-Poly Splits:  3/3 PASS
Total Python ECDLP Replays:    86/86 PASS
SHA-256 data/lead1_covers_44_55.json: 72f806f4c4c9fb390cc53ef33135d54c86e9da4f8dbd3acd66627c44eddfe71f
SHA-256 data/lead2_towers.json: 5d76c52890cbec9feae91bce582d2aab273d6370421ebc2286a0da618091b283
SHA-256 data/lead2_factordb.json: 3748eeeccf8095471295b21b0e929535b542fbd3c0069902151124b256b4a1e3
SHA-256 data/lead3_pure_ic_cover_bench.json: 0372f87deea366b72f0bea1b9f70dafba246343c17ff23d4d77dd756f2ae835a
SHA-256 data/lead4_5_richelot_towers.json: 4b49f94e58dfffe94a46c2292deac3937c47259449773c2d07db9ba676de11ce
SHA-256 data/lead6_deg4_cover_bench.json: b749c37c8bcb7e1575a026eded2a530712ebc0ebbf3a51fcade7f6fa3cecb796
SHA-256 data/lead7_velu_chains.json: 23e47feadced1c93dbc30887fc155e2cfce14974178133236d8f783b869c8422
SHA-256 data/lead8_lpoly_cert.json: 1ec555b2b29d4fdb745ccf6c0a17fd2af0dee193d080d3f9c8c4a7068aedceb2
SHA-256 data/lead9_genus3_cyclic_audit.json: d6079125e3414d459be9a3f672c1f3dedebdd49cee86f182c7d6f7724a899e86
SHA-256 data/lead10_rust_scaling_bench.json: 6314e9ddfe8a4fd9764701ce173de3c2ac132e0c3d9450ec7bb946622a702419
SHA-256 data/lead11_twist_factordb.json: 5f586eff4d50917d4bd734ffb49ec67c775ee347b62c6be87988a6590daf4e16
SHA-256 data/lead12_psi78.json: 4a12a17c1dc86f7e006f8c4282635aae50857c353e8cad3445fe3867a7f3d40b
```
