# Closed-relation-only replay results

All outcomes are `[pcc:unverified]`. Only admitted matched cells enter paired ratios.
Reproduction: PASS for all 48 corrected full baselines and all 48 full/closure document pairs.

## Summary

| Comparison | Pairs | Closure lower / higher / ties | Median closure/full | Matched aggregate | Exact sign-test p |
|---|---:|---:|---:|---:|---:|
| D0C / D0 | 24 | 24 / 0 / 0 | 0.8874630322904178 | 0.9394576999062505 | 1.1920928955078125e-07 |
| P8C / P8 | 21 | 21 / 0 / 0 | 0.884720784276126 | 0.9285921432476129 | 9.5367431640625e-07 |

D0 saves 29,091,192 work (480,510,188 to 451,418,996). P8 saves 16,584,039
(232,243,898 to 215,659,859). These savings exactly equal the independent-replay reduction;
producer work and replay documents are unchanged. No closure cell changes admission: D0/D0C have
24 each and P8/P8C have 21 each; all three 26-bit P8 pairs are cap-censored.

Finite OLS exponents are D0 1.915767266, D0C 1.972927574, P8 1.791117472, and P8C
1.839893376. This is a constant-factor engineering reduction at the measured toy sizes, not an
asymptotic or sub-rho result.

## Exact cells

| bits | seed | arm | B | rank | producer work | replay work | total work | mode | admitted |
|---:|---:|---|---:|---:|---:|---:|---:|---|---|
| 12 | 11 | d0 | 15 | 16 | 101939 | 74270 | 176209 | full | True |
| 12 | 11 | d0c | 15 | 16 | 101939 | 38841 | 140780 | closed_relations | True |
| 12 | 11 | p8 | 15 | 16 | 257477 | 212755 | 470232 | full | True |
| 12 | 11 | p8c | 15 | 16 | 257477 | 137981 | 395458 | closed_relations | True |
| 12 | 23 | d0 | 16 | 17 | 125123 | 94484 | 219607 | full | True |
| 12 | 23 | d0c | 16 | 17 | 125123 | 51732 | 176855 | closed_relations | True |
| 12 | 23 | p8 | 16 | 17 | 146628 | 109926 | 256554 | full | True |
| 12 | 23 | p8c | 16 | 17 | 146628 | 62255 | 208883 | closed_relations | True |
| 12 | 37 | d0 | 16 | 17 | 105564 | 74927 | 180491 | full | True |
| 12 | 37 | d0c | 16 | 17 | 105564 | 33491 | 139055 | closed_relations | True |
| 12 | 37 | p8 | 16 | 17 | 244438 | 196251 | 440689 | full | True |
| 12 | 37 | p8c | 16 | 17 | 244438 | 123975 | 368413 | closed_relations | True |
| 14 | 11 | d0 | 23 | 24 | 347887 | 275096 | 622983 | full | True |
| 14 | 11 | d0c | 23 | 24 | 347887 | 176393 | 524280 | closed_relations | True |
| 14 | 11 | p8 | 23 | 24 | 234094 | 169624 | 403718 | full | True |
| 14 | 11 | p8c | 23 | 24 | 234094 | 94921 | 329015 | closed_relations | True |
| 14 | 23 | d0 | 22 | 23 | 415603 | 338948 | 754551 | full | True |
| 14 | 23 | d0c | 22 | 23 | 415603 | 210890 | 626493 | closed_relations | True |
| 14 | 23 | p8 | 22 | 23 | 536947 | 452111 | 989058 | full | True |
| 14 | 23 | p8c | 22 | 23 | 536947 | 317529 | 854476 | closed_relations | True |
| 14 | 37 | d0 | 24 | 25 | 276000 | 200270 | 476270 | full | True |
| 14 | 37 | d0c | 24 | 25 | 276000 | 111155 | 387155 | closed_relations | True |
| 14 | 37 | p8 | 24 | 25 | 322723 | 245295 | 568018 | full | True |
| 14 | 37 | p8c | 24 | 25 | 322723 | 154107 | 476830 | closed_relations | True |
| 16 | 11 | d0 | 40 | 41 | 705320 | 508590 | 1213910 | full | True |
| 16 | 11 | d0c | 40 | 41 | 705320 | 325331 | 1030651 | closed_relations | True |
| 16 | 11 | p8 | 40 | 41 | 1198445 | 942163 | 2140608 | full | True |
| 16 | 11 | p8c | 40 | 41 | 1198445 | 672136 | 1870581 | closed_relations | True |
| 16 | 23 | d0 | 33 | 34 | 429705 | 302344 | 732049 | full | True |
| 16 | 23 | d0c | 33 | 34 | 429705 | 187991 | 617696 | closed_relations | True |
| 16 | 23 | p8 | 33 | 34 | 882101 | 696405 | 1578506 | full | True |
| 16 | 23 | p8c | 33 | 34 | 882101 | 471518 | 1353619 | closed_relations | True |
| 16 | 37 | d0 | 33 | 34 | 474240 | 338342 | 812582 | full | True |
| 16 | 37 | d0c | 33 | 34 | 474240 | 211220 | 685460 | closed_relations | True |
| 16 | 37 | p8 | 33 | 34 | 654005 | 498233 | 1152238 | full | True |
| 16 | 37 | p8c | 33 | 34 | 654005 | 347165 | 1001170 | closed_relations | True |
| 18 | 11 | d0 | 63 | 64 | 2142649 | 1577938 | 3720587 | full | True |
| 18 | 11 | d0c | 63 | 64 | 2142649 | 1115652 | 3258301 | closed_relations | True |
| 18 | 11 | p8 | 63 | 64 | 2073960 | 1493049 | 3567009 | full | True |
| 18 | 11 | p8c | 63 | 64 | 2073960 | 1081847 | 3155807 | closed_relations | True |
| 18 | 23 | d0 | 60 | 61 | 2067609 | 1560632 | 3628241 | full | True |
| 18 | 23 | d0c | 60 | 61 | 2067609 | 1138676 | 3206285 | closed_relations | True |
| 18 | 23 | p8 | 60 | 61 | 1807938 | 1281224 | 3089162 | full | True |
| 18 | 23 | p8c | 60 | 61 | 1807938 | 926219 | 2734157 | closed_relations | True |
| 18 | 37 | d0 | 60 | 61 | 3219934 | 2606384 | 5826318 | full | True |
| 18 | 37 | d0c | 60 | 61 | 3219934 | 1874822 | 5094756 | closed_relations | True |
| 18 | 37 | p8 | 60 | 61 | 1820837 | 1284069 | 3104906 | full | True |
| 18 | 37 | p8c | 60 | 61 | 1820837 | 903294 | 2724131 | closed_relations | True |
| 20 | 11 | d0 | 93 | 94 | 3530274 | 2358796 | 5889070 | full | True |
| 20 | 11 | d0c | 93 | 94 | 3530274 | 1718205 | 5248479 | closed_relations | True |
| 20 | 11 | p8 | 93 | 94 | 4034762 | 2740259 | 6775021 | full | True |
| 20 | 11 | p8c | 93 | 94 | 4034762 | 2048056 | 6082818 | closed_relations | True |
| 20 | 23 | d0 | 96 | 97 | 5546783 | 4093295 | 9640078 | full | True |
| 20 | 23 | d0c | 96 | 97 | 5546783 | 3098690 | 8645473 | closed_relations | True |
| 20 | 23 | p8 | 96 | 97 | 6067624 | 4520999 | 10588623 | full | True |
| 20 | 23 | p8c | 96 | 97 | 6067624 | 3595970 | 9663594 | closed_relations | True |
| 20 | 37 | d0 | 96 | 97 | 5729593 | 4296409 | 10026002 | full | True |
| 20 | 37 | d0c | 96 | 97 | 5729593 | 3379273 | 9108866 | closed_relations | True |
| 20 | 37 | p8 | 96 | 97 | 7077516 | 5504671 | 12582187 | full | True |
| 20 | 37 | p8c | 96 | 97 | 7077516 | 4582282 | 11659798 | closed_relations | True |
| 22 | 11 | d0 | 154 | 155 | 21980604 | 17793835 | 39774439 | full | True |
| 22 | 11 | d0c | 154 | 155 | 21980604 | 15295228 | 37275832 | closed_relations | True |
| 22 | 11 | p8 | 154 | 155 | 15206683 | 11031639 | 26238322 | full | True |
| 22 | 11 | p8c | 154 | 155 | 15206683 | 9237375 | 24444058 | closed_relations | True |
| 22 | 23 | d0 | 133 | 134 | 10427507 | 7571717 | 17999224 | full | True |
| 22 | 23 | d0c | 133 | 134 | 10427507 | 6082416 | 16509923 | closed_relations | True |
| 22 | 23 | p8 | 133 | 134 | 9138607 | 6355437 | 15494044 | full | True |
| 22 | 23 | p8c | 133 | 134 | 9138607 | 5183132 | 14321739 | closed_relations | True |
| 22 | 37 | d0 | 135 | 136 | 7759491 | 5079613 | 12839104 | full | True |
| 22 | 37 | d0c | 135 | 136 | 7759491 | 4014693 | 11774184 | closed_relations | True |
| 22 | 37 | p8 | 135 | 136 | 10497031 | 7500084 | 17997115 | full | True |
| 22 | 37 | p8c | 135 | 136 | 10497031 | 6205789 | 16702820 | closed_relations | True |
| 24 | 11 | d0 | 221 | 222 | 17347041 | 9591564 | 26938605 | full | True |
| 24 | 11 | d0c | 221 | 222 | 17347041 | 7608163 | 24955204 | closed_relations | True |
| 24 | 11 | p8 | 221 | 222 | 27162729 | 18117241 | 45279970 | full | True |
| 24 | 11 | p8c | 221 | 222 | 27162729 | 15529277 | 42692006 | closed_relations | True |
| 24 | 23 | d0 | 254 | 255 | 22382518 | 11984579 | 34367097 | full | True |
| 24 | 23 | d0c | 254 | 255 | 22382518 | 9653615 | 32036133 | closed_relations | True |
| 24 | 23 | p8 | 254 | 255 | 26738960 | 15810773 | 42549733 | full | True |
| 24 | 23 | p8c | 254 | 255 | 26738960 | 13320644 | 40059604 | closed_relations | True |
| 24 | 37 | d0 | 231 | 232 | 28310372 | 18862417 | 47172789 | full | True |
| 24 | 37 | d0c | 231 | 232 | 28310372 | 15998043 | 44308415 | closed_relations | True |
| 24 | 37 | p8 | 231 | 232 | 22942773 | 14035412 | 36978185 | full | True |
| 24 | 37 | p8c | 231 | 232 | 22942773 | 11618109 | 34560882 | closed_relations | True |
| 26 | 11 | d0 | 385 | 386 | 58657701 | 29803102 | 88460803 | full | True |
| 26 | 11 | d0c | 385 | 386 | 58657701 | 25917265 | 84574966 | closed_relations | True |
| 26 | 11 | p8 | 385 | 386 | 69381551 | 40010162 | 109391713 | full | False |
| 26 | 11 | p8c | 385 | 386 | 69381551 | 34824254 | 104205805 | closed_relations | False |
| 26 | 23 | d0 | 366 | 367 | 56813272 | 32967956 | 89781228 | full | True |
| 26 | 23 | d0c | 366 | 367 | 56813272 | 28738325 | 85551597 | closed_relations | True |
| 26 | 23 | p8 | 366 | 367 | 83525029 | 56278385 | 139803414 | full | False |
| 26 | 23 | p8c | 366 | 367 | 83525029 | 50201894 | 133726923 | closed_relations | False |
| 26 | 37 | d0 | 336 | 337 | 49956793 | 29301158 | 79257951 | full | True |
| 26 | 37 | d0c | 336 | 337 | 49956793 | 25585364 | 75542157 | closed_relations | True |
| 26 | 37 | p8 | 336 | 337 | 68925932 | 45566008 | 114491940 | full | False |
| 26 | 37 | p8c | 336 | 337 | 68925932 | 40244434 | 109170366 | closed_relations | False |
