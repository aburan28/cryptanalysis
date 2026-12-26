# Jacobian closed-relation replay results

All outcomes are `[pcc:unverified]`. Only admitted matched cells enter paired ratios.
Reproduction: PASS for all 48 affine baselines and all 48 affine/Jacobian document pairs.

## Summary

| Comparison | Pairs | Jacobian lower / higher / ties | Median Jacobian/affine | Matched aggregate | Exact sign-test p |
|---|---:|---:|---:|---:|---:|
| D0J / D0C | 24 | 24 / 0 / 0 | 0.9805672360470430 | 0.9805426774729702 | 1.1920928955078125e-07 |
| P8J / P8C | 21 | 21 / 0 / 0 | 0.9805999211993209 | 0.9811985038903323 | 9.5367431640625e-07 |

D0 saves 8,783,405 work (451,418,996 to 442,635,591). P8 saves 4,054,728
(215,659,859 to 211,605,131). These savings exactly equal the independent-replay reduction;
producer work and documents are unchanged. Every Jacobian replay has zero F_p inversions.
Admission is unchanged: D0C/D0J 24 each and P8C/P8J 21 each, with all three 26-bit P8 pairs
cap-censored.

Finite OLS exponents are D0C 1.972927574, D0J 1.971588544, P8C 1.839893376, and P8J
1.839192041. This is a constant-factor engineering reduction at toy sizes, not an asymptotic or
sub-rho result.

## Exact cells

| bits | seed | arm | B | rank | producer work | replay work | total work | mode | admitted |
|---:|---:|---|---:|---:|---:|---:|---:|---|---|
| 12 | 11 | d0c | 15 | 16 | 101939 | 38841 | 140780 | closed_relations | True |
| 12 | 11 | d0j | 15 | 16 | 101939 | 36866 | 138805 | jacobian_closed_relations | True |
| 12 | 11 | p8c | 15 | 16 | 257477 | 137981 | 395458 | closed_relations | True |
| 12 | 11 | p8j | 15 | 16 | 257477 | 130689 | 388166 | jacobian_closed_relations | True |
| 12 | 23 | d0c | 16 | 17 | 125123 | 51732 | 176855 | closed_relations | True |
| 12 | 23 | d0j | 16 | 17 | 125123 | 49405 | 174528 | jacobian_closed_relations | True |
| 12 | 23 | p8c | 16 | 17 | 146628 | 62255 | 208883 | closed_relations | True |
| 12 | 23 | p8j | 16 | 17 | 146628 | 59309 | 205937 | jacobian_closed_relations | True |
| 12 | 37 | d0c | 16 | 17 | 105564 | 33491 | 139055 | closed_relations | True |
| 12 | 37 | d0j | 16 | 17 | 105564 | 32177 | 137741 | jacobian_closed_relations | True |
| 12 | 37 | p8c | 16 | 17 | 244438 | 123975 | 368413 | closed_relations | True |
| 12 | 37 | p8j | 16 | 17 | 244438 | 119311 | 363749 | jacobian_closed_relations | True |
| 14 | 11 | d0c | 23 | 24 | 347887 | 176393 | 524280 | closed_relations | True |
| 14 | 11 | d0j | 23 | 24 | 347887 | 168040 | 515927 | jacobian_closed_relations | True |
| 14 | 11 | p8c | 23 | 24 | 234094 | 94921 | 329015 | closed_relations | True |
| 14 | 11 | p8j | 23 | 24 | 234094 | 90760 | 324854 | jacobian_closed_relations | True |
| 14 | 23 | d0c | 22 | 23 | 415603 | 210890 | 626493 | closed_relations | True |
| 14 | 23 | d0j | 22 | 23 | 415603 | 197907 | 613510 | jacobian_closed_relations | True |
| 14 | 23 | p8c | 22 | 23 | 536947 | 317529 | 854476 | closed_relations | True |
| 14 | 23 | p8j | 22 | 23 | 536947 | 295924 | 832871 | jacobian_closed_relations | True |
| 14 | 37 | d0c | 24 | 25 | 276000 | 111155 | 387155 | closed_relations | True |
| 14 | 37 | d0j | 24 | 25 | 276000 | 104835 | 380835 | jacobian_closed_relations | True |
| 14 | 37 | p8c | 24 | 25 | 322723 | 154107 | 476830 | closed_relations | True |
| 14 | 37 | p8j | 24 | 25 | 322723 | 145924 | 468647 | jacobian_closed_relations | True |
| 16 | 11 | d0c | 40 | 41 | 705320 | 325331 | 1030651 | closed_relations | True |
| 16 | 11 | d0j | 40 | 41 | 705320 | 307340 | 1012660 | jacobian_closed_relations | True |
| 16 | 11 | p8c | 40 | 41 | 1198445 | 672136 | 1870581 | closed_relations | True |
| 16 | 11 | p8j | 40 | 41 | 1198445 | 635431 | 1833876 | jacobian_closed_relations | True |
| 16 | 23 | d0c | 33 | 34 | 429705 | 187991 | 617696 | closed_relations | True |
| 16 | 23 | d0j | 33 | 34 | 429705 | 176762 | 606467 | jacobian_closed_relations | True |
| 16 | 23 | p8c | 33 | 34 | 882101 | 471518 | 1353619 | closed_relations | True |
| 16 | 23 | p8j | 33 | 34 | 882101 | 442823 | 1324924 | jacobian_closed_relations | True |
| 16 | 37 | d0c | 33 | 34 | 474240 | 211220 | 685460 | closed_relations | True |
| 16 | 37 | d0j | 33 | 34 | 474240 | 195190 | 669430 | jacobian_closed_relations | True |
| 16 | 37 | p8c | 33 | 34 | 654005 | 347165 | 1001170 | closed_relations | True |
| 16 | 37 | p8j | 33 | 34 | 654005 | 319884 | 973889 | jacobian_closed_relations | True |
| 18 | 11 | d0c | 63 | 64 | 2142649 | 1115652 | 3258301 | closed_relations | True |
| 18 | 11 | d0j | 63 | 64 | 2142649 | 1051601 | 3194250 | jacobian_closed_relations | True |
| 18 | 11 | p8c | 63 | 64 | 2073960 | 1081847 | 3155807 | closed_relations | True |
| 18 | 11 | p8j | 63 | 64 | 2073960 | 1018480 | 3092440 | jacobian_closed_relations | True |
| 18 | 23 | d0c | 60 | 61 | 2067609 | 1138676 | 3206285 | closed_relations | True |
| 18 | 23 | d0j | 60 | 61 | 2067609 | 1079822 | 3147431 | jacobian_closed_relations | True |
| 18 | 23 | p8c | 60 | 61 | 1807938 | 926219 | 2734157 | closed_relations | True |
| 18 | 23 | p8j | 60 | 61 | 1807938 | 880351 | 2688289 | jacobian_closed_relations | True |
| 18 | 37 | d0c | 60 | 61 | 3219934 | 1874822 | 5094756 | closed_relations | True |
| 18 | 37 | d0j | 60 | 61 | 3219934 | 1757228 | 4977162 | jacobian_closed_relations | True |
| 18 | 37 | p8c | 60 | 61 | 1820837 | 903294 | 2724131 | closed_relations | True |
| 18 | 37 | p8j | 60 | 61 | 1820837 | 845376 | 2666213 | jacobian_closed_relations | True |
| 20 | 11 | d0c | 93 | 94 | 3530274 | 1718205 | 5248479 | closed_relations | True |
| 20 | 11 | d0j | 93 | 94 | 3530274 | 1605111 | 5135385 | jacobian_closed_relations | True |
| 20 | 11 | p8c | 93 | 94 | 4034762 | 2048056 | 6082818 | closed_relations | True |
| 20 | 11 | p8j | 93 | 94 | 4034762 | 1913794 | 5948556 | jacobian_closed_relations | True |
| 20 | 23 | d0c | 96 | 97 | 5546783 | 3098690 | 8645473 | closed_relations | True |
| 20 | 23 | d0j | 96 | 97 | 5546783 | 2899645 | 8446428 | jacobian_closed_relations | True |
| 20 | 23 | p8c | 96 | 97 | 6067624 | 3595970 | 9663594 | closed_relations | True |
| 20 | 23 | p8j | 96 | 97 | 6067624 | 3360586 | 9428210 | jacobian_closed_relations | True |
| 20 | 37 | d0c | 96 | 97 | 5729593 | 3379273 | 9108866 | closed_relations | True |
| 20 | 37 | d0j | 96 | 97 | 5729593 | 3200860 | 8930453 | jacobian_closed_relations | True |
| 20 | 37 | p8c | 96 | 97 | 7077516 | 4582282 | 11659798 | closed_relations | True |
| 20 | 37 | p8j | 96 | 97 | 7077516 | 4356081 | 11433597 | jacobian_closed_relations | True |
| 22 | 11 | d0c | 154 | 155 | 21980604 | 15295228 | 37275832 | closed_relations | True |
| 22 | 11 | d0j | 154 | 155 | 21980604 | 14520904 | 36501508 | jacobian_closed_relations | True |
| 22 | 11 | p8c | 154 | 155 | 15206683 | 9237375 | 24444058 | closed_relations | True |
| 22 | 11 | p8j | 154 | 155 | 15206683 | 8767312 | 23973995 | jacobian_closed_relations | True |
| 22 | 23 | d0c | 133 | 134 | 10427507 | 6082416 | 16509923 | closed_relations | True |
| 22 | 23 | d0j | 133 | 134 | 10427507 | 5716376 | 16143883 | jacobian_closed_relations | True |
| 22 | 23 | p8c | 133 | 134 | 9138607 | 5183132 | 14321739 | closed_relations | True |
| 22 | 23 | p8j | 133 | 134 | 9138607 | 4869267 | 14007874 | jacobian_closed_relations | True |
| 22 | 37 | d0c | 135 | 136 | 7759491 | 4014693 | 11774184 | closed_relations | True |
| 22 | 37 | d0j | 135 | 136 | 7759491 | 3773582 | 11533073 | jacobian_closed_relations | True |
| 22 | 37 | p8c | 135 | 136 | 10497031 | 6205789 | 16702820 | closed_relations | True |
| 22 | 37 | p8j | 135 | 136 | 10497031 | 5830870 | 16327901 | jacobian_closed_relations | True |
| 24 | 11 | d0c | 221 | 222 | 17347041 | 7608163 | 24955204 | closed_relations | True |
| 24 | 11 | d0j | 221 | 222 | 17347041 | 7250975 | 24598016 | jacobian_closed_relations | True |
| 24 | 11 | p8c | 221 | 222 | 27162729 | 15529277 | 42692006 | closed_relations | True |
| 24 | 11 | p8j | 221 | 222 | 27162729 | 14812050 | 41974779 | jacobian_closed_relations | True |
| 24 | 23 | d0c | 254 | 255 | 22382518 | 9653615 | 32036133 | closed_relations | True |
| 24 | 23 | d0j | 254 | 255 | 22382518 | 9168735 | 31551253 | jacobian_closed_relations | True |
| 24 | 23 | p8c | 254 | 255 | 26738960 | 13320644 | 40059604 | closed_relations | True |
| 24 | 23 | p8j | 254 | 255 | 26738960 | 12679696 | 39418656 | jacobian_closed_relations | True |
| 24 | 37 | d0c | 231 | 232 | 28310372 | 15998043 | 44308415 | closed_relations | True |
| 24 | 37 | d0j | 231 | 232 | 28310372 | 15095435 | 43405807 | jacobian_closed_relations | True |
| 24 | 37 | p8c | 231 | 232 | 22942773 | 11618109 | 34560882 | closed_relations | True |
| 24 | 37 | p8j | 231 | 232 | 22942773 | 10984935 | 33927708 | jacobian_closed_relations | True |
| 26 | 11 | d0c | 385 | 386 | 58657701 | 25917265 | 84574966 | closed_relations | True |
| 26 | 11 | d0j | 385 | 386 | 58657701 | 24555914 | 83213615 | jacobian_closed_relations | True |
| 26 | 11 | p8c | 385 | 386 | 69381551 | 34824254 | 104205805 | closed_relations | False |
| 26 | 11 | p8j | 385 | 386 | 69381551 | 33004023 | 102385574 | jacobian_closed_relations | False |
| 26 | 23 | d0c | 366 | 367 | 56813272 | 28738325 | 85551597 | closed_relations | True |
| 26 | 23 | d0j | 366 | 367 | 56813272 | 27088994 | 83902266 | jacobian_closed_relations | True |
| 26 | 23 | p8c | 366 | 367 | 83525029 | 50201894 | 133726923 | closed_relations | False |
| 26 | 23 | p8j | 366 | 367 | 83525029 | 47317883 | 130842912 | jacobian_closed_relations | False |
| 26 | 37 | d0c | 336 | 337 | 49956793 | 25585364 | 75542157 | closed_relations | True |
| 26 | 37 | d0j | 336 | 337 | 49956793 | 23748365 | 73705158 | jacobian_closed_relations | True |
| 26 | 37 | p8c | 336 | 337 | 68925932 | 40244434 | 109170366 | closed_relations | False |
| 26 | 37 | p8j | 336 | 337 | 68925932 | 37335562 | 106261494 | jacobian_closed_relations | False |
