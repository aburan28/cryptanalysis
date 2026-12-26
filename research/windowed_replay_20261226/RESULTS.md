# Fixed-window closed-relation replay results

All outcomes are `[pcc:unverified]`. Only admitted matched cells enter paired ratios.
Reproduction: PASS for all 48 binary baselines and all 48 binary/windowed document pairs.

## Summary

| Comparison | Pairs | Windowed lower / higher / ties | Median windowed/binary | Matched aggregate | Exact sign-test p |
|---|---:|---:|---:|---:|---:|
| D0W / D0J | 24 | 24 / 0 / 0 | 0.9803039366327648 | 0.9896398728587553 | 1.1920928955078125e-07 |
| P8W / P8J | 21 | 21 / 0 / 0 | 0.9853935150717515 | 0.9893880645077553 | 9.5367431640625e-07 |

D0 saves 4,585,761 work (442,635,591 to 438,049,830). P8 saves 2,245,540
(211,605,131 to 209,359,591). Savings exactly equal the independent-replay reduction;
producer work and documents are unchanged. Every windowed replay records 28 table additions
and zero inversions. Admission is unchanged: D0J/D0W 24 each and P8J/P8W 21 each, with all
three 26-bit P8 pairs cap-censored.

Finite OLS exponents are D0J 1.971588544, D0W 1.978581796, P8J 1.839192041, and P8W
1.845663006. This is a constant-factor engineering reduction at toy sizes, not an asymptotic or
sub-rho result.

## Exact cells

| bits | seed | arm | B | rank | producer work | replay work | total work | mode | admitted |
|---:|---:|---|---:|---:|---:|---:|---:|---|---|
| 12 | 11 | d0j | 15 | 16 | 101939 | 36866 | 138805 | jacobian_closed_relations | True |
| 12 | 11 | d0w | 15 | 16 | 101939 | 33163 | 135102 | windowed_closed_relations | True |
| 12 | 11 | p8j | 15 | 16 | 257477 | 130689 | 388166 | jacobian_closed_relations | True |
| 12 | 11 | p8w | 15 | 16 | 257477 | 118559 | 376036 | windowed_closed_relations | True |
| 12 | 23 | d0j | 16 | 17 | 125123 | 49405 | 174528 | jacobian_closed_relations | True |
| 12 | 23 | d0w | 16 | 17 | 125123 | 44161 | 169284 | windowed_closed_relations | True |
| 12 | 23 | p8j | 16 | 17 | 146628 | 59309 | 205937 | jacobian_closed_relations | True |
| 12 | 23 | p8w | 16 | 17 | 146628 | 54165 | 200793 | windowed_closed_relations | True |
| 12 | 37 | d0j | 16 | 17 | 105564 | 32177 | 137741 | jacobian_closed_relations | True |
| 12 | 37 | d0w | 16 | 17 | 105564 | 27908 | 133472 | windowed_closed_relations | True |
| 12 | 37 | p8j | 16 | 17 | 244438 | 119311 | 363749 | jacobian_closed_relations | True |
| 12 | 37 | p8w | 16 | 17 | 244438 | 108586 | 353024 | windowed_closed_relations | True |
| 14 | 11 | d0j | 23 | 24 | 347887 | 168040 | 515927 | jacobian_closed_relations | True |
| 14 | 11 | d0w | 23 | 24 | 347887 | 153707 | 501594 | windowed_closed_relations | True |
| 14 | 11 | p8j | 23 | 24 | 234094 | 90760 | 324854 | jacobian_closed_relations | True |
| 14 | 11 | p8w | 23 | 24 | 234094 | 84666 | 318760 | windowed_closed_relations | True |
| 14 | 23 | d0j | 22 | 23 | 415603 | 197907 | 613510 | jacobian_closed_relations | True |
| 14 | 23 | d0w | 22 | 23 | 415603 | 180416 | 596019 | windowed_closed_relations | True |
| 14 | 23 | p8j | 22 | 23 | 536947 | 295924 | 832871 | jacobian_closed_relations | True |
| 14 | 23 | p8w | 22 | 23 | 536947 | 281489 | 818436 | windowed_closed_relations | True |
| 14 | 37 | d0j | 24 | 25 | 276000 | 104835 | 380835 | jacobian_closed_relations | True |
| 14 | 37 | d0w | 24 | 25 | 276000 | 95647 | 371647 | windowed_closed_relations | True |
| 14 | 37 | p8j | 24 | 25 | 322723 | 145924 | 468647 | jacobian_closed_relations | True |
| 14 | 37 | p8w | 24 | 25 | 322723 | 137072 | 459795 | windowed_closed_relations | True |
| 16 | 11 | d0j | 40 | 41 | 705320 | 307340 | 1012660 | jacobian_closed_relations | True |
| 16 | 11 | d0w | 40 | 41 | 705320 | 280846 | 986166 | windowed_closed_relations | True |
| 16 | 11 | p8j | 40 | 41 | 1198445 | 635431 | 1833876 | jacobian_closed_relations | True |
| 16 | 11 | p8w | 40 | 41 | 1198445 | 600376 | 1798821 | windowed_closed_relations | True |
| 16 | 23 | d0j | 33 | 34 | 429705 | 176762 | 606467 | jacobian_closed_relations | True |
| 16 | 23 | d0w | 33 | 34 | 429705 | 164116 | 593821 | windowed_closed_relations | True |
| 16 | 23 | p8j | 33 | 34 | 882101 | 442823 | 1324924 | jacobian_closed_relations | True |
| 16 | 23 | p8w | 33 | 34 | 882101 | 411712 | 1293813 | windowed_closed_relations | True |
| 16 | 37 | d0j | 33 | 34 | 474240 | 195190 | 669430 | jacobian_closed_relations | True |
| 16 | 37 | d0w | 33 | 34 | 474240 | 177757 | 651997 | windowed_closed_relations | True |
| 16 | 37 | p8j | 33 | 34 | 654005 | 319884 | 973889 | jacobian_closed_relations | True |
| 16 | 37 | p8w | 33 | 34 | 654005 | 300513 | 954518 | windowed_closed_relations | True |
| 18 | 11 | d0j | 63 | 64 | 2142649 | 1051601 | 3194250 | jacobian_closed_relations | True |
| 18 | 11 | d0w | 63 | 64 | 2142649 | 989682 | 3132331 | windowed_closed_relations | True |
| 18 | 11 | p8j | 63 | 64 | 2073960 | 1018480 | 3092440 | jacobian_closed_relations | True |
| 18 | 11 | p8w | 63 | 64 | 2073960 | 977008 | 3050968 | windowed_closed_relations | True |
| 18 | 23 | d0j | 60 | 61 | 2067609 | 1079822 | 3147431 | jacobian_closed_relations | True |
| 18 | 23 | d0w | 60 | 61 | 2067609 | 1021477 | 3089086 | windowed_closed_relations | True |
| 18 | 23 | p8j | 60 | 61 | 1807938 | 880351 | 2688289 | jacobian_closed_relations | True |
| 18 | 23 | p8w | 60 | 61 | 1807938 | 844017 | 2651955 | windowed_closed_relations | True |
| 18 | 37 | d0j | 60 | 61 | 3219934 | 1757228 | 4977162 | jacobian_closed_relations | True |
| 18 | 37 | d0w | 60 | 61 | 3219934 | 1626424 | 4846358 | windowed_closed_relations | True |
| 18 | 37 | p8j | 60 | 61 | 1820837 | 845376 | 2666213 | jacobian_closed_relations | True |
| 18 | 37 | p8w | 60 | 61 | 1820837 | 806432 | 2627269 | windowed_closed_relations | True |
| 20 | 11 | d0j | 93 | 94 | 3530274 | 1605111 | 5135385 | jacobian_closed_relations | True |
| 20 | 11 | d0w | 93 | 94 | 3530274 | 1511225 | 5041499 | windowed_closed_relations | True |
| 20 | 11 | p8j | 93 | 94 | 4034762 | 1913794 | 5948556 | jacobian_closed_relations | True |
| 20 | 11 | p8w | 93 | 94 | 4034762 | 1829508 | 5864270 | windowed_closed_relations | True |
| 20 | 23 | d0j | 96 | 97 | 5546783 | 2899645 | 8446428 | jacobian_closed_relations | True |
| 20 | 23 | d0w | 96 | 97 | 5546783 | 2723379 | 8270162 | windowed_closed_relations | True |
| 20 | 23 | p8j | 96 | 97 | 6067624 | 3360586 | 9428210 | jacobian_closed_relations | True |
| 20 | 23 | p8w | 96 | 97 | 6067624 | 3218936 | 9286560 | windowed_closed_relations | True |
| 20 | 37 | d0j | 96 | 97 | 5729593 | 3200860 | 8930453 | jacobian_closed_relations | True |
| 20 | 37 | d0w | 96 | 97 | 5729593 | 3022183 | 8751776 | windowed_closed_relations | True |
| 20 | 37 | p8j | 96 | 97 | 7077516 | 4356081 | 11433597 | jacobian_closed_relations | True |
| 20 | 37 | p8w | 96 | 97 | 7077516 | 4211434 | 11288950 | windowed_closed_relations | True |
| 22 | 11 | d0j | 154 | 155 | 21980604 | 14520904 | 36501508 | jacobian_closed_relations | True |
| 22 | 11 | d0w | 154 | 155 | 21980604 | 14097567 | 36078171 | windowed_closed_relations | True |
| 22 | 11 | p8j | 154 | 155 | 15206683 | 8767312 | 23973995 | jacobian_closed_relations | True |
| 22 | 11 | p8w | 154 | 155 | 15206683 | 8516963 | 23723646 | windowed_closed_relations | True |
| 22 | 23 | d0j | 133 | 134 | 10427507 | 5716376 | 16143883 | jacobian_closed_relations | True |
| 22 | 23 | d0w | 133 | 134 | 10427507 | 5476648 | 15904155 | windowed_closed_relations | True |
| 22 | 23 | p8j | 133 | 134 | 9138607 | 4869267 | 14007874 | jacobian_closed_relations | True |
| 22 | 23 | p8w | 133 | 134 | 9138607 | 4739748 | 13878355 | windowed_closed_relations | True |
| 22 | 37 | d0j | 135 | 136 | 7759491 | 3773582 | 11533073 | jacobian_closed_relations | True |
| 22 | 37 | d0w | 135 | 136 | 7759491 | 3628928 | 11388419 | windowed_closed_relations | True |
| 22 | 37 | p8j | 135 | 136 | 10497031 | 5830870 | 16327901 | jacobian_closed_relations | True |
| 22 | 37 | p8w | 135 | 136 | 10497031 | 5666257 | 16163288 | windowed_closed_relations | True |
| 24 | 11 | d0j | 221 | 222 | 17347041 | 7250975 | 24598016 | jacobian_closed_relations | True |
| 24 | 11 | d0w | 221 | 222 | 17347041 | 6952585 | 24299626 | windowed_closed_relations | True |
| 24 | 11 | p8j | 221 | 222 | 27162729 | 14812050 | 41974779 | jacobian_closed_relations | True |
| 24 | 11 | p8w | 221 | 222 | 27162729 | 14431289 | 41594018 | windowed_closed_relations | True |
| 24 | 23 | d0j | 254 | 255 | 22382518 | 9168735 | 31551253 | jacobian_closed_relations | True |
| 24 | 23 | d0w | 254 | 255 | 22382518 | 8819522 | 31202040 | windowed_closed_relations | True |
| 24 | 23 | p8j | 254 | 255 | 26738960 | 12679696 | 39418656 | jacobian_closed_relations | True |
| 24 | 23 | p8w | 254 | 255 | 26738960 | 12357927 | 39096887 | windowed_closed_relations | True |
| 24 | 37 | d0j | 231 | 232 | 28310372 | 15095435 | 43405807 | jacobian_closed_relations | True |
| 24 | 37 | d0w | 231 | 232 | 28310372 | 14562689 | 42873061 | windowed_closed_relations | True |
| 24 | 37 | p8j | 231 | 232 | 22942773 | 10984935 | 33927708 | jacobian_closed_relations | True |
| 24 | 37 | p8w | 231 | 232 | 22942773 | 10616656 | 33559429 | windowed_closed_relations | True |
| 26 | 11 | d0j | 385 | 386 | 58657701 | 24555914 | 83213615 | jacobian_closed_relations | True |
| 26 | 11 | d0w | 385 | 386 | 58657701 | 24003126 | 82660827 | windowed_closed_relations | True |
| 26 | 11 | p8j | 385 | 386 | 69381551 | 33004023 | 102385574 | jacobian_closed_relations | False |
| 26 | 11 | p8w | 385 | 386 | 69381551 | 32287436 | 101668987 | windowed_closed_relations | False |
| 26 | 23 | d0j | 366 | 367 | 56813272 | 27088994 | 83902266 | jacobian_closed_relations | True |
| 26 | 23 | d0w | 366 | 367 | 56813272 | 26426601 | 83239873 | windowed_closed_relations | True |
| 26 | 23 | p8j | 366 | 367 | 83525029 | 47317883 | 130842912 | jacobian_closed_relations | False |
| 26 | 23 | p8w | 366 | 367 | 83525029 | 46437798 | 129962827 | windowed_closed_relations | False |
| 26 | 37 | d0j | 336 | 337 | 49956793 | 23748365 | 73705158 | jacobian_closed_relations | True |
| 26 | 37 | d0w | 336 | 337 | 49956793 | 23176551 | 73133344 | windowed_closed_relations | True |
| 26 | 37 | p8j | 336 | 337 | 68925932 | 37335562 | 106261494 | jacobian_closed_relations | False |
| 26 | 37 | p8w | 336 | 337 | 68925932 | 36534638 | 105460570 | windowed_closed_relations | False |
