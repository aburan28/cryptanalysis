# Width-8 closed-relation replay results

All outcomes are `[pcc:unverified]`. Only admitted matched cells enter paired ratios.
Reproduction: PASS for all 48 width-4 baselines and all 48 width-4/width-8 document pairs.

## Summary

| Comparison | Pairs | Lower / higher / ties | Median width-8/width-4 | Matched aggregate | Exact sign-test p |
|---|---:|---:|---:|---:|---:|
| D0X / D0W | 24 | 17 / 7 / 0 | 0.9951254303364366 | 0.9944312910702420 | 0.06391465663909912 |
| P8X / P8W | 21 | 15 / 6 / 0 | 0.9977424202145210 | 0.9945046272086001 | 0.0783538818359375 |

D0 saves 2,439,372 work (438,049,830 to 435,610,458). P8 saves 1,150,509
(209,359,591 to 208,209,082). These savings exactly equal the independent-replay reduction;
producer work and documents are unchanged. Wide cells record 508 actual table additions and
zero inversions. Admission is unchanged: D0W/D0X 24 each and P8W/P8X 21 each, with all three
26-bit P8 pairs cap-censored.

| Bits | D0X wins | D0X median | P8X wins | P8X median |
|---:|---:|---:|---:|---:|
| 12 | 0/3 | 1.103834512 | 0/3 | 1.036156182 |
| 14 | 1/3 | 1.004156748 | 0/3 | 1.015411216 |
| 16 | 1/3 | 1.001840499 | 3/3 | 0.990660938 |
| 18 | 3/3 | 0.994239720 | 3/3 | 0.997790865 |
| 20 | 3/3 | 0.995126214 | 3/3 | 0.997193716 |
| 22 | 3/3 | 0.990947740 | 3/3 | 0.993560836 |
| 24 | 3/3 | 0.991589500 | 3/3 | 0.993827021 |

Finite OLS exponents are D0W 1.978581796, D0X 1.958939809, P8W 1.845663006, and P8X
1.831020086. Aggregate ratios are below one but sign tests are inconclusive; this is a mixed
toy engineering result with small-rung regressions, not an asymptotic or sub-rho result.

## Exact cells

| bits | seed | arm | B | rank | producer work | replay work | total work | mode | admitted |
|---:|---:|---|---:|---:|---:|---:|---:|---|---|
| 12 | 11 | d0w | 15 | 16 | 101939 | 33163 | 135102 | windowed_closed_relations | True |
| 12 | 11 | d0x | 15 | 16 | 101939 | 47240 | 149179 | wide_windowed_closed_relations | True |
| 12 | 11 | p8w | 15 | 16 | 257477 | 118559 | 376036 | windowed_closed_relations | True |
| 12 | 11 | p8x | 15 | 16 | 257477 | 130890 | 388367 | wide_windowed_closed_relations | True |
| 12 | 23 | d0w | 16 | 17 | 125123 | 44161 | 169284 | windowed_closed_relations | True |
| 12 | 23 | d0x | 16 | 17 | 125123 | 58163 | 183286 | wide_windowed_closed_relations | True |
| 12 | 23 | p8w | 16 | 17 | 146628 | 54165 | 200793 | windowed_closed_relations | True |
| 12 | 23 | p8x | 16 | 17 | 146628 | 67952 | 214580 | wide_windowed_closed_relations | True |
| 12 | 37 | d0w | 16 | 17 | 105564 | 27908 | 133472 | windowed_closed_relations | True |
| 12 | 37 | d0x | 16 | 17 | 105564 | 41767 | 147331 | wide_windowed_closed_relations | True |
| 12 | 37 | p8w | 16 | 17 | 244438 | 108586 | 353024 | windowed_closed_relations | True |
| 12 | 37 | p8x | 16 | 17 | 244438 | 121350 | 365788 | wide_windowed_closed_relations | True |
| 14 | 11 | d0w | 23 | 24 | 347887 | 153707 | 501594 | windowed_closed_relations | True |
| 14 | 11 | d0x | 23 | 24 | 347887 | 155792 | 503679 | wide_windowed_closed_relations | True |
| 14 | 11 | p8w | 23 | 24 | 234094 | 84666 | 318760 | windowed_closed_relations | True |
| 14 | 11 | p8x | 23 | 24 | 234094 | 94251 | 328345 | wide_windowed_closed_relations | True |
| 14 | 23 | d0w | 22 | 23 | 415603 | 180416 | 596019 | windowed_closed_relations | True |
| 14 | 23 | d0x | 22 | 23 | 415603 | 176616 | 592219 | wide_windowed_closed_relations | True |
| 14 | 23 | p8w | 22 | 23 | 536947 | 281489 | 818436 | windowed_closed_relations | True |
| 14 | 23 | p8x | 22 | 23 | 536947 | 281533 | 818480 | wide_windowed_closed_relations | True |
| 14 | 37 | d0w | 24 | 25 | 276000 | 95647 | 371647 | windowed_closed_relations | True |
| 14 | 37 | d0x | 24 | 25 | 276000 | 103694 | 379694 | wide_windowed_closed_relations | True |
| 14 | 37 | p8w | 24 | 25 | 322723 | 137072 | 459795 | windowed_closed_relations | True |
| 14 | 37 | p8x | 24 | 25 | 322723 | 144158 | 466881 | wide_windowed_closed_relations | True |
| 16 | 11 | d0w | 40 | 41 | 705320 | 280846 | 986166 | windowed_closed_relations | True |
| 16 | 11 | d0x | 40 | 41 | 705320 | 272186 | 977506 | wide_windowed_closed_relations | True |
| 16 | 11 | p8w | 40 | 41 | 1198445 | 600376 | 1798821 | windowed_closed_relations | True |
| 16 | 11 | p8x | 40 | 41 | 1198445 | 582802 | 1781247 | wide_windowed_closed_relations | True |
| 16 | 23 | d0w | 33 | 34 | 429705 | 164116 | 593821 | windowed_closed_relations | True |
| 16 | 23 | d0x | 33 | 34 | 429705 | 166139 | 595844 | wide_windowed_closed_relations | True |
| 16 | 23 | p8w | 33 | 34 | 882101 | 411712 | 1293813 | windowed_closed_relations | True |
| 16 | 23 | p8x | 33 | 34 | 882101 | 399629 | 1281730 | wide_windowed_closed_relations | True |
| 16 | 37 | d0w | 33 | 34 | 474240 | 177757 | 651997 | windowed_closed_relations | True |
| 16 | 37 | d0x | 33 | 34 | 474240 | 178957 | 653197 | wide_windowed_closed_relations | True |
| 16 | 37 | p8w | 33 | 34 | 654005 | 300513 | 954518 | windowed_closed_relations | True |
| 16 | 37 | p8x | 33 | 34 | 654005 | 298436 | 952441 | wide_windowed_closed_relations | True |
| 18 | 11 | d0w | 63 | 64 | 2142649 | 989682 | 3132331 | windowed_closed_relations | True |
| 18 | 11 | d0x | 63 | 64 | 2142649 | 973378 | 3116027 | wide_windowed_closed_relations | True |
| 18 | 11 | p8w | 63 | 64 | 2073960 | 977008 | 3050968 | windowed_closed_relations | True |
| 18 | 11 | p8x | 63 | 64 | 2073960 | 970268 | 3044228 | wide_windowed_closed_relations | True |
| 18 | 23 | d0w | 60 | 61 | 2067609 | 1021477 | 3089086 | windowed_closed_relations | True |
| 18 | 23 | d0x | 60 | 61 | 2067609 | 1003683 | 3071292 | wide_windowed_closed_relations | True |
| 18 | 23 | p8w | 60 | 61 | 1807938 | 844017 | 2651955 | windowed_closed_relations | True |
| 18 | 23 | p8x | 60 | 61 | 1807938 | 838030 | 2645968 | wide_windowed_closed_relations | True |
| 18 | 37 | d0w | 60 | 61 | 3219934 | 1626424 | 4846358 | windowed_closed_relations | True |
| 18 | 37 | d0x | 60 | 61 | 3219934 | 1578735 | 4798669 | wide_windowed_closed_relations | True |
| 18 | 37 | p8w | 60 | 61 | 1820837 | 806432 | 2627269 | windowed_closed_relations | True |
| 18 | 37 | p8x | 60 | 61 | 1820837 | 803247 | 2624084 | wide_windowed_closed_relations | True |
| 20 | 11 | d0w | 93 | 94 | 3530274 | 1511225 | 5041499 | windowed_closed_relations | True |
| 20 | 11 | d0x | 93 | 94 | 3530274 | 1493602 | 5023876 | wide_windowed_closed_relations | True |
| 20 | 11 | p8w | 93 | 94 | 4034762 | 1829508 | 5864270 | windowed_closed_relations | True |
| 20 | 11 | p8x | 93 | 94 | 4034762 | 1817186 | 5851948 | wide_windowed_closed_relations | True |
| 20 | 23 | d0w | 96 | 97 | 5546783 | 2723379 | 8270162 | windowed_closed_relations | True |
| 20 | 23 | d0x | 96 | 97 | 5546783 | 2683072 | 8229855 | wide_windowed_closed_relations | True |
| 20 | 23 | p8w | 96 | 97 | 6067624 | 3218936 | 9286560 | windowed_closed_relations | True |
| 20 | 23 | p8x | 96 | 97 | 6067624 | 3192256 | 9259880 | wide_windowed_closed_relations | True |
| 20 | 37 | d0w | 96 | 97 | 5729593 | 3022183 | 8751776 | windowed_closed_relations | True |
| 20 | 37 | d0x | 96 | 97 | 5729593 | 2979515 | 8709108 | wide_windowed_closed_relations | True |
| 20 | 37 | p8w | 96 | 97 | 7077516 | 4211434 | 11288950 | windowed_closed_relations | True |
| 20 | 37 | p8x | 96 | 97 | 7077516 | 4179754 | 11257270 | wide_windowed_closed_relations | True |
| 22 | 11 | d0w | 154 | 155 | 21980604 | 14097567 | 36078171 | windowed_closed_relations | True |
| 22 | 11 | d0x | 154 | 155 | 21980604 | 13770978 | 35751582 | wide_windowed_closed_relations | True |
| 22 | 11 | p8w | 154 | 155 | 15206683 | 8516963 | 23723646 | windowed_closed_relations | True |
| 22 | 11 | p8x | 154 | 155 | 15206683 | 8337341 | 23544024 | wide_windowed_closed_relations | True |
| 22 | 23 | d0w | 133 | 134 | 10427507 | 5476648 | 15904155 | windowed_closed_relations | True |
| 22 | 23 | d0x | 133 | 134 | 10427507 | 5327815 | 15755322 | wide_windowed_closed_relations | True |
| 22 | 23 | p8w | 133 | 134 | 9138607 | 4739748 | 13878355 | windowed_closed_relations | True |
| 22 | 23 | p8x | 133 | 134 | 9138607 | 4650383 | 13788990 | wide_windowed_closed_relations | True |
| 22 | 37 | d0w | 135 | 136 | 7759491 | 3628928 | 11388419 | windowed_closed_relations | True |
| 22 | 37 | d0x | 135 | 136 | 7759491 | 3546502 | 11305993 | wide_windowed_closed_relations | True |
| 22 | 37 | p8w | 135 | 136 | 10497031 | 5666257 | 16163288 | windowed_closed_relations | True |
| 22 | 37 | p8x | 135 | 136 | 10497031 | 5574637 | 16071668 | wide_windowed_closed_relations | True |
| 24 | 11 | d0w | 221 | 222 | 17347041 | 6952585 | 24299626 | windowed_closed_relations | True |
| 24 | 11 | d0x | 221 | 222 | 17347041 | 6748213 | 24095254 | wide_windowed_closed_relations | True |
| 24 | 11 | p8w | 221 | 222 | 27162729 | 14431289 | 41594018 | windowed_closed_relations | True |
| 24 | 11 | p8x | 221 | 222 | 27162729 | 14174530 | 41337259 | wide_windowed_closed_relations | True |
| 24 | 23 | d0w | 254 | 255 | 22382518 | 8819522 | 31202040 | windowed_closed_relations | True |
| 24 | 23 | d0x | 254 | 255 | 22382518 | 8579979 | 30962497 | wide_windowed_closed_relations | True |
| 24 | 23 | p8w | 254 | 255 | 26738960 | 12357927 | 39096887 | windowed_closed_relations | True |
| 24 | 23 | p8x | 254 | 255 | 26738960 | 12137338 | 38876298 | wide_windowed_closed_relations | True |
| 24 | 37 | d0w | 231 | 232 | 28310372 | 14562689 | 42873061 | windowed_closed_relations | True |
| 24 | 37 | d0x | 231 | 232 | 28310372 | 14172143 | 42482515 | wide_windowed_closed_relations | True |
| 24 | 37 | p8w | 231 | 232 | 22942773 | 10616656 | 33559429 | windowed_closed_relations | True |
| 24 | 37 | p8x | 231 | 232 | 22942773 | 10366833 | 33309606 | wide_windowed_closed_relations | True |
| 26 | 11 | d0w | 385 | 386 | 58657701 | 24003126 | 82660827 | windowed_closed_relations | True |
| 26 | 11 | d0x | 385 | 386 | 58657701 | 23709116 | 82366817 | wide_windowed_closed_relations | True |
| 26 | 11 | p8w | 385 | 386 | 69381551 | 32287436 | 101668987 | windowed_closed_relations | False |
| 26 | 11 | p8x | 385 | 386 | 69381551 | 31908630 | 101290181 | wide_windowed_closed_relations | False |
| 26 | 23 | d0w | 366 | 367 | 56813272 | 26426601 | 83239873 | windowed_closed_relations | True |
| 26 | 23 | d0x | 366 | 367 | 56813272 | 26111188 | 82924460 | wide_windowed_closed_relations | True |
| 26 | 23 | p8w | 366 | 367 | 83525029 | 46437798 | 129962827 | windowed_closed_relations | False |
| 26 | 23 | p8x | 366 | 367 | 83525029 | 45988681 | 129513710 | wide_windowed_closed_relations | False |
| 26 | 37 | d0w | 336 | 337 | 49956793 | 23176551 | 73133344 | windowed_closed_relations | True |
| 26 | 37 | d0x | 336 | 337 | 49956793 | 22878463 | 72835256 | wide_windowed_closed_relations | True |
| 26 | 37 | p8w | 336 | 337 | 68925932 | 36534638 | 105460570 | windowed_closed_relations | False |
| 26 | 37 | p8x | 336 | 337 | 68925932 | 36159241 | 105085173 | wide_windowed_closed_relations | False |
