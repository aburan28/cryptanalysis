
## q = 5
samples: primary hyp 3000, trig 3000 (singular rejected 913; Weil-inconsistent hyp 0 / trig 0); secondary hyp 10000, trig 10000; aux hyp 30000
LMFDB: 132839 isogeny classes, 47107 with hyp_count>0, H = 156883 hyperelliptic curves, max class 78, sum h^2 = 1008629, r = sum h^2/H^2 = 4.0981e-05 (with replacement), 3.4607e-05 (without)
[primary] support test: trig samples in LMFDB classes with hyp_count=0: 1052/3000; not in LMFDB at all: 0 | hyp samples: in h=0 classes 0, not in LMFDB 0
[secondary] support test: trig samples in LMFDB classes with hyp_count=0: 3588/10000; not in LMFDB at all: 0 | hyp samples: in h=0 classes 0, not in LMFDB 0
aux hyperelliptic sample (n=30000): 31042 colliding pairs, r_hat = 6.8985e-05 (bootstrap sd 1.0e-06, 1.5%)
   ratio r_hat(aux, random models) / r_LMFDB(uniform over isomorphism classes) = 1.6833

### primary sample (N_hyp = 3000, N_trig = 3000); independent hyperelliptic control sample of size 3000
observed: hyp-hyp pairs 329 (r=7.314e-05), trig-trig pairs 139 (r=3.090e-05), hyp-trig pairs 292 (r=3.244e-05); control: ctrl-ctrl pairs 318 (r=7.069e-05), hyp-ctrl pairs 606 (r=6.733e-05)
distinct classes: hyp 2722, trig 2869, control 2726; trig samples whose class contains >=1 hyp sample: 0.0803 (control: 0.1693)
fraction in non-simple (reducible Weil polynomial) classes: trig 0.1857, hyp 0.2350, control 0.2317

| reference r | stat | observed | expected (uniform spread) | obs/exp | Poisson sigma (on obs/exp) | z |
|---|---|---|---|---|---|---|
| LMFDB r (with replacement) | hyp-hyp pairs | 329 | 184.4 | 1.785 | 0.074 | +10.65 |
| LMFDB r (with replacement) | trig-trig pairs | 139 | 184.4 | 0.754 | 0.074 | -3.34 |
| LMFDB r (with replacement) | hyp-trig pairs | 292 | 368.8 | 0.792 | 0.052 | -4.00 |
| LMFDB r (with replacement) | control ctrl-ctrl pairs | 318 | 184.4 | 1.725 | 0.074 | +9.84 |
| LMFDB r (with replacement) | control hyp-ctrl pairs | 606 | 368.8 | 1.643 | 0.052 | +12.35 |
| LMFDB r (without replacement, finite population) | hyp-hyp pairs | 329 | 155.7 | 2.113 | 0.080 | +13.89 |
| LMFDB r (without replacement, finite population) | trig-trig pairs | 139 | 155.7 | 0.893 | 0.080 | -1.34 |
| LMFDB r (without replacement, finite population) | hyp-trig pairs | 292 | 368.8 | 0.792 | 0.052 | -4.00 |
| LMFDB r (without replacement, finite population) | control ctrl-ctrl pairs | 318 | 155.7 | 2.043 | 0.080 | +13.01 |
| LMFDB r (without replacement, finite population) | control hyp-ctrl pairs | 606 | 311.5 | 1.946 | 0.057 | +16.69 |
| aux hyp sample r_hat | hyp-hyp pairs | 329 | 310.3 | 1.060 | 0.057 | +1.06 |
| aux hyp sample r_hat | trig-trig pairs | 139 | 310.3 | 0.448 | 0.057 | -9.73 |
| aux hyp sample r_hat | hyp-trig pairs | 292 | 620.9 | 0.470 | 0.040 | -13.20 |
| aux hyp sample r_hat | control ctrl-ctrl pairs | 318 | 310.3 | 1.025 | 0.057 | +0.44 |
| aux hyp sample r_hat | control hyp-ctrl pairs | 606 | 620.9 | 0.976 | 0.040 | -0.60 |

(e) fraction of trig samples whose class contains >=1 hyp sample: observed 0.0803 (control 0.1693); expected under uniform spread: 0.1106 (with replacement), 0.1116 (without replacement)
(a) distinct classes among the 3000 hyp samples: observed 2722 (control 2726); expected under uniform spread 2828.3
(f) LMFDB class-weighted fraction of reducible Weil polynomials: hyp-weighted 0.0000; uniform over classes with h>0 0.0000; over all classes 0.0000

| statistic | observed | null mean | null sd | null 2.5%% / 97.5%% | null quantile of observed |
|---|---|---|---|---|---|
| hh | 329 | 182.99 | 13.81 | 152.97 / 208.05 | 1.000 |
| nn | 139 | 182.87 | 13.21 | 157.95 / 208.03 | 0.000 |
| hn | 292 | 368.89 | 21.77 | 325.95 / 410.12 | 0.000 |
| dist_h | 2722 | 2829.22 | 11.72 | 2808.00 / 2854.03 | 0.000 |
| dist_n | 2869 | 2829.47 | 11.25 | 2807.97 / 2850.03 | 1.000 |
| frac_partner | 0.0803 | 0.11 | 0.01 | 0.10 / 0.12 | 0.000 |

two-sample chi-square on the trace e1 (trig vs hyp): chi2 = 72.6 (dof 14), p = 6.55e-10; trig vs control hyp: chi2 = 115.7 (dof 14), p = 4.38e-18
trace e1: mean/sd trig 0.205/2.213, hyp 0.067/2.061, control 0.024/2.015

### secondary sample (N_hyp = 10000, N_trig = 10000); independent hyperelliptic control sample of size 10000
observed: hyp-hyp pairs 3329 (r=6.659e-05), trig-trig pairs 1624 (r=3.248e-05), hyp-trig pairs 3013 (r=3.013e-05); control: ctrl-ctrl pairs 3421 (r=6.843e-05), hyp-ctrl pairs 6944 (r=6.944e-05)
distinct classes: hyp 7618, trig 8659, control 7600; trig samples whose class contains >=1 hyp sample: 0.1906 (control: 0.4237)
fraction in non-simple (reducible Weil polynomial) classes: trig 0.1860, hyp 0.2352, control 0.2297

| reference r | stat | observed | expected (uniform spread) | obs/exp | Poisson sigma (on obs/exp) | z |
|---|---|---|---|---|---|---|
| LMFDB r (with replacement) | hyp-hyp pairs | 3329 | 2048.8 | 1.625 | 0.022 | +28.28 |
| LMFDB r (with replacement) | trig-trig pairs | 1624 | 2048.8 | 0.793 | 0.022 | -9.39 |
| LMFDB r (with replacement) | hyp-trig pairs | 3013 | 4098.1 | 0.735 | 0.016 | -16.95 |
| LMFDB r (with replacement) | control ctrl-ctrl pairs | 3421 | 2048.8 | 1.670 | 0.022 | +30.31 |
| LMFDB r (with replacement) | control hyp-ctrl pairs | 6944 | 4098.1 | 1.694 | 0.016 | +44.46 |
| LMFDB r (without replacement, finite population) | hyp-hyp pairs | 3329 | 1730.2 | 1.924 | 0.024 | +38.44 |
| LMFDB r (without replacement, finite population) | trig-trig pairs | 1624 | 1730.2 | 0.939 | 0.024 | -2.55 |
| LMFDB r (without replacement, finite population) | hyp-trig pairs | 3013 | 4098.1 | 0.735 | 0.016 | -16.95 |
| LMFDB r (without replacement, finite population) | control ctrl-ctrl pairs | 3421 | 1730.2 | 1.977 | 0.024 | +40.65 |
| LMFDB r (without replacement, finite population) | control hyp-ctrl pairs | 6944 | 3460.7 | 2.007 | 0.017 | +59.21 |
| aux hyp sample r_hat | hyp-hyp pairs | 3329 | 3448.9 | 0.965 | 0.017 | -2.04 |
| aux hyp sample r_hat | trig-trig pairs | 1624 | 3448.9 | 0.471 | 0.017 | -31.07 |
| aux hyp sample r_hat | hyp-trig pairs | 3013 | 6898.5 | 0.437 | 0.012 | -46.78 |
| aux hyp sample r_hat | control ctrl-ctrl pairs | 3421 | 3448.9 | 0.992 | 0.017 | -0.47 |
| aux hyp sample r_hat | control hyp-ctrl pairs | 6944 | 6898.5 | 1.007 | 0.012 | +0.55 |

(e) fraction of trig samples whose class contains >=1 hyp sample: observed 0.1906 (control 0.4237); expected under uniform spread: 0.3003 (with replacement), 0.3076 (without replacement)
(a) distinct classes among the 10000 hyp samples: observed 7618 (control 7600); expected under uniform spread 8345.3
(f) LMFDB class-weighted fraction of reducible Weil polynomials: hyp-weighted 0.0000; uniform over classes with h>0 0.0000; over all classes 0.0000

| statistic | observed | null mean | null sd | null 2.5%% / 97.5%% | null quantile of observed |
|---|---|---|---|---|---|
| hh | 3329 | 2052.14 | 65.22 | 1933.58 / 2183.10 | 1.000 |
| nn | 1624 | 2046.06 | 58.11 | 1938.00 / 2159.20 | 0.000 |
| hn | 3013 | 4094.76 | 90.16 | 3916.72 / 4273.10 | 0.000 |
| dist_h | 7618 | 8342.68 | 36.19 | 8275.98 / 8415.05 | 0.000 |
| dist_n | 8659 | 8348.15 | 32.02 | 8287.92 / 8408.05 | 1.000 |
| frac_partner | 0.1906 | 0.30 | 0.00 | 0.29 / 0.31 | 0.000 |

two-sample chi-square on the trace e1 (trig vs hyp): chi2 = 282.5 (dof 15), p = 2.41e-51; trig vs control hyp: chi2 = 309.1 (dof 15), p = 7.32e-57
trace e1: mean/sd trig 0.185/2.193, hyp 0.005/2.051, control 0.008/2.041

## q = 7
samples: primary hyp 3000, trig 3000 (singular rejected 551; Weil-inconsistent hyp 0 / trig 0); secondary hyp 10000, trig 10000; aux hyp 30000
aux hyperelliptic sample (n=30000): 5547 colliding pairs, r_hat = 1.2327e-05 (bootstrap sd 4.2e-07, 3.4%)

### primary sample (N_hyp = 3000, N_trig = 3000); independent hyperelliptic control sample of size 3000
observed: hyp-hyp pairs 65 (r=1.445e-05), trig-trig pairs 16 (r=3.557e-06), hyp-trig pairs 45 (r=5.000e-06); control: ctrl-ctrl pairs 50 (r=1.111e-05), hyp-ctrl pairs 130 (r=1.444e-05)
distinct classes: hyp 2936, trig 2984, control 2951; trig samples whose class contains >=1 hyp sample: 0.0150 (control: 0.0393)
fraction in non-simple (reducible Weil polynomial) classes: trig 0.1190, hyp 0.1593, control 0.1513

| reference r | stat | observed | expected (uniform spread) | obs/exp | Poisson sigma (on obs/exp) | z |
|---|---|---|---|---|---|---|
| aux hyp sample r_hat | hyp-hyp pairs | 65 | 55.5 | 1.172 | 0.134 | +1.28 |
| aux hyp sample r_hat | trig-trig pairs | 16 | 55.5 | 0.289 | 0.134 | -5.30 |
| aux hyp sample r_hat | hyp-trig pairs | 45 | 110.9 | 0.406 | 0.095 | -6.26 |
| aux hyp sample r_hat | control ctrl-ctrl pairs | 50 | 55.5 | 0.902 | 0.134 | -0.73 |
| aux hyp sample r_hat | control hyp-ctrl pairs | 130 | 110.9 | 1.172 | 0.095 | +1.81 |

two-sample chi-square on the trace e1 (trig vs hyp): chi2 = 71.6 (dof 18), p = 2.44e-08; trig vs control hyp: chi2 = 48.1 (dof 18), p = 0.000143
trace e1: mean/sd trig 0.144/2.560, hyp -0.055/2.458, control 0.017/2.536

### secondary sample (N_hyp = 10000, N_trig = 10000); independent hyperelliptic control sample of size 10000
observed: hyp-hyp pairs 621 (r=1.242e-05), trig-trig pairs 265 (r=5.301e-06), hyp-trig pairs 610 (r=6.100e-06); control: ctrl-ctrl pairs 617 (r=1.234e-05), hyp-ctrl pairs 1284 (r=1.284e-05)
distinct classes: hyp 9437, trig 9749, control 9433; trig samples whose class contains >=1 hyp sample: 0.0542 (control: 0.1088)
fraction in non-simple (reducible Weil polynomial) classes: trig 0.1192, hyp 0.1552, control 0.1569

| reference r | stat | observed | expected (uniform spread) | obs/exp | Poisson sigma (on obs/exp) | z |
|---|---|---|---|---|---|---|
| aux hyp sample r_hat | hyp-hyp pairs | 621 | 616.3 | 1.008 | 0.040 | +0.19 |
| aux hyp sample r_hat | trig-trig pairs | 265 | 616.3 | 0.430 | 0.040 | -14.15 |
| aux hyp sample r_hat | hyp-trig pairs | 610 | 1232.7 | 0.495 | 0.028 | -17.74 |
| aux hyp sample r_hat | control ctrl-ctrl pairs | 617 | 616.3 | 1.001 | 0.040 | +0.03 |
| aux hyp sample r_hat | control hyp-ctrl pairs | 1284 | 1232.7 | 1.042 | 0.028 | +1.46 |

two-sample chi-square on the trace e1 (trig vs hyp): chi2 = 281.2 (dof 20), p = 5.51e-48; trig vs control hyp: chi2 = 240.2 (dof 20), p = 1.09e-39
trace e1: mean/sd trig 0.180/2.630, hyp -0.029/2.474, control -0.010/2.489
