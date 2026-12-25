## S1-S3 (post hoc, descriptive; not decision rules)
Pooled seconds per rho group operation (median of 42 rhop and rhopa runs): 2.78e-06; range 2.65e-06 - 5.25e-06 (2.0x); pooled seconds per Frobenius application (median of the rhopa runs): 2.7e-07. The pooled wall column applies these two numbers to both models; `rhopa` keeps its 7 Frobenius applications per step.

Registered `total` = linear_algebra.stats.mulmods + field_ops.index_calculus.mul, and `index_calculus.{mul,inv}` = `factor_base.{mul,inv}` + `relations.{mul,inv}` (checked on all 106 runs that carry the three counters), so the factor-base counters are already inside the total and inside the registered S_w; nothing is added twice here. 'ratio at I' = (total + I x inversions) / (model products + I x model inversions): the registered S_w without its 200 x relations term.

| nb | arm | model | total (registered) | factor-base products | FB / total | total / model (registered) | (total − FB products) / model | inversions (index_calculus, incl. FB) / model | ratio at I=8 | at I=32 | at I→∞ | break-even I* | wall s | wall / model wall (registered) | wall / model wall (pooled) |
|---:|:--|:--|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 40 | fold-14 headline `arm2f14_a0.90_L2` | rhopa | 4.12e+07 | 1.2e+07 | 0.303 | 0.241 | 0.168 | 1.27 | 0.52 | 0.86 | 1.27 | 60 | 0.4 | 0.123 | 0.121 |
| 40 | fold-14 headline `arm2f14_a0.90_L2` | rhop | 4.12e+07 | 1.2e+07 | 0.303 | 0.091 | 0.063 | 0.48 | 0.20 | 0.32 | 0.48 | none (below at every I) | 0.4 | 0.071 | 0.077 |
| 40 | fold-2 headline `arm2f_a0.75_L2` | rhopa | 3.67e+08 | 1.2e+07 | 0.034 | 2.147 | 2.075 | 2.94 | 2.36 | 2.63 | 2.94 | n/a | 5.2 | 1.534 | 1.514 |
| 40 | fold-2 headline `arm2f_a0.75_L2` | rhop | 3.67e+08 | 1.2e+07 | 0.034 | 0.811 | 0.784 | 1.11 | 0.89 | 0.99 | 1.11 | 36 | 5.2 | 0.881 | 0.961 |
| 40 | fixed a0.75 `arm2f14_a0.75_L2` | rhopa | 6.88e+07 | 1.2e+07 | 0.182 | 0.402 | 0.329 | 1.44 | 0.68 | 1.02 | 1.44 | 29 | 0.8 | 0.223 | 0.220 |
| 40 | fixed a0.75 `arm2f14_a0.75_L2` | rhop | 6.88e+07 | 1.2e+07 | 0.182 | 0.152 | 0.124 | 0.54 | 0.26 | 0.39 | 0.54 | none (below at every I) | 0.8 | 0.128 | 0.140 |
| 40 | walk `walk` | rhopa | 1.44e+09 | 1.2e+07 | 0.009 | 8.436 | 8.364 | 1.52 | 6.55 | 4.28 | 1.52 | n/a | 6.5 | 1.923 | 1.899 |
| 40 | walk `walk` | rhop | 1.44e+09 | 1.2e+07 | 0.009 | 3.188 | 3.161 | 0.57 | 2.47 | 1.62 | 0.57 | n/a | 6.5 | 1.105 | 1.206 |
| 42 | fold-14 headline `arm2f14_a0.95_L2` | rhopa | 7.16e+07 | 2.5e+07 | 0.344 | 0.217 | 0.142 | 1.26 | 0.50 | 0.85 | 1.26 | 63 | 0.7 | 0.105 | 0.105 |
| 42 | fold-14 headline `arm2f14_a0.95_L2` | rhop | 7.16e+07 | 2.5e+07 | 0.344 | 0.082 | 0.054 | 0.48 | 0.19 | 0.32 | 0.48 | none (below at every I) | 0.7 | 0.067 | 0.067 |
| 42 | fold-2 headline `arm2f_a0.75_L2` | rhopa | 6.61e+08 | 2.4e+07 | 0.037 | 1.999 | 1.925 | 2.71 | 2.19 | 2.42 | 2.71 | n/a | 9.3 | 1.409 | 1.410 |
| 42 | fold-2 headline `arm2f_a0.75_L2` | rhop | 6.61e+08 | 2.4e+07 | 0.037 | 0.756 | 0.728 | 1.02 | 0.83 | 0.92 | 1.02 | 232 | 9.3 | 0.895 | 0.895 |
| 42 | fixed a0.75 `arm2f14_a0.75_L2` | rhopa | 1.17e+08 | 2.5e+07 | 0.210 | 0.355 | 0.280 | 1.39 | 0.64 | 0.98 | 1.39 | 35 | 1.2 | 0.177 | 0.177 |
| 42 | fixed a0.75 `arm2f14_a0.75_L2` | rhop | 1.17e+08 | 2.5e+07 | 0.210 | 0.134 | 0.106 | 0.53 | 0.24 | 0.37 | 0.53 | none (below at every I) | 1.2 | 0.113 | 0.113 |
| 42 | walk `walk` | rhopa | 1.09e+10 | 2.4e+07 | 0.002 | 32.870 | 32.796 | 1.47 | 24.29 | 14.01 | 1.47 | n/a | 63.5 | 9.620 | 9.622 |
| 42 | walk `walk` | rhop | 1.09e+10 | 2.4e+07 | 0.002 | 12.424 | 12.396 | 0.56 | 9.18 | 5.29 | 0.56 | n/a | 63.5 | 6.111 | 6.112 |
| 44 | fold-14 headline `arm2f14_a0.85_L2` | rhopa | 1.23e+08 | 3.4e+07 | 0.279 | 0.178 | 0.128 | 0.87 | 0.37 | 0.60 | 0.87 | none (below at every I) | 1.3 | 0.090 | 0.091 |
| 44 | fold-14 headline `arm2f14_a0.85_L2` | rhop | 1.23e+08 | 3.4e+07 | 0.279 | 0.067 | 0.048 | 0.33 | 0.14 | 0.22 | 0.33 | none (below at every I) | 1.3 | 0.058 | 0.058 |
| 44 | fold-2 headline `arm2f_a0.80_L2` | rhopa | 1.11e+09 | 3.4e+07 | 0.031 | 1.599 | 1.549 | 1.70 | 1.63 | 1.66 | 1.70 | n/a | 27.0 | 1.920 | 1.946 |
| 44 | fold-2 headline `arm2f_a0.80_L2` | rhop | 1.11e+09 | 3.4e+07 | 0.031 | 0.604 | 0.586 | 0.64 | 0.61 | 0.63 | 0.64 | none (below at every I) | 27.0 | 1.238 | 1.236 |
| 44 | fixed a0.75 `arm2f14_a0.75_L2` | rhopa | 1.92e+08 | 3.4e+07 | 0.180 | 0.276 | 0.227 | 0.97 | 0.47 | 0.69 | 0.97 | none (below at every I) | 2.1 | 0.150 | 0.152 |
| 44 | fixed a0.75 `arm2f14_a0.75_L2` | rhop | 1.92e+08 | 3.4e+07 | 0.180 | 0.104 | 0.086 | 0.37 | 0.18 | 0.26 | 0.37 | none (below at every I) | 2.1 | 0.097 | 0.097 |
| 44 | fixed a0.75 `arm2f_a0.75_L2` | rhopa | 1.21e+09 | 3.4e+07 | 0.028 | 1.747 | 1.698 | 2.09 | 1.84 | 1.95 | 2.09 | n/a | 21.1 | 1.501 | 1.521 |
| 44 | fixed a0.75 `arm2f_a0.75_L2` | rhop | 1.21e+09 | 3.4e+07 | 0.028 | 0.660 | 0.642 | 0.79 | 0.70 | 0.74 | 0.79 | none (below at every I) | 21.1 | 0.968 | 0.966 |
| 44 | walk `walk` | rhopa | 2.84e+10 | 3.4e+07 | 0.001 | 40.829 | 40.780 | 1.03 | 29.95 | 16.92 | 1.03 | n/a | 200.1 | 14.239 | 14.432 |
| 44 | walk `walk` | rhop | 2.84e+10 | 3.4e+07 | 0.001 | 15.432 | 15.413 | 0.39 | 11.32 | 6.40 | 0.39 | n/a | 200.1 | 9.184 | 9.167 |
| 46 | fold-14 headline `arm2f14_a0.85_L2` | rhopa | 1.96e+08 | 5e+07 | 0.256 | 0.147 | 0.109 | 0.67 | 0.29 | 0.46 | 0.67 | none (below at every I) | 2.3 | 0.088 | 0.086 |
| 46 | fold-14 headline `arm2f14_a0.85_L2` | rhop | 1.96e+08 | 5e+07 | 0.256 | 0.055 | 0.041 | 0.25 | 0.11 | 0.17 | 0.25 | none (below at every I) | 2.3 | 0.054 | 0.054 |
| 46 | fold-2 headline `arm2f_a0.75_L2` | rhopa | 2.97e+09 | 5e+07 | 0.017 | 2.227 | 2.190 | 1.79 | 2.11 | 1.96 | 1.79 | n/a | 30.5 | 1.178 | 1.144 |
| 46 | fold-2 headline `arm2f_a0.75_L2` | rhop | 2.97e+09 | 5e+07 | 0.017 | 0.842 | 0.828 | 0.68 | 0.80 | 0.74 | 0.68 | none (below at every I) | 30.5 | 0.715 | 0.726 |
| 46 | fixed a0.75 `arm2f14_a0.75_L2` | rhopa | 3.18e+08 | 5e+07 | 0.158 | 0.238 | 0.201 | 0.76 | 0.38 | 0.55 | 0.76 | none (below at every I) | 3.7 | 0.144 | 0.140 |
| 46 | fixed a0.75 `arm2f14_a0.75_L2` | rhop | 3.18e+08 | 5e+07 | 0.158 | 0.090 | 0.076 | 0.29 | 0.14 | 0.21 | 0.29 | none (below at every I) | 3.7 | 0.088 | 0.089 |
| 46 | walk `walk` | rhopa | 7.21e+10 | 5e+07 | 0.001 | 53.983 | 53.946 | 0.79 | 39.45 | 22.03 | 0.79 | n/a | 526.4 | 20.352 | 19.755 |
| 46 | walk `walk` | rhop | 7.21e+10 | 5e+07 | 0.001 | 20.404 | 20.390 | 0.30 | 14.91 | 8.33 | 0.30 | n/a | 526.4 | 12.359 | 12.548 |
| 48 | fold-14 headline `arm2f14_a0.85_L2` | rhopa | 3.57e+08 | 9.5e+07 | 0.266 | 0.134 | 0.099 | 0.63 | 0.27 | 0.43 | 0.63 | none (below at every I) | 4.3 | 0.082 | 0.081 |
| 48 | fold-14 headline `arm2f14_a0.85_L2` | rhop | 3.57e+08 | 9.5e+07 | 0.266 | 0.051 | 0.037 | 0.24 | 0.10 | 0.16 | 0.24 | none (below at every I) | 4.3 | 0.047 | 0.051 |
| 48 | fold-2 headline `arm2f_a0.75_L2` | rhopa | 5.75e+09 | 9.4e+07 | 0.016 | 2.163 | 2.128 | 1.64 | 2.02 | 1.85 | 1.64 | n/a | 55.1 | 1.060 | 1.040 |
| 48 | fold-2 headline `arm2f_a0.75_L2` | rhop | 5.75e+09 | 9.4e+07 | 0.016 | 0.818 | 0.804 | 0.62 | 0.76 | 0.70 | 0.62 | none (below at every I) | 55.1 | 0.607 | 0.660 |
| 48 | fixed a0.75 `arm2f14_a0.75_L2` | rhopa | 5.77e+08 | 9.5e+07 | 0.164 | 0.217 | 0.182 | 0.71 | 0.35 | 0.51 | 0.71 | none (below at every I) | 6.4 | 0.122 | 0.120 |
| 48 | fixed a0.75 `arm2f14_a0.75_L2` | rhop | 5.77e+08 | 9.5e+07 | 0.164 | 0.082 | 0.069 | 0.27 | 0.13 | 0.19 | 0.27 | none (below at every I) | 6.4 | 0.070 | 0.076 |
| 48 | walk `walk` | rhopa | 1.65e+11 | 9.4e+07 | 0.001 | 62.245 | 62.210 | 0.72 | 45.43 | 25.29 | 0.72 | n/a | 1254.6 | 24.126 | 23.655 |
| 48 | walk `walk` | rhop | 1.65e+11 | 9.4e+07 | 0.001 | 23.526 | 23.513 | 0.27 | 17.17 | 9.56 | 0.27 | n/a | 1254.6 | 13.808 | 15.025 |
| 50 | fold-14 headline `arm2f14_a0.80_L2` | rhopa | 7.29e+08 | 1.4e+08 | 0.199 | 0.139 | 0.111 | 0.51 | 0.24 | 0.36 | 0.51 | none (below at every I) | 8.5 | 0.081 | 0.081 |
| 50 | fold-14 headline `arm2f14_a0.80_L2` | rhop | 7.29e+08 | 1.4e+08 | 0.199 | 0.052 | 0.042 | 0.19 | 0.09 | 0.14 | 0.19 | none (below at every I) | 8.5 | 0.051 | 0.052 |
| 50 | fold-2 headline `arm2f_a0.75_L2` | rhopa | 1.08e+10 | 1.4e+08 | 0.013 | 2.059 | 2.032 | 1.38 | 1.87 | 1.65 | 1.38 | n/a | 103.5 | 0.977 | 0.985 |
| 50 | fold-2 headline `arm2f_a0.75_L2` | rhop | 1.08e+10 | 1.4e+08 | 0.013 | 0.778 | 0.768 | 0.52 | 0.71 | 0.62 | 0.52 | none (below at every I) | 103.5 | 0.614 | 0.626 |
| 50 | fixed a0.75 `arm2f14_a0.75_L2` | rhopa | 9.97e+08 | 1.4e+08 | 0.145 | 0.189 | 0.162 | 0.56 | 0.29 | 0.41 | 0.56 | none (below at every I) | 11.5 | 0.109 | 0.110 |
| 50 | fixed a0.75 `arm2f14_a0.75_L2` | rhop | 9.97e+08 | 1.4e+08 | 0.145 | 0.072 | 0.061 | 0.21 | 0.11 | 0.16 | 0.21 | none (below at every I) | 11.5 | 0.068 | 0.070 |
| 52 | fold-14 headline `arm2f14_a0.80_L2` | rhopa | 1.27e+09 | 2e+08 | 0.162 | 0.120 | 0.101 | 0.38 | 0.19 | 0.28 | 0.38 | none (below at every I) | 18.4 | 0.079 | 0.087 |
| 52 | fold-14 headline `arm2f14_a0.80_L2` | rhop | 1.27e+09 | 2e+08 | 0.162 | 0.045 | 0.038 | 0.14 | 0.07 | 0.10 | 0.14 | none (below at every I) | 18.4 | 0.048 | 0.056 |
| 52 | fold-2 headline `arm2f_a0.75_L2` | rhopa | 2.1e+10 | 2e+08 | 0.010 | 1.989 | 1.969 | 1.15 | 1.76 | 1.48 | 1.15 | n/a | 195.8 | 0.836 | 0.930 |
| 52 | fold-2 headline `arm2f_a0.75_L2` | rhop | 2.1e+10 | 2e+08 | 0.010 | 0.752 | 0.744 | 0.43 | 0.66 | 0.56 | 0.43 | none (below at every I) | 195.8 | 0.513 | 0.591 |
| 52 | fixed a0.75 `arm2f14_a0.75_L2` | rhopa | 1.74e+09 | 2e+08 | 0.118 | 0.165 | 0.145 | 0.42 | 0.24 | 0.32 | 0.42 | none (below at every I) | 21.4 | 0.092 | 0.102 |
| 52 | fixed a0.75 `arm2f14_a0.75_L2` | rhop | 1.74e+09 | 2e+08 | 0.118 | 0.062 | 0.055 | 0.16 | 0.09 | 0.12 | 0.16 | none (below at every I) | 21.4 | 0.056 | 0.065 |

### Stage shares of the fold-14 headline
| nb | headline fold-14 arm | FB s | relations s | LA s | FB share of wall | FB products share of total |
|---:|:--|---:|---:|---:|---:|---:|
| 40 | `arm2f14_a0.90_L2` | 0.01 | 0.37 | 0.03 | 0.023 | 0.303 |
| 42 | `arm2f14_a0.95_L2` | 0.01 | 0.54 | 0.13 | 0.020 | 0.344 |
| 44 | `arm2f14_a0.85_L2` | 0.03 | 1.09 | 0.16 | 0.020 | 0.279 |
| 46 | `arm2f14_a0.85_L2` | 0.05 | 1.74 | 0.44 | 0.020 | 0.256 |
| 48 | `arm2f14_a0.85_L2` | 0.07 | 2.90 | 1.28 | 0.017 | 0.266 |
| 50 | `arm2f14_a0.80_L2` | 0.12 | 6.87 | 1.60 | 0.014 | 0.199 |
| 52 | `arm2f14_a0.80_L2` | 0.20 | 12.62 | 6.03 | 0.011 | 0.162 |
