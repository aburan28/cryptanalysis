# Tool output, verbatim

Every number in [`REPORT.md`](REPORT.md) comes from the tested Rust instrument
`suite/src/cryptanalysis/zhang_constant.rs` (22 unit tests), printed by

```
cargo run --release --example zhang_constant_table           # the tables below
cargo run --release --example zhang_constant_table -- --tsv  # tables.tsv, for the figures
```

Nothing below is computed by hand, by Python or by this file; `tables.raw` is
the captured stdout of the first command and this page quotes it unchanged.
The machine-readable form of the same run is `tables.tsv` (blocks `size`,
`lever`, `grid`, `required`), which is what `figures/make_figures.py` plots; it
is over the artifact-store size policy and therefore not committed - regenerate
it with the second command above, and check it against the SHA-256 in
`build.log`.
Claims drawn from these tables are derivations from the preprint's own cost
model, not measurements: `[pcc:unverified]`.

```text
# Table 1 - the paper's own schedule at the integer rule (4.1), D* = 1
 bits     n    a    d   g  log2 B  log2 Y     log2 T      c*X_n  log2 rho
   16    19    5    6   1    4.09    4.09       41.0       31.1       7.8
   24    27    6    8   1    6.02    6.02       60.3       39.3      11.8
   32    35    6    8   1    6.02    6.02       60.3       46.4      15.8
   48    51    8   10   1    8.01    8.01       80.2       58.9      23.8
   64    67    9   10   1    8.01    8.01       80.4       69.8      31.8
   96    99   10   13   1   10.00   10.00      103.3       88.7      47.8
  128   131   12   14   1   12.00   12.00      121.7      105.2      63.8
  160   163   13   15   1   14.00   14.00      140.6      119.9      79.8
  192   195   14   17   1   14.00   14.00      148.7      133.4      95.8
  256   259   17   18   1   16.00   16.00      168.2      157.8     127.8
  384   387   20   22   1   20.00   20.00      214.6      199.8     191.8
  448   451   22   24   1   22.00   22.00      237.8      218.4     223.8
  512   515   23   24   1   24.00   24.00      252.1      235.9     255.8
  768   771   28   30   1   28.00   28.00      311.9      297.9     383.8
 1024  1027   33   33   1   32.00   32.00      357.1      351.1     511.8

# Table 1b - the same schedule at searched integer parameters (a, d, g, B)
 bits     n    a    d   g  log2 B  log2 Y     log2 T   rule 4.1  log2 rho
   16    19    9    9   1    2.32    2.32       33.0       41.0       7.8
   24    27    7    7   1    4.09    4.09       42.0       60.3      11.8
   32    35    9    9   1    4.09    4.09       47.6       60.3      15.8
   48    51   22   11   2    2.32    4.64       59.1       80.2      23.8
   64    67   29   10   3    2.32    6.97       72.4       80.4      31.8
   96    99   13   13   1    8.01    8.01       91.1      103.3      47.8
  128   131   17   17   1    8.01    8.01      107.8      121.7      63.8
  160   163   71   18   4    2.32    9.29      121.9      140.6      79.8
  192   195   84   17   5    2.32   11.61      134.3      148.7      95.8
  256   259  112   19   6    2.32   13.93      159.7      168.2     127.8
  384   387  167   24   7    2.32   16.25      200.7      214.6     191.8
  448   451   75   25   3    6.02   18.07      218.6      237.8     223.8
  512   515   26   26   1   20.00   20.00      237.1      252.1     255.8
  768   771   30   30   1   26.00   26.00      299.9      311.9     383.8
 1024  1027  252   36   7    4.09   28.61      351.7      357.1     511.8

# Table 2 - the constant each structural lever would give
lever                e_outer e_local    nu  kappa   rho   alpha*        c   xover xover_i xover_t
paper                     10       6     2      1  2.00    3.464   3.4641     423     488     427
ram-or-multitape           8       6     2      1  2.00    3.464   3.4641     423     488     427
fast-series                4       6     2      1  2.00    3.464   3.4641     423     488     427
linear-degree-weight       9       5     2      1  2.00    3.162   3.1623     341     372     347
fewer-levels              10       4     2      1  2.00    3.464   2.8868     275     401     284
fewer-levels+ram           8       4     2      1  2.00    2.828   2.8284     262    1025     266
smooth-cutoffs            10       6     4      1  4.00    4.899   2.4495     185     401     188
denser-packing            10       6     2      2  4.00    2.449   2.4495     185    1601     427
fewer-levels+smooth-cutoffs      10       4     4      1  4.00    4.899   2.0412     120     401     127
fast+fewer-levels+smooth-cutoffs       4       4     4      1  4.00    4.000   2.0000     114     185     115

# Table 2b - how each lever stands against the paper
paper                Open
                     the preprint as written
                     (10.5)
ram-or-multitape     NoEffect
                     random access: drop the one-tape S factor from the outer term (Y^10 -> Y^8)
                     Lemma 10.4, first term of (10.3)
fast-series          NoEffect
                     subquadratic series arithmetic and fast interpolation: G from D* K^4 + N^3 to D* K^2 + N log^2 N (Y^10 -> Y^4)
                     Lemma 10.1 proof, D* K^4 + N K + N^3 + K + N <= D* Y^8
linear-degree-weight InTension
                     half the interpolation nodes: N0 from D* Y^2 to D* Y (e_local 6 -> 5, e_outer 10 -> 9)
                     (7.4) with K >= 4Y^2 chosen in (5.2) and indices of order Y^2 D* in (5.8)
fewer-levels         Open
                     quadratic frequency tuples per node: D* Y^4 -> D* Y^2 (e_local 6 -> 4)
                     Proposition 8.1, N_f <= D* (B^2 n^{O(1)})^{2g} <= D* Y^4
fewer-levels+ram     Open
                     L4 together with L1 or L2 (e_outer 8, e_local 4)
                     Proposition 8.1 with Lemma 10.4
smooth-cutoffs       Open
                     the d dyadic scale decompositions share instead of multiplying: n^{d/2} -> n^{d/4}
                     (10.2): d intervals, log2(2L) = O(X_n) scales each, counts multiply
denser-packing       RuledOut
                     denser digits: log2 Y = n/(2d). RULED OUT - (4.1)'s covering conditions give d log2 Y >= n for every B, so kappa <= 1
                     (4.1): B^a > 2^n and Y^d >= B^a
fewer-levels+smooth-cutoffs Open
                     L4 and L6 together (e_local 4, nu 4)
                     Proposition 8.1 with (10.2)
fast+fewer-levels+smooth-cutoffs Open
                     L2, L4 and L6 together (e_outer 4, e_local 4, nu 4)
                     all of the admissible levers above

# Table 3 - the constant needed to beat matched rho at a size
 bits      n      X_n     c needed    e_local/rho
   32     35    13.40       1.1811         0.3488
   48     51    17.01       1.4008         0.4906
   64     67    20.16       1.5787         0.6230
   79     82    22.83       1.7224         0.7416
   96     99    25.62       1.8668         0.8713
  112    115    28.06       1.9897         0.9897
  128    131    30.35       2.1027         1.1053
  131    134    30.77       2.1230         1.1267
  160    163    34.61       2.3064         1.3299
  192    195    38.52       2.4880         1.5475
  224    227    42.15       2.6530         1.7597
  256    259    45.57       2.8052         1.9673
  384    387    57.68       3.3258         2.7653
  448    451    63.06       3.5495         3.1497
  512    515    68.11       3.7559         3.5267

# Table 3b - option sets of the trunk lattice with c strictly below sqrt 6
axes  e_outer  e_local      nu       c   xover  options changed (trunk names)
   2       10        3       4  1.8898      99  tuple-pruning(Y) + smooth-cutoffs
   2       10        4       4  2.0412     120  fewer-levels + smooth-cutoffs
   2       10        5       4  2.2361     149  linear-degree-weight + smooth-cutoffs
   3        6        3       4  1.7321      81  fast-series(Y^4) + tuple-pruning(Y) + smooth-cutoffs
   3       10        2       4  1.7678      85  linear-degree-weight + tuple-pruning(Y) + smooth-cutoffs
   3        8        3       4  1.7889      87  fast-series(Y^6) + tuple-pruning(Y) + smooth-cutoffs
   3        8        3       4  1.7889      87  ram-or-multitape + tuple-pruning(Y) + smooth-cutoffs
   3       10        3       4  1.8898      99  linear-degree-weight + fewer-levels + smooth-cutoffs
   3        8        4       4  2.0000     114  fast-series(Y^6) + fewer-levels + smooth-cutoffs
   3        6        4       4  2.0000     114  fast-series(Y^4) + fewer-levels + smooth-cutoffs
   3        8        4       4  2.0000     114  ram-or-multitape + fewer-levels + smooth-cutoffs
   3        6        2       2  2.1213     131  fast-series(Y^4) + linear-degree-weight + tuple-pruning(Y)
   3        8        5       4  2.2361     149  fast-series(Y^6) + linear-degree-weight + smooth-cutoffs
   3        6        5       4  2.2361     149  fast-series(Y^4) + linear-degree-weight + smooth-cutoffs
   3        8        5       4  2.2361     149  ram-or-multitape + linear-degree-weight + smooth-cutoffs
   3        8        2       2  2.3094     161  fast-series(Y^6) + linear-degree-weight + tuple-pruning(Y)
   3        8        2       2  2.3094     161  ram-or-multitape + linear-degree-weight + tuple-pruning(Y)
   4        6        2       4  1.5000      57  fast-series(Y^4) + linear-degree-weight + tuple-pruning(Y) + smooth-cutoffs
   4        8        2       4  1.6330      70  fast-series(Y^6) + linear-degree-weight + tuple-pruning(Y) + smooth-cutoffs
   4        8        2       4  1.6330      70  ram-or-multitape + linear-degree-weight + tuple-pruning(Y) + smooth-cutoffs
   4        6        3       4  1.7321      81  fast-series(Y^4) + linear-degree-weight + fewer-levels + smooth-cutoffs
   4        6        3       4  1.7321      81  ram-or-multitape + fast-series(Y^6) + tuple-pruning(Y) + smooth-cutoffs
   4        4        3       4  1.7321      81  ram-or-multitape + fast-series(Y^4) + tuple-pruning(Y) + smooth-cutoffs
   4        8        3       4  1.7889      87  fast-series(Y^6) + linear-degree-weight + fewer-levels + smooth-cutoffs
   4        8        3       4  1.7889      87  ram-or-multitape + linear-degree-weight + fewer-levels + smooth-cutoffs
   4        6        4       4  2.0000     114  ram-or-multitape + fast-series(Y^6) + fewer-levels + smooth-cutoffs
   4        4        4       4  2.0000     114  ram-or-multitape + fast-series(Y^4) + fewer-levels + smooth-cutoffs
   4        4        2       2  2.0000     114  ram-or-multitape + fast-series(Y^4) + linear-degree-weight + tuple-pruning(Y)
   4        6        2       2  2.1213     131  ram-or-multitape + fast-series(Y^6) + linear-degree-weight + tuple-pruning(Y)
   4        6        5       4  2.2361     149  ram-or-multitape + fast-series(Y^6) + linear-degree-weight + smooth-cutoffs
   4        4        5       4  2.2361     149  ram-or-multitape + fast-series(Y^4) + linear-degree-weight + smooth-cutoffs
   5        4        2       4  1.4142      50  ram-or-multitape + fast-series(Y^4) + linear-degree-weight + tuple-pruning(Y) + smooth-cutoffs
   5        6        2       4  1.5000      57  ram-or-multitape + fast-series(Y^6) + linear-degree-weight + tuple-pruning(Y) + smooth-cutoffs
   5        6        3       4  1.7321      81  ram-or-multitape + fast-series(Y^6) + linear-degree-weight + fewer-levels + smooth-cutoffs
   5        4        3       4  1.7321      81  ram-or-multitape + fast-series(Y^4) + linear-degree-weight + fewer-levels + smooth-cutoffs
(35 of 72 lattice cells are strictly below sqrt 6 = 2.4495; the paper's cell is 3.4641.
One-axis changes reach at best exactly sqrt 6, and that one is smooth-cutoffs.)

# Table 4 - c as a function of e_local and rho (e_outer = 10)
e_local\rho     1.0     1.5     2.0     3.0     4.0     6.0     8.0
      6.0  4.8990  4.0000  3.4641  2.8284  2.4495  2.0000  1.7321
      5.0  4.4721  3.6515  3.1623  2.5820  2.2361  1.8257  1.5811
      4.0  4.0825  3.3333  2.8868  2.3570  2.0412  1.6667  1.4434
      3.0  3.7796  3.0861  2.6726  2.1822  1.8898  1.5430  1.3363
      2.0  3.5355  2.8868  2.5000  2.0412  1.7678  1.4434  1.2500
      1.0  3.3333  2.7217  2.3570  1.9245  1.6667  1.3608  1.1785

(e_outer = 10 binds wherever e_local < 5, which is why the row for
e_local = 1 is not 2*sqrt(1/rho).)
```
