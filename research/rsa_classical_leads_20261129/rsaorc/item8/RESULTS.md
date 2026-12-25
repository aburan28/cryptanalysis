# RSAORC item 8: plaintext-length discriminator, results

**local development check, not a benchmark record, [pcc:unverified].** Produced by `run_item8.py` in a shared container, one loopback `server.py --mode correct` per run, throwaway seeded key. No S3, no benchrec record, no replay certificate, no validator report, no matched rho. Protocol and decision rule: [PROTOCOL.md](PROTOCOL.md), frozen before the first run (`seeds.json` sha256 `a95472825fc1a92bbbab2d35543ae092d22f0d7759e1e28b10313e5576e2a801`). Every number below is recomputed from `raw/*.bin.gz` by `make_item8_results.py` and agrees with the runner's.

## Decision (preregistered, applied as written)

- Friedman p, orig (rep 0, 1, 2): 0.823, 0.278, 0.605
- Friedman p, uniform (rep 0, 1, 2): 0.163, 0.224, 0.891
- U (all three uniform p > 0.01): **True**
- O (all three orig p < 0.001): **False**
- Outcome: **OPEN**. The observation stays open and is disclosure-governed.
- Sub-case label (label only, not a rule): O false: the original signal was not reproduced at n = 10^4 in every replicate.

## Primary runs (n = 10^4 per class, order A B B A A B, A = orig, B = uniform)

| run | variant | rep | n/class | wall s | client CPU s | server CPU s | failures | Friedman Q (6 df) | Friedman p | flagged / 21 | min adj p | loadavg start | loadavg end |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|:--|:--|
| 00_orig_rep0_n10000 | orig | 0 | 10000 | 56.7 | 21.4 | 32.2 | 0 | 2.89 | 0.823 | 0/21 | 1 | 0.00 | 0.63 |
| 01_uniform_rep0_n10000 | uniform | 0 | 10000 | 58.8 | 21.6 | 34.2 | 0 | 9.19 | 0.163 | 0/21 | 1 | 0.63 | 0.81 |
| 02_uniform_rep1_n10000 | uniform | 1 | 10000 | 58.4 | 22.2 | 33.0 | 0 | 8.19 | 0.224 | 0/21 | 1 | 0.81 | 1.33 |
| 03_orig_rep1_n10000 | orig | 1 | 10000 | 58.1 | 21.6 | 33.6 | 0 | 7.49 | 0.278 | 0/21 | 1 | 1.33 | 1.03 |
| 04_orig_rep2_n10000 | orig | 2 | 10000 | 60.8 | 22.2 | 35.4 | 0 | 4.53 | 0.605 | 0/21 | 1 | 1.03 | 1.10 |
| 05_uniform_rep2_n10000 | uniform | 2 | 10000 | 63.6 | 23.1 | 37.3 | 0 | 2.29 | 0.891 | 0/21 | 1 | 1.10 | 1.10 |

Schedule total wall 364 s; load average at start of the schedule: 0.00 0.24 0.58 1/149 2490.

Mean Friedman ranks per class (null value 4.0):

| run | valid | bad_header | zero_early | no_zero | short_pad | other_len | empty_msg |
|:--|--:|--:|--:|--:|--:|--:|--:|
| 00_orig_rep0_n10000 | 4.020 | 3.979 | 4.002 | 4.017 | 4.000 | 3.995 | 3.987 |
| 01_uniform_rep0_n10000 | 3.982 | 3.974 | 4.021 | 4.047 | 3.989 | 3.979 | 4.007 |
| 02_uniform_rep1_n10000 | 3.990 | 3.992 | 3.976 | 4.034 | 4.038 | 3.988 | 3.982 |
| 03_orig_rep1_n10000 | 4.011 | 4.006 | 4.035 | 4.000 | 4.000 | 3.993 | 3.955 |
| 04_orig_rep2_n10000 | 4.011 | 3.975 | 4.019 | 3.981 | 4.024 | 3.995 | 3.995 |
| 05_uniform_rep2_n10000 | 3.975 | 4.008 | 4.005 | 4.001 | 3.988 | 4.013 | 4.009 |

## Reported, not decision rules

- Fisher combined p over the three orig replicates: Q = 3.96 on 6 df, p = 0.683.
- Fisher combined p over the three uniform replicates: Q = 6.85 on 6 df, p = 0.335.
- Flagged pairs (Bonferroni over 21, adjusted p < 0.001): 00_orig_rep0_n10000: 0; 01_uniform_rep0_n10000: 0; 02_uniform_rep1_n10000: 0; 03_orig_rep1_n10000: 0; 04_orig_rep2_n10000: 0; 05_uniform_rep2_n10000: 0.
- Within-run conformant-class pairs (valid, other_len, empty_msg; in `uniform` these three are constructed identically): adjusted p / median difference in ns:
  - 00_orig_rep0_n10000: valid vs other_len p_adj 1 (+731 ns), valid vs empty_msg p_adj 1 (+477 ns), other_len vs empty_msg p_adj 1 (-254 ns)
  - 01_uniform_rep0_n10000: valid vs other_len p_adj 1 (+665 ns), valid vs empty_msg p_adj 1 (-1752 ns), other_len vs empty_msg p_adj 1 (-2417 ns)
  - 02_uniform_rep1_n10000: valid vs other_len p_adj 1 (+107 ns), valid vs empty_msg p_adj 1 (-634 ns), other_len vs empty_msg p_adj 1 (-742 ns)
  - 03_orig_rep1_n10000: valid vs other_len p_adj 1 (+240 ns), valid vs empty_msg p_adj 1 (+270 ns), other_len vs empty_msg p_adj 1 (+30 ns)
  - 04_orig_rep2_n10000: valid vs other_len p_adj 1 (+960 ns), valid vs empty_msg p_adj 1 (+1372 ns), other_len vs empty_msg p_adj 1 (+411 ns)
  - 05_uniform_rep2_n10000: valid vs other_len p_adj 1 (-2350 ns), valid vs empty_msg p_adj 1 (-1878 ns), other_len vs empty_msg p_adj 1 (+471 ns)
- Median round trip per class (ns):

| run | valid | bad_header | zero_early | no_zero | short_pad | other_len | empty_msg |
|:--|--:|--:|--:|--:|--:|--:|--:|
| 00_orig_rep0_n10000 | 479638 | 478792 | 478987 | 479728 | 479120 | 478908 | 479162 |
| 01_uniform_rep0_n10000 | 504002 | 503122 | 504296 | 505486 | 506116 | 503336 | 505754 |
| 02_uniform_rep1_n10000 | 485100 | 485372 | 486702 | 486644 | 486858 | 484992 | 485734 |
| 03_orig_rep1_n10000 | 486034 | 485448 | 486248 | 486502 | 485812 | 485794 | 485764 |
| 04_orig_rep2_n10000 | 533006 | 530926 | 531228 | 530160 | 530284 | 532046 | 531635 |
| 05_uniform_rep2_n10000 | 563226 | 564328 | 564688 | 563966 | 561283 | 565575 | 565104 |

- Paired shift (uniform minus orig, same replicate) of the median of the five byte-identical-workload classes (ns): rep 0: valid +24363, bad_header +24330, zero_early +25309, no_zero +25759, short_pad +26995; rep 1: valid -935, bad_header -75, zero_early +454, no_zero +142, short_pad +1046; rep 2: valid +30219, bad_header +33402, zero_early +33461, no_zero +33805, short_pad +30998.
- Worst first-versus-second-half drift of one cell (log10 p): 00_orig_rep0_n10000 -5.0, 01_uniform_rep0_n10000 -90.2, 02_uniform_rep1_n10000 -10.7, 03_orig_rep1_n10000 -8.5, 04_orig_rep2_n10000 -68.7, 05_uniform_rep2_n10000 -20.6.

## Exploratory arm (n = 10^5 per class, one pair; never enters the decision)

| run | variant | rep | n/class | wall s | client CPU s | server CPU s | failures | Friedman Q (6 df) | Friedman p | flagged / 21 | min adj p | loadavg start | loadavg end |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|:--|:--|
| x00_orig_rep10_n100000 | orig | 10 | 100000 | 604.2 | 223.5 | 351.0 | 0 | 21.25 | 0.00166 | 0/21 | 1 | 0.86 | 1.00 |
| x01_uniform_rep10_n100000 | uniform | 10 | 100000 | 577.0 | 215.3 | 332.9 | 0 | 10.87 | 0.0926 | 0/21 | 1 | 1.00 | 1.11 |

Mean Friedman ranks:

| run | valid | bad_header | zero_early | no_zero | short_pad | other_len | empty_msg |
|:--|--:|--:|--:|--:|--:|--:|--:|
| x00_orig_rep10_n100000 | 3.998 | 4.011 | 4.007 | 4.006 | 4.009 | 3.994 | 3.974 |
| x01_uniform_rep10_n100000 | 3.994 | 3.996 | 4.008 | 4.005 | 4.012 | 3.985 | 4.001 |

Conformant-class pairs and flags: x00_orig_rep10_n100000: flagged 0/21; x01_uniform_rep10_n100000: flagged 0/21.

One replicate per variant: this pair is a look, not a replication of the earlier n = 10^5 observation.

## Limits

- One host, one key, one pinned client/server CPU pair, no frequency control, a shared container; load average is recorded per run and not corrected for.
- Samples within a round are not independent across classes (as in every earlier run); the pairwise p-values are indicative, which is why the rule uses the Friedman test as preregistered.
- The three conformant classes of `uniform` differ only by stream; a Friedman signal there would not be a length effect.
- The decision rule has two conjuncts; at n = 10^4 the earlier original-class runs did not reach p < 0.001 (PROTOCOL.md, 'Known before the first run').
- Local development check, not a benchmark record, [pcc:unverified]; nothing here is a claim about any deployed system.
