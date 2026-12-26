# Archived IC comparisons

Run these standard-library scripts with Python 3.10 or later and assertions enabled from this directory. The scripts read existing experiment records in this repository. All observations are retrospective [pcc:unverified]. There are no new solver runs, benchmark promotions or curve inputs.

| Command | Scope | Interpretation |
|---|---|---|
| `python3 timing.py` | Koblitz n=83 D4 timing summaries and matched rho logs | Ratio of charged means 2.043. The paired interval is 1.448–3.057 [pcc:unverified]. |
| `python3 pencil.py` | Coordinate-only pencil panel | At p=4099 the hybrid has a group-step ratio of 0.826 and field-work ratio of 48,901 against matched rho [pcc:unverified]. |
| `python3 summaries.py` | Elliptic list decoding and lift windows | All four paired relation digests agree. Wider lifts cost about 329× and 996× their respective paired baselines [pcc:unverified]. |

The timing script resamples 12 points 50,000 times with replacement, keeping all three IC times and the single rho time together for each point. The interval describes point variation on one host. It cannot separate rho randomness. The IC convention excludes factor-base generation. Stage-removal figures hold other costs fixed.

The pencil script reports ratios by unit. The ratio of minimum candidate cost to maximum rho cost is a conservative separation check, with no assumption about the pairing of the extremes. A value below one does not establish a win.

For lift windows the verdict file and comparison file contain different baseline records. The geometric penalty uses the former, matched by seed. For the larger field the narrow window has zero hits. Its finite cost-per-certification ratio is an upper bound from the source model. The observed ratio is undefined. List-decoding wall ratios are individual timings, and the multiplication-equivalent charge omits the decoder's verification additions.
