# Amendment 02 — finite order bound and missing-lift control

Date: 2026-12-22. Pre-outcome correction after development tests and before any frozen panel.

The first amended development build rejected the finite generator-order certificate because the implementation
searched only through `p+1=12`, while the exact source group order is 17. The order routine now takes the
independently computed/declared group order as its search bound; the point-count and primality checks remain
mandatory. The missing-lift negative control now uses `-P=(0,7)` with global bound 15. Its prior use of `P=(0,4)`
was invalid because `[1]P` is still inside that bound. These corrections change no frozen target, seed, rank
certificate, construction law, or quadratic-Chabauty admission rule. The failed development results are retained
and are not frozen outcomes. `[pcc:unverified]`
