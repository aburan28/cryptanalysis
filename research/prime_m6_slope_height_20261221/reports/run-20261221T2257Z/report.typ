#set page(paper: "a4", margin: 16mm)
#set text(font: "Helvetica Neue", size: 9pt)
#set heading(numbering: none)

= Modular chord-slope height screen
2026-12-21 UTC · frozen run 20261221T2257Z-prime-m6-slope-height · scoped negative · [pcc:unverified]

Reduced rational slopes a/b of height H were mapped into Fp, then their lines through low-x factor-base points were intersected with an ordinary elliptic curve using a residual quadratic. A retained full-point pair plus one base point was matched against a three-sum table. All rejected roots and failed probes were charged. This screen found at most two pairs per arm on four public toy curves.

#image("mechanism.svg", width: 100%)

== Frozen panel and measured support

Each height arm received the same four coordinate-only high-x targets and 128 uniform sources. The exact relation probability is the full-point support count divided by r. Zero rows are censored for extrapolation. Setup includes base construction, slope enumeration, root recovery and a triple table; test Fp includes source construction, all probes and witness verification.

#table(columns: (1fr, .7fr, .8fr, .8fr, 1.2fr, 1.2fr), inset: 3pt,
  [r], [H], [pairs], [support], [setup Fp], [test Fp /128],
  [2,621], [8/14], [1/2], [35/60], [15,736/42,324], [105,378/117,428],
  [33,547], [14/33], [0/0], [0/0], [81,383/416,957], [170,152/170,152],
  [63,647], [16/40], [0/1], [0/210], [131,549/766,054], [200,380/231,740],
  [999,377], [32/100], [1/1], [715/715], [753,949/6,910,598], [305,204/305,204],
)

#image("support.svg", width: 100%)

#pagebreak()

== Cost boundary and evidence

Let M be the selected-pair count. The explicit triple table has Theta(N³) entries. A query checks at most M*N pair-plus-point probes; each probe's table bucket covers at most Theta(N³) group points. For uniform sources the exact relation probability is at most min(1, M*N⁴/r). An unsuccessful query scans its list; a dense query needs Omega(r/N³) probes by the union bound. Thus the expected probe cost per useful row is Omega(r/N³), and N+1 independent rows cost Omega(r/N²). Cold work is Omega(N³+r/N²), minimized at N≈r^(1/5) with exponent 3/5. At N≈r^(1/6), the collection term is r^(2/3). All slope/root work adds to this floor.

The highest-rung H=100 setup used 6,910,598 counted underlying Fp M/S/A and yielded the same one selected pair and support 715/999,377 as H=32, whose setup used 753,949. The H=32 optimistic cold projection for N+1 independent rows is 37,414,268 Fp M/S/A, before sparse linear algebra and target verification. The measured process peak was 3,145,728 bytes RSS including validation. Three Rust tests passed; direct-slope and independent six-multiset support replays passed on all eight arms.

This is a component diagnostic on fixed toy curves, not a growing-size exponent fit or an end-to-end attack claim. No held-out log or matched rho result is claimed after the failed frozen gate. Full raw CSV SHA-256: 5e860c7c07c69cb902c2f8a2f7c2c39c313d13f2167289034664785e1ab5a7ad. Seed SHA-256: df7b2499ca8b0b92afe3b6c926417c37734cdc56fdb255d9510b61a0998d0523. Source context: #link("https://github.com/isogeny-labs/workspace/pull/354")[workspace PR #354].
