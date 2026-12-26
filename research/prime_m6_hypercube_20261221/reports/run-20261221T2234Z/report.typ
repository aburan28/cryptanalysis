#set page(paper: "a4", margin: 16mm)
#set text(font: "Helvetica Neue", size: 9pt)
#set heading(numbering: none)

= Boolean-hypercube six-summand screen
2026-12-21 UTC · frozen run `20261221T2234Z-prime-m6-hypercube` · scoped component negative · [pcc:unverified]

The factor base contains all 2^d binary subset sums of d unknown-log full points. Six factor-base summands map exactly to a coefficient box with 7^d vectors. This compresses the relation columns to d atomic logs, but explicit two-list full-point matching has an *Omega(sqrt(r))* cold search floor. At N = r^(1/3), the relation term is Omega(r^0.5321075...). This does not exclude other structure-exploiting six-sum methods.

#image("mechanism.svg", width: 100%)

== Frozen panel and observations

The public ordinary prime-order curves use (p,r,d) = (2579,2621,4), (33647,33547,5), (63211,63647,6), (1000003,999377,7). Four coordinate-only high-x targets and 32 uniform sources per target yield 128 source tests per curve. Each curve order and cyclic-support set was checked separately in Rust. Exact support enumeration is diagnostic and excluded from candidate cost.

#table(
  columns: (1fr, 1fr, 1fr, 1.3fr, 1fr, 1.2fr),
  inset: 4pt,
  [r], [N], [support/r], [hits/128], [setup Fp], [test Fp total],
  [2,621], [16], [1,479/2,621], [77], [3,184], [192,360],
  [33,547], [32], [12,797/33,547], [43], [14,433], [1,297,792],
  [63,647], [64], [44,055/63,647], [87], [27,202], [1,007,300],
  [999,377], [128], [558,261/999,377], [64], [104,621], [8,233,996],
)

#image("support.svg", width: 100%)

#pagebreak()

== Why the explicit matcher misses the goal

With L = 7^floor(d/2), R = 7^ceil(d/2), and S = LR, the two lists require Omega(L+R) setup and space. For a uniform source, the first t right probes cover at most tL group points, so their hit probability is at most tL/r. Expected probes are Omega(min(R,r/L)); relation probability is at most min(1,S/r). At least d+1 independent successful rows are needed. For S <= r, relation collection costs Omega((d+1)r/L), hence at least Omega(r/sqrt(S)); for S >= r, setup costs Omega(sqrt(S)). The minimum remains Omega(sqrt(r)).

At N = r^(1/3), S = N^(log_2 7). Thus the relation term is Omega(r^(1-(log_2 7)/6)) = Omega(r^0.5321075...). Root recovery, rejected candidates, source generation, verification, rank defects, sparse linear algebra and target descent can only add work. This statement is limited to explicit two-list coefficient matching.

== Evidence boundary

The frozen run counts all M/S/A and expands each inversion exponentiation once. At the largest rung it retained 221,624 probes across 128 sources; a deterministic repeat had byte-identical CSV and 55,377,920-byte peak process RSS, including the exhaustive diagnostic set. Three Rust controls passed: HMAC, canonical six-witness identity, and full curve-order/cyclic-support replay. The exact target-log and matched rho controls were not run because this component failed its predeclared exponent gate; *no ECDLP performance claim* is made. Toy rungs provide no growing-size security inference.

Primary report: `research/prime_m6_hypercube_20261221/REPORT.md`. Raw SHA-256: `3e3485180884a689a1d4224d486cb13c5296f32af65bbc5e6621581137f91169`. Seed SHA-256: `c59bc3b50ab1bc175f00839f76e60fbdf543a91f67e5901ba3159eca429fd135`. Source baseline: #link("https://github.com/isogeny-labs/workspace/pull/354")[workspace PR #354]. No canonical graph changed.
