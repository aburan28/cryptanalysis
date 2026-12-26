# Lazy first-bridge ECC2K-130 ordinary-target panel

The [prospective protocol](PROTOCOL.md), native Rust `query-lazy-bridge`
mode and [runner](../../../../../tools/ecc2k130_lazy_first_bridge_ordinary_runner.py)
were committed before the cold build and queries, at `677165888`. The
unchanged [coordinate-only panel](../ecc2k130-two-arm-ordinary-20261225/panel.json)
has SHA-256 `1b3fa05ba1d71702c1ff939efa11a84fdb708f3a9125002cc585db63a21cd27a`.
The query workers received no generating scalars. The source has 1,181,807
signed Frobenius columns; its original and adjacent image union contains
619,266,868 signed points. No persistent factor-base table was built.
[pcc:unverified]

The isolated Rust 1.88 release [cold build](cold-build.receipt.json) passed
in 432.274 s wall, 1,118.856 s child user and 52.556 s child system,
with peak RSS 4,042,240 KB. The binary SHA-256 is
`db04beb63517c1d04d327ec5cf502530f3f6e797a39db49005ed79491ce7e9bc`;
it occupies 1,357,064 bytes, and the complete isolated target directory
427,327,871 bytes. The build receipt SHA-256 is
`56d446d4f97abcfd25fbc31bd9a793d5cc2b965ade08e6a65925f0ff1c72248d`.

The four targets were queried once each, in ID order, with a fresh child,
35 s wall limit, 4 GiB address-space limit and 100-conflict internal
budget. Every process exited 124 without a model or result file. These
are **censored timeouts**, not UNSAT verdicts. Each constructed circuit
had 269,713 variables, 768,258 CNF clauses and 14,507 XOR rows;
short-XOR conversion lowered 5,234 rows to 22,716 clauses. Each query
logged one exact group-root theory activation, with two roots, 11 guard
literals and 182 guarded clauses before the deadline. The theory's
remaining counters and SAT solver counters were unavailable because no
process returned. [pcc:unverified]

| ID | Setup s | Conversion s | Complete wall s | Child user / sys s | Peak RSS KB | Receipt SHA-256 |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| blind-0 | 6.391 | 0.083 | 35.105 | 30.718 / 4.295 | 1,224,348 | `555e3aa1779d1d2f0a7d4cae0d9ac6fcd780247986646939a78d40d3995beb80` |
| blind-1 | 5.366 | 0.403 | 35.084 | 33.055 / 1.968 | 1,224,048 | `efc2db3a07e0e7cb09794ddccd4e040ebd6abf4996a48044fced3e667b216727` |
| blind-2 | 4.637 | 0.099 | 35.108 | 33.229 / 1.838 | 1,224,296 | `dcb709f8b81597bec138dc0002b6a1e574520eb2b27b4632e677dbd3bc85583c` |
| blind-3 | 5.567 | 0.101 | 35.110 | 32.590 / 2.350 | 1,224,256 | `f21a4014c216d21cc9e69409131a1e6f2b6fee367128baaabe8fdcadced233d0` |

The [receipts and raw streams](blind-0.receipt.json) are committed in this
directory for all four IDs and the cold build; each receipt records the
command, return code, hashes, caps and whole-process resources. All
query streams and receipts occupy 4,940 bytes; the eleven retained files
together occupy 9,891 bytes, plus the 621-byte panel, binary and target
directory. Four queries cost 140.406 s sequential wall, 129.592 s child
user and 10.451 s child system. Cold build plus queries cost 572.681 s
wall, 1,248.448 s child user and 63.007 s child system. No separate
verification child was launched because no witness was returned.
[pcc:unverified]

On the identical panel and 35 s/4 GiB limits, the original schoolbook
two-arm circuit, fixed-target schoolbook circuit, and one-split mixed-XOR
circuit also timed out on all four IDs. The lazy circuit is smaller than
the one-split mixed circuit (269,713 versus 311,248 variables; 768,258
versus 888,561 clauses; 14,507 versus 16,415 XOR rows), with lower
peak query RSS (1,224,048–1,224,348 versus 1,579,956–1,580,088 KB).
It did not improve completed ordinary relation yield under this budget. [pcc:unverified]

The observed ordinary-target yield is **zero independently replayed rows
from four capped attempts**, independent relation rank **zero**. There
is no public-target relation or ECC2K-130 scalar recovery. A matched
signed-Frobenius Pollard-rho speed comparison is undefined at zero
completed relation yield. This finite panel does not establish a
`p^{o(1)}` relation oracle or rule out a witness at larger budgets.
[pcc:unverified]

## Decision and next test

Retain the exact group-root encoding as a validated component, but reject
this bounded candidate as an affordable ordinary-target oracle. The
remaining two variable S3 links still dominate the circuit, and all four
searches exceeded the deadline after the first theory activation. The next
discriminating candidate is to replace a second S3 link with an exact,
guarded group-root theory while keeping the third link and fixed target
fully constrained. Freeze its controls and resources before code or
queries, replay a constructed positive and altered-target negative, and
compare its circuit and censored status with this panel. It must return
independently verified ordinary rows before any yield or rho claim. [pcc:unverified]
