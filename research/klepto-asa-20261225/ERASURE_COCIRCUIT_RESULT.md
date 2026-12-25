# Frozen augmented transcript: minimum rank-loss erasure

The [pre-outcome protocol](ERASURE_COCIRCUIT_PROTOCOL.md) and both search
sources were pushed at `788a29eb37` before execution. The Python source
SHA-256 was
`3a665aab8c7e0363d5c7a4c60a3d422788a2a8ccf90fdf1700712d9f67980aab`;
the C++ source SHA-256 was
`90cdc6e3cc89148111039109a6b90f00b9dab18c18f643b2b8bc89febe5f8446`.
The 44,160-byte input independently rehashed to the frozen transcript root
`3fbe7992d9fb0060ae211dfa2463d3fd6ded800685bbd3f6e689c61a3129634a`.
The UTC result record was taken at 2026-12-25T19:03:12Z
`[pcc:unverified]`.

The `prepare` command exited zero, confirmed 150 distinct candidate `r`
values, public-row rank 256 and left-nullity 44, and emitted syndrome-file
SHA-256
`96ef4d9be53f651111ecbc038c36591916c72afa6dc0dde0b2b395afd165f1a2`.
The C++ build exited zero. Its exhaustive search visited 100,575
two-signature nonzero syndrome sums and 14,885,100 three-signature sums.
It found no dependency supported on at most five signatures; sorting the
triple sums found this six-signature witness, with zero-based indices:

```json
{"transcript_sha256":"3fbe7992d9fb0060ae211dfa2463d3fd6ded800685bbd3f6e689c61a3129634a","syndrome_sha256":"96ef4d9be53f651111ecbc038c36591916c72afa6dc0dde0b2b395afd165f1a2","min_erased":6,"pair_entries":100575,"triple_entries":14885100,"witness":[6,14,30,60,66,115]}
```

The separate low-pivot verifier recomputed the original rows from the frozen
JSON, replayed the syndrome file byte-for-byte, and returned
`survivor_rank=255` for that witness. Direct checks of each of its six
five-signature subsets returned rank 256. The search output file's SHA-256
was `50311a697ee52485405009edb6cdff0a545288f17b0760fb8c1ee4ec15ea9a76`.
Apple `time -l` recorded 12.43 seconds real time, maximum resident set
size 244,416,512 bytes, and peak memory footprint 243,909,184 bytes.
Those are resource observations for this fixed search, not an attack cost
or benchmark speedup `[pcc:unverified]`.

**Interpretation:** six is the computed minimum number of whole-signature
erasures that destroys *full GF(2) row rank* for this one 150-signature
matrix. It is not the minimum erasure count that prevents holder key
recovery. Rank 255 leaves two 256-bit solutions to the linear equations;
the signing public key can distinguish them with at most two scalar
multiplications after range checks. Lower ranks similarly leave
`2^(256-rank)` candidates before that check. The experiment does not run a
post-erasure holder decoder or test any natural signer population, transport
channel, timing law, or SETUP indistinguishability. Its exhaustive
minimum claim rests on the committed syndrome-search implementation;
the independently checked six-erasure witness is stronger evidence than
the absence of smaller witnesses `[pcc:unverified]`.
