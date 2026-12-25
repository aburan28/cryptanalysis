# ZS-1a erratum (2026-12-21)

Filed beside the pinned `RESULT.md` (merged in PR #2969), which is not
edited. Found by the red-team review of ZS-1b
(`workspace:docs/notes/zhang-fewer-levels-20261221/REVIEW.md`).
`[pcc:unverified]`.

**Wrong sentence** (`RESULT.md`, "Reading, by the preregistered rule"):
"`rank_at_min` equals the row count or the row count minus one on every
cell with `h ≥ 2`."

**Correct reading of `results.jsonl`:** on every cell with `h ≥ 2` the
`rank_at_min` column equals `H_min` or `H_min ± 1`, not the row count:
`(B, h) = (257, 2)`: rows 2145, `H_min` 1472, rank 1471; `(197, 2)`: 1275,
878, 879; `(65, 2)`: 153, 98, 99; `(37, 3)`: 220, 163, 164. The ratio
`H_min / rows` runs from 0.64 to 0.89 on those cells. So the identity
becomes solvable before the column space spans the whole row space; what
ZS-1a measured is the least truncation `H_min`, not the row-space rank, and
the sentence "the table cannot be shortened below the rank of the row space,
and ZS-1a measured that rank" in the first version of the ZS-1b note was
wrong for the same reason (corrected there).

**What stands.** The `h = 2` exponent conclusion (`1.84 ± 0.03` on `B ≥ 17`,
`1.97` on `B ≥ 65`, `H_min / B²` on a plateau of `0.0222 to 0.0243` from
`B = 65` to `257`) rests on `H_min` directly and is unchanged; so are the
kill verdict and the constant-level gain `H_paper / H_min ≈ 110 to 120`.

**Also noted by the review:** the protocol's phrase "the per-level Fourier
period in Proposition 8.1 is `8h(H+1)`" uses `h` for the group size, while
the paper's `L'_i = 8h(m_i + 1)` has `h` = the number of tables (at most
`2g + 2`); the exponent arguments are unaffected (the factor is `n^{O(1)}`).
