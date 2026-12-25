# Independent verification of the ePrint 2026/2913 step-reduced SHA-256 collision artifacts

**Date:** 2026-11-30  ·  **Runtime:** Claude Code  ·  **Branch:** `claude/iacr-eprint-2026-2913-o10cn1`
**Status:** released artifacts VERIFIED; the realized from-IV 38-step collision of 2913 itself remains UNVERIFIED (not publicly reachable). `[pcc:unverified]`

## Context

- **ePrint 2026/2913** — *"A Collision for 38-Step SHA-256"* (Omer Goldzweig, 2026-11-16) reports the
  first **practical collision for 38-step SHA-256 from the standard IV**. Its colliding block is only in
  the ePrint PDF.
- **Open predecessor** — *"Improved Collision Attacks on 36- to 39-Step SHA-256"*
  (DOI [10.5281/zenodo.23066177](https://doi.org/10.5281/zenodo.23066177), 2026-09-30, v1.2, CC-BY-4.0 /
  Apache-2.0). This is the framework paper; it ships the **practical from-IV 36-step collisions** (18
  pairs) and the **38/39-step semi-free-start (SFS)** pairs. 38-step from-IV is only a *theoretical*
  2^83.6 estimate there.

Both papers state the work was carried out by AI agents under a human project lead, with **no
independent human cryptanalytic verification**. This check closes that gap for the **open artifacts**
(machine, independent implementation), not for the 2913 headline block.

> Scope: this is an integrity re-check that the released artifacts genuinely collide. It is **not** an
> index-calculus/ECDLP result and makes **no** cost claim — the 2^44.6 / 2^54.8 / 2^83.6 figures are the
> papers' estimates and are untouched here. Full 64-step SHA-256 is unaffected (see negative control).

## Pinned provenance (Zenodo record 23066177)

| file | size | md5 |
|---|---|---|
| `improved-collision-attacks-36-39-step-sha256-v1.2.pdf` | 378 403 B | `623bb8e22b3ae2e204dc3e25859733ef` |
| `sha256-step-reduced-collisions-v1.2.tar.gz` | 46 346 291 B | `7018d98dbe0bea124c7451c2341b06c1` |

Both md5s match the Zenodo record. The tarball is **not** committed here (46 MB, third-party data);
`reproduce.sh` fetches it by URL and re-checks the md5 before running.

## Method (`verify_indep.py`)

A from-scratch FIPS 180-4 step-reduced SHA-256 compression `F(H, M, r)` (standard K, IV, big-endian
words; r rounds then feed-forward). It imports **none** of the artifact's code. Before any reduced check
it self-tests against the published `SHA-256("abc")` and `SHA-256("")` at r = 64.

The 38/39-step SFS records print only one side `M`; the message XOR difference Δ is recovered **two
independent ways** and asserted equal:
1. parsing the signed characteristic files `code/chars/char38.txt`, `char39.txt` (W-column, with
   {`x u n + -`} = bit differs, {`= 0 1`} = equal);
2. `M ⊕ M'` of the published LZL26 pairs (`data/published/lzl26_table5.txt`, `…table23.txt`).

```
Δ38 (words 7,8,9,10,11,15) = 20000000 04400800 20000000 050112aa 00081400 04400800   # incl. δW7 = +2^29
Δ39 (words 8,9,10,11,12)   = 40000000 08801000 40000000 06022334 00101800
```
A wrong Δ collides zero pairs; the correct one collides all of them, so the agreement + the all-pairs
pass is self-validating.

## Results (see `results.txt` for the captured run)

| check | result |
|---|---|
| self-test `F(.,.,64)` = NIST `SHA-256("abc")`, `SHA-256("")` | ✅ |
| Δ38, Δ39 derived two independent ways | ✅ byte-identical |
| **Part 1** from-IV 36-step collisions (`data/s36/collisions36.txt`) | ✅ **18/18** |
| rec 1 full **padded 3-block** 36-step digest of `M0‖M1` and `M0‖M1'` | ✅ both = `c0f6f72d…ffc502` |
| prior art: LZL26 Table 2 (36-step from-IV) | ✅ |
| **Part 2** this-work 38-step SFS (`data/s38/sfs_collisions.txt`) | ✅ **279/279** |
| **Part 2** this-work 39-step SFS (`data/s39/sfs_collisions.txt`) | ✅ **40/40** |
| prior art: LZL26 Tables 5 & 23 (38/39-step SFS) | ✅ |
| **negative control:** same two 128-byte messages under full 64-step SHA-256 | ✅ do **not** collide (`c1de808a…` ≠ `d5d10e55…`) |

## Open item (unverified)

The **practical from-IV 38-step collision of ePrint 2026/2913** — its M0/M1/M1′ block — was not
obtained. The eprint PDF endpoint is behind a Cloudflare challenge; the author's GitHub repo
(`0x0mer/sha256-step-reduced-collisions`) 404s; and the Zenodo REST API lists no Goldzweig record newer
than the Sept 2026 one. Supplying the 2913 block (or a new artifact) would let the verifier check it in
milliseconds (`F38(IV,M0)` chain, then `F38(H,M1)=F38(H,M1')`).

## Reproduce

```sh
./reproduce.sh      # downloads the Zenodo tarball, checks md5, extracts, runs verify_indep.py
# or, against an existing checkout:
python3 -I verify_indep.py /path/to/sha256-step-reduced-collisions-v1.2
```

## Checking the 2913 blocks when they arrive (`check_coll.py`, added 2026-12-03)

```sh
python3 -I check_coll.py --selftest
python3 -I check_coll.py 38 "<M0 hex>" "<M1 hex>" "<M1' hex>"   # 128 hex chars per block; spaces ignored
```

`check_coll.py` uses `sha256_reduced.py`, the FIPS 180-4 code of `verify_indep.py` moved into its own
module unchanged. It prints:
- `H1 = F(IV, M0)`;
- the message words and the number of bytes that differ, with their XOR;
- whether the two-block chaining values are equal;
- whether the padded r-step digests are equal;
- both full 64-step SHA-256 hashes;
- a verdict.

The exit status is 0 for a collision, 1 for no collision, and 2 for bad input.

`--selftest` runs three checks:
- the SHA-256 test vectors;
- **positive control:** 36-step record 1 gives `COLLISION`, with the padded digest `c0f6f72d…`;
- **negative control:** the same pair at 38 steps, and with one flipped bit, gives `NOT A COLLISION`.

The run also checks two secondary claims about the 2913 pair.
- 808bits.com says the messages differ in words 7, 8, 10 and 15, nine bytes in total. That doesn't match the six-word Δ38 (words 7–11 and 15) of the September package's 38-step pairs above.
- 808bits.com gives the full 64-step hashes as starting `4c42ae94…` and `879f2967…`.
