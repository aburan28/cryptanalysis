# Rank deficits in the relation lattice (item 31e)

The line relations of a curve can span a sublattice of the relation
lattice of lower rank, so the order phase never reaches full rank from
lines alone. The order phase now reports the rank each lattice call
reached and closes the deficit with walk relations (random classes are
generic). Single runs on one loaded container, not benchmark records.
`[pcc:unverified]`

- `line-family-sm3-g21.txt`: `examples/hec_line_family` on the
  superelliptic `m = 3` genus-21 curve over `F_5` (`B = 5`, 801 places):
  700 distinct line relations in 20 233 trials, the family thinning as it
  is used up (795 duplicates by then). Its plan expects about 1081 smooth
  lines, so the lines alone cannot fill 801 places.
- `sm3-g21-lines-only.json`: the same cell on `ca-ic-V` (the line-family
  plan without the deficit walk): the lines stall and 816 walk relations
  fill the rest, 448 s of a 569 s run.
- `sm3-g21-deficit-walk.json`, `.stderr`: the same cell on the final
  binary (`ca-ic-Z`): the lattice is rank 728 of 736 core places, then
  786 of 787, …; about 30 walk relations close it, the order phase 162 s
  of a 183 s run (`HG_VERBOSE=1` prints the rank reached).
- `sm3-g25-deficit-walk.json`: superelliptic `m = 3` genus 25 over `F_5`,
  solved in 384 s (deficit 6, then 1–4).
- `trigonal-g30-deficit-walk.json`, `.stderr`: trigonal genus 30 over
  `F_5` (`B = 5`, 833 places), a standalone `hec run` solved in about
  890 s; the matrix had refused this cell at a predicted 13.6 h before the
  line family was modelled (item 31e).
