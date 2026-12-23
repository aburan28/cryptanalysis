# Amendment 01 — correct the no-relation height control

Frozen before any honest all-target outcome, after the first development unit control exposed an incorrect
mathematical assumption in Protocol V1.

On `E/Q:y^2=x^3+3x+5`, the initially selected points are not independent: exact doubling gives
`[2](1,3)=(-1,-1)` and `[3](1,3)=(4,-9)`. The planted control therefore must find the generating relations
`H-2G=O` and `T-3G=O`, as well as their closure relation `T-G-H=O`. Height-completion relations are closed
under pair sums/differences and all are exactly replayed.

The proposed independent-pair control is replaced by the short-Weierstrass transformation of LMFDB 389.a1,
`Y^2=X^3-(97/48)X+881/864`, with transformed points `(5/12,1/2)` and `(17/12,1)` from `(0,0)` and `(1,0)`
on `y^2+y=x^3+x^2-2x`. The control requires no emitted small exact relation between these two points and a
two-element numerical basis. It remains a no-false-relation control, not a new proof of independence or rank.

No source instance, target panel, search bound, height precision, success/kill gate or cost rule changes. The
height implementation uses the algebraically identical `x(2P)` rational function instead of carrying unused
`y` coordinates; the frozen eight-duplication formula is unchanged. The failed development assertion and its
correction are retained in the session log. `[pcc:unverified]`
