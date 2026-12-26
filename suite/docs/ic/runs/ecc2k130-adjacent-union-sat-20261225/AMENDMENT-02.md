# Masked two-arm structural control

The distinct mixed-XOR full-union fixed-wire attempt also failed under the
same frozen 2-GiB address-space cap: exit `-6`, 7.874 s wall,
1,776,768 KB peak child RSS. It lowered 4,253 short XOR rows to 17,978 CNF
clauses, leaving 5,965 XOR rows among 478,130 variables and 1,383,533
stored clauses. It produced neither SAT nor UNSAT; no ordinary target was
queried. Its logs and receipt are retained locally.

The next structural candidate allocates adjacent-Frobenius transform
gadgets only in slots 1 and 3 of the same five-slot constructed witness;
slots 0, 2 and 4 remain original projected points. Both active slots retain
their exact `x*z=x²+1` equations and muxes. Use native XOR for this one
fixed-wire positive/altered-target control. The exact witness, target,
verifier and 120-second/2-GiB caps stay the same. The `adjacent_mask` is
`[false,true,false,true,false]`; it restricts the searched relation family
and does not cover the full `F ∪ (1+Frob)F` five-sum domain. Freeze code and
wrapper before running, then retain SAT/UNSAT, resource failure or timeout
with full costs. A passing fixed control would not establish natural yield.
[pcc:unverified]
