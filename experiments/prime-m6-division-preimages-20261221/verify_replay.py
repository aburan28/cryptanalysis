#!/usr/bin/env python3
"""Independent point-law replay of the frozen rational-preimage screen."""
from __future__ import annotations

import hashlib
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
PINS = {
    "screen.rs": "63f9f9c5c8d0cefd6570d8233c2b0271a5517de4fc6cedd1eb003e83ce274a41",
    "raw.txt": "7bb1b8e7fcf8fafce466d4f756e88c74fcb1171b135763b91b8c2e4f46cb0437",
}
CURVES = {2579: (983, 1748, 2621), 33647: (24268, 14204, 33547), 63211: (54713, 13500, 63647)}


def add(left: tuple[int, int] | None, right: tuple[int, int] | None,
        p: int, a: int) -> tuple[int, int] | None:
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u and (y + v) % p == 0:
        return None
    if x == u:
        slope = (3*x*x+a) * pow(2*y, -1, p) % p
    else:
        slope = (v-y) * pow(u-x, -1, p) % p
    z = (slope*slope-x-u) % p
    return z, (slope*(x-z)-y) % p


def multiple(k: int, point: tuple[int, int] | None,
             p: int, a: int) -> tuple[int, int] | None:
    result = None
    while k:
        if k & 1:
            result = add(result, point, p, a)
        k //= 2
        if k:
            point = add(point, point, p, a)
    return result


def roots(x: int, p: int, a: int, b: int) -> list[tuple[int, int]]:
    rhs = (x*x*x+a*x+b) % p
    if rhs == 0:
        return [(x, 0)]
    if pow(rhs, (p-1)//2, p) != 1:
        return []
    y = pow(rhs, (p+1)//4, p)
    assert y*y % p == rhs
    return [(x,y),(x,-y % p)]


def canonical(x: int, p: int, a: int, b: int) -> tuple[int, int] | None:
    return min(roots(x,p,a,b), key=lambda q:q[1], default=None)


def point_base(p: int, a: int, b: int, size: int) -> list[tuple[int, int]]:
    base=[]
    for x in range(p):
        q=canonical(x,p,a,b)
        if q is not None:
            base.append(q)
            if len(base)==size:
                return base
    raise AssertionError("base incomplete")


def support3(base: list[tuple[int,int]], p: int, a: int) -> set[tuple[int,int]|None]:
    result=set()
    for x in base:
        for y in base:
            xy=add(x,y,p,a)
            for z in base:
                result.add(add(xy,z,p,a))
    return result


def hits(base: list[tuple[int,int]], targets: list[tuple[int,int]], p: int, a: int) -> int:
    lookup=set(base)
    out=0
    for q in targets:
        for x in base:
            row=add(q,(x[0],-x[1]%p),p,a)
            for y in base:
                residual=add(row,(y[0],-y[1]%p),p,a)
                if residual in lookup:
                    out+=1
                    assert add(add(x,y,p,a),residual,p,a)==q
    return out


def read_rows() -> tuple[dict[int,dict[str,str]],dict[tuple[int,int,int],dict[str,str]]]:
    curves={}
    arms={}
    for line in (HERE/"raw.txt").read_text().splitlines():
        kind,*parts=line.split()
        row=dict(part.split("=",1) for part in parts)
        if kind=="curve":
            curves[int(row["p"])]=row
        else:
            assert kind=="arm"
            arms[(int(row["p"]),int(row["ell"]),int(row["depth"]))]=row
    assert len(curves)==3 and len(arms)==21
    return curves,arms


def main() -> None:
    for name,digest in PINS.items():
        assert hashlib.sha256((HERE/name).read_bytes()).hexdigest()==digest,name
    curves,arms=read_rows()
    for p,(a,b,r) in CURVES.items():
        c=curves[p]
        size=int(c["B"])
        assert (size-1)**3<r<=size**3 and p+1-r not in (0,p)
        points=[None]
        for x in range(p):
            points.extend(roots(x,p,a,b))
        assert len(points)==r
        for ell in (2,3):
            fibers=Counter(multiple(ell,q,p,a) for q in points)
            assert len(fibers)==r and set(fibers.values())=={1}
            assert int(c[f"fiber{ell}"])==r
        base=point_base(p,a,b,size)
        all_bases={(1,0):base}
        for ell in (2,3):
            for depth in (1,2,4):
                m=ell**depth
                inverse=pow(m,-1,r)
                lifted=[multiple(inverse,q,p,a) for q in base]
                assert all(q is not None for q in lifted)
                assert all(multiple(m,q,p,a)==original for q,original in zip(lifted,base,strict=True))
                assert len(set(lifted))==size
                all_bases[(ell,depth)]=lifted
        used=set().union(*map(set,all_bases.values()))
        targets=[]
        for x in range((2*p+2)//3,p):
            q=canonical(x,p,a,b)
            if q is not None and q not in used:
                targets.append(q)
                if len(targets)==32:
                    break
        assert len(targets)==32
        reference_support=support3(base,p,a)
        assert int(c["support3"])==len(reference_support)
        for (ell,depth),arm_base in all_bases.items():
            row=arms[(p,ell,depth)]
            m=ell**depth
            s=support3(arm_base,p,a)
            assert len(s)==len(reference_support)==int(row["support3"])
            assert {multiple(m,q,p,a) for q in s}==reference_support
            assert hits(arm_base,targets,p,a)==int(row["signed_hits"])
            assert int(row["rational_fiber"])==1
            assert int(row["geometric_degree"])==m*m
            assert int(row["repeated_x"])==size-len({q[0] for q in arm_base})
            assert int(row["repeated_pairs"])==32*size
            assert int(row["pair_tests"])==32*size*size
            assert abs(float(row["exact_uniform_p_rel"])-size/r)<1e-9
            empirical=int(row["signed_hits"])/(32*size*size)
            assert abs(float(row["empirical_p_rel"])-empirical)<1e-9
            setup=sum(int(row[k]) for k in ("base_setup_ms","preimage_ms","preimage_verify_ms"))
            probe=sum(int(row[k]) for k in ("query_ms","hit_verify_ms"))/(32*size*size)
            expected=setup+probe/(size/r)*size
            assert abs(float(row["optimistic_B_hits_ms"])-expected)<0.011
            assert expected>r**0.5
    control_p,control_a,control_b=127,2,3
    control=[None]
    for x in range(control_p):
        control.extend(roots(x,control_p,control_a,control_b))
    control_fibers=Counter(multiple(2,q,control_p,control_a) for q in control)
    assert max(control_fibers.values())>1
    print("PASS: pinned source/raw, 3 full fiber censuses, 21 transported supports, 21 signed-hit panels, torsion control and cost formulas")


if __name__ == "__main__":
    main()
