"""Independent Sage checks of the target-shifted RR determinant and hits."""

import itertools
import json
from pathlib import Path

from sage.all import EllipticCurve, GF, matrix

here=Path(__file__).resolve().parent
raw=json.loads((here/'raw-micro.json').read_text())
panel_json=json.loads((here/'PANEL.json').read_text())
panel={r['name']:r for r in panel_json['curves']}


def ev(E,P,R):
    F=E.base_ring()
    x,y=P.xy()
    if R==E(0):
        return [F(1),x,y,x*x,x*y,x*x*x]
    xr,yr=R.xy()
    if P==R:
        return [F(0),2*yr,F(0),F(0),F(0),F(0)]
    if P==-R:
        g=-(3*xr*xr+E.a4())/(2*yr)
    else:
        g=(y+yr)/(x-xr)
    return [F(1),g,x,y,x*x,x*y]


for item in raw['curves']:
    cfg=panel[item['name']]
    F=GF(cfg['p'])
    E=EllipticCurve(F,[cfg['a'],cfg['b']])
    G=E((cfg['gx'],cfg['gy']))
    base=[E(tuple(P)) for P in item['base']]
    assert not E.is_supersingular() and E.cardinality()==cfg['h']*cfg['r']
    assert cfg['r']*G==E(0) and all(cfg['r']*P==E(0) for P in base)
    core=base[:6]
    for arm in item['arms']:
        swaps=arm['swaps']
        support={sum((core[i] for i in range(6) if i not in removed),E(0))+
                 sum((base[i] for i in added),E(0))
                 for removed in itertools.combinations(range(6),swaps)
                 for added in itertools.combinations(range(6,len(base)),swaps)}
        assert len(support)==arm['support_size']
        checked=0; det_checked=0; hit_blinds=0
        for rec in item['records']:
            R=E(tuple(rec['target']))
            assert R!=E(0) and cfg['r']*R==E(0)
            W=R;step=G+R
            observed={h['u'] for h in rec['arms'][swaps-1]['hits']}
            expected=set()
            for u in range(panel_json['blinds_per_target']):
                if W in support:expected.add(u)
                W+=step
            assert observed==expected
            hit_blinds+=len(expected)
            for h in rec['arms'][swaps-1]['hits']:
                pts=[base[i] for i in h['ids']]
                assert len(h['ids'])==len(set(h['ids']))==6
                T=(1+h['u'])*R+h['u']*G
                assert sum(pts,E(0))==T
                if det_checked<32:
                    assert matrix(F,[ev(E,P,T) for P in pts]).det()==0
                    det_checked+=1
                checked+=1
        assert checked==arm['observed_hit_blinds']
        tuple6=base[:6];S=sum(tuple6,E(0))
        for T in (E(0),base[0],-base[0],S,-S):
            det=matrix(F,[ev(E,P,T) for P in tuple6]).det()
            assert (det==0)==(S==T)
        print(item['name'],swaps,'sage-independent-ok',hit_blinds,checked,det_checked,len(support))
