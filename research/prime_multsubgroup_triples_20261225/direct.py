#!/usr/bin/env python3
"""Same-target direct 4+2 full-point relation baseline with counted Fp ops."""
import argparse,itertools,json,sys
from collections import defaultdict
from micro import Ops,neg

def build(p,a,base):
    op=Ops(p);pairs={}
    for I in itertools.combinations(range(len(base)),2):
        pairs[I]=op.add(base[I[0]],base[I[1]],a)
    four=defaultdict(list)
    for I in itertools.combinations(range(len(base)),4):
        four[op.add(pairs[I[:2]],pairs[I[2:]],a)].append(I)
    retained=sys.getsizeof(pairs)+sum(sys.getsizeof(k)+sys.getsizeof(v)
        for k,v in pairs.items())
    retained+=sys.getsizeof(four)+sum(sys.getsizeof(k)+sys.getsizeof(v)+
        sum(sys.getsizeof(I) for I in v) for k,v in four.items())
    return pairs,four,{'field_ops':op.fp(),'counts':op.snap(),
        'pair_labels':len(pairs),'four_labels':sum(map(len,four.values())),
        'retained_bytes':retained}

def query(p,a,Q,base,pairs,four):
    op=Ops(p);probes=checks=0
    for I,S in pairs.items():
        U=op.add(Q,neg(S,p),a);probes+=1
        for J in four.get(U,()):
            checks+=1;W=tuple(sorted(I+J))
            if len(set(W))!=6:continue
            V=None
            for k in W:V=op.add(V,base[k],a)
            assert V==Q
            return W,{'field_ops':op.fp(),'counts':op.snap(),
                      'pair_probes':probes,'label_checks':checks}
    return None,{'field_ops':op.fp(),'counts':op.snap(),
                 'pair_probes':probes,'label_checks':checks}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--micro',required=True)
    ap.add_argument('--output',required=True);args=ap.parse_args()
    data=json.load(open(args.micro));out={'schema':'prime-multsubgroup-direct-4plus2/v1',
        'stage':data['stage'],'curves':[]}
    for c in data['curves']:
        arm=c['control'];p,a,r=c['p'],c['a'],c['r']
        pairs,four,setup=build(p,a,arm['base']);samples=[]
        for s in arm['samples']:
            Q=tuple(s['Q']);w,meta=query(p,a,Q,arm['base'],pairs,four)
            assert (w is not None)==s['hit']
            samples.append({'Q':Q,'witness':w,'query':meta,
                            'trial_field_ops':meta['field_ops']+
                                s['target_cost']['field_ops']})
        mean=sum(s['trial_field_ops'] for s in samples)/len(samples)
        cost=(arm['base_cost']['field_ops']+setup['field_ops']+
              mean*arm['N_relations_optimistic']/arm['p_rel'])
        out['curves'].append({'p':p,'r':r,'setup':setup,'mean_trial_field_ops':mean,
             'gate_total':cost,'samples':samples})
        print(r,'4+2 gate/sqrt(r)',round(cost/r**.5))
    with open(args.output,'w') as f:json.dump(out,f,indent=2,sort_keys=True);f.write('\n')

if __name__=='__main__':main()
