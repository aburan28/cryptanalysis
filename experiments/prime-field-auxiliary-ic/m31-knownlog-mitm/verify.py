#!/usr/bin/env python3
"""Independent public-group replay of selected known-log basis and payloads."""
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'m31-metal-four-sum'))
from independent_check import G,P,add,mul

ORDER=2_147_505_293
MASK=(1<<64)-1
cache={}

def splitmix(state):
    state=(state+0x9e3779b97f4a7c15)&MASK
    z=state
    z=((z^(z>>30))*0xbf58476d1ce4e5b9)&MASK
    z=((z^(z>>27))*0x94d049bb133111eb)&MASK
    return state,z^(z>>31)

def basis(seed,columns):
    key=seed,columns
    if key not in cache:
        state=seed; seen=set(); points=[]
        while len(points)<columns:
            state,z=splitmix(state)
            k=1+z%(ORDER-1)
            x,y=mul(k,G)
            if x in seen: continue
            seen.add(x)
            canonical=min(y,(-y)%P)
            oriented=k if canonical==y else ORDER-k
            points.append((x,canonical,oriented))
        cache[key]=sorted(points)
    return cache[key]

def check_known(out):
    assert out['schema']=='m31-knownlog-mitm/v1' and out['status']=='solved'
    q=tuple(out['Q']); shift=out['shift']; scalar=out['scalar']
    assert 0<=shift<64 and out['queries']==shift+1
    rows=basis(out['basis_seed'],out['columns'])
    total=None; scalar_sum=0
    for index,x,y,k,negative in out['witness']:
        assert rows[index]==(x,y,k)
        assert mul(k,G)==(x,y)
        assert negative in (0,1)
        total=add(total,(x,(-y)%P) if negative else (x,y))
        scalar_sum=(scalar_sum+(-k if negative else k))%ORDER
    assert total==add(q,mul(shift,G))
    assert scalar==(scalar_sum-shift)%ORDER
    assert mul(scalar,G)==q

def main():
    admission=[json.loads(x) for x in (HERE/'ADMISSION.jsonl').read_text().splitlines()]
    assert len(admission)==2
    for row in admission:
        assert row['returncode']==0
        check_known(json.loads(row['stdout']))
    rows=[json.loads(x) for x in (HERE/'RAW.jsonl').read_text().splitlines()]
    assert len(rows)==45
    by_block={}
    for row in rows:
        assert row['returncode']==0 and not row['timeout']
        if row['arm']=='rho':
            q=tuple(row['Q']); scalar=row['metrics']['recovered']
            assert mul(scalar,G)==q
        else:
            out=json.loads(row['stdout'])
            assert out['Q']==row['Q'] and out['basis_seed']==row['seed']
            assert out['columns']==int(row['arm'][1:])
            check_known(out)
            scalar=out['scalar']
        by_block.setdefault((row['target'],row['seed_index']),{})[row['arm']]=scalar
    assert len(by_block)==15
    for key,block in by_block.items():
        assert set(block)=={'B195','B256','rho'},key
        assert len(set(block.values()))==1,key
    print(json.dumps({'arms':45,'admissions':2,'matched_blocks':15,
                      'independent_public_group_checks':47,
                      'knownlog_payload_replays':32,'status':'pass'}))

if __name__=='__main__': main()
