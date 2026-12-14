from pathlib import Path
from functools import lru_cache
from collections import Counter
import sys
sys.path.insert(0,str(Path('../multiset_packing_20261214').resolve()))
from test_packing import bits, L, S, audit, domains

def certify(tmp,m):
    prices={}
    missed={}
    for line in Path('prices.txt').read_text().splitlines():
        i,b,w=line.split()
        if i=='fee':
            fee=int(w)
        elif i=='miss':
            missed[int(b)]=int(w)
        else:
            assert m[int(i)]&int(b) and int(w)>0
            prices[int(i),int(b)]=int(w)
    assert set(missed)==set(bits(8191))
    counts={b:sum(bool(r&b) for r in m) for b in missed}
    total=57*fee+sum(prices.values())+sum((58-counts[b])*v for b,v in missed.items())
    print('Upper budget',total,flush=True)
    assert total<22000000

    @lru_cache(None)
    def cost(p,scope):
        return sum(prices.get((p,b),0) for b in bits(scope&m[p]))

    @lru_cache(None)
    def base(scope):
        return fee+sum(missed[b] for b in bits(8191^scope))

    @lru_cache(None)
    def cheapest(scope,left,heavy):
        if not left:
            return 10**10 if heavy else 0
        least=10**10
        for p,r in enumerate(m):
            hit=r&scope
            if not hit&(left&-left) or hit&~left:
                continue
            met=(r&heavy).bit_count()>=2 and hit&heavy
            least=min(least,cost(p,scope)+cheapest(scope,left^hit,0 if met else heavy))
        return least

    assert all(not (r&4331 and r&3860) for r in m)
    for scope in range(8192):
        h=8-(scope&L).bit_count()
        if h==0 and scope&128 and (scope&S).bit_count()>=4:
            continue
        a,b=scope&4331,scope&3860
        charge=base(scope)+cheapest(a,a,4130)+cheapest(b,b,2320)
        assert charge>=1000000*int(h>=2),(scope,charge)

    for name,n in [('low.txt',113891),('high4-128',37356),('high512-128',37551)]:
        least=10**10
        count=0
        for line in (tmp/name).read_text().splitlines():
            scope,*row=map(int,line.split())
            assert all(sum(bool(m[p]&b) for p in row)==1 for b in bits(scope))
            score=base(scope)+sum(cost(p,scope) for p in row)
            least=min(least,score)
            count+=1
        print(name,count,least)
        assert count==n and least>=1000000*int(name=='low.txt')
    return total

if __name__=='__main__':
    path=Path(sys.argv[1])
    sites,m=domains()
    certify(path,m)
    for sub in sys.argv[2:]:
        audit(Path(sub),'/tmp/T782-check')
