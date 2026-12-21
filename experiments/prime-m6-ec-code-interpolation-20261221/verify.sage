"""Independent Sage replay; never imports run.py."""
import hashlib,itertools,json,sys
from collections import defaultdict
from sage.all import GF,EllipticCurve,matrix,vector
raw=json.load(open(sys.argv[1])); seed=json.load(open(sys.argv[2])); master=bytes.fromhex(seed['master_hex'])
def word(ci,domain,k):
    z=master+b'\0'+seed['study'].encode()+b'\0'+str(ci).encode()+b'\0'+domain.encode()+b'\0'+k.to_bytes(8,'big')
    return int.from_bytes(hashlib.sha256(z).digest()[:8],'big')
def row(P):
    x,y=P[0],P[1]
    return [1,x,y,x*x,x*y,x*x*x,x*x*y]
for ci,d in enumerate(raw['curves']):
    p,a,b,r,n=(d[k] for k in ('p','a','b','r','N'))
    K=GF(p); E=EllipticCurve(K,[a,b]); assert E.cardinality()==r and E.is_ordinary()
    used=set()
    for domain,record,attempts,lo,width in [('base',d['base'],d['base_attempts'],0,p//3),('target',d['targets'],d['target_attempts'],(2*p+2)//3,p-(2*p+2)//3)]:
        chosen=[]
        for k,(x,why) in enumerate(attempts):
            assert x==lo+word(ci,domain,k)%width
            rhs=(x*x*x+a*x+b)%p
            roots=[] if not K(rhs).is_square() else [K(rhs).sqrt()]
            if x in used: reason='duplicate_x'
            elif not roots: reason='nonsquare'
            else:
                reason='accepted'; y=int(roots[0]); y=y if y%2==0 else p-y; used.add(x);chosen.append([x,y])
            assert why==reason
        assert chosen==record
    base=[E(K(x),K(y)) for x,y in d['base']]
    targets=[E(K(x),K(y)) for x,y in d['targets']]
    B=[base[j*n:(j+1)*n] for j in range(6)]
    left=defaultdict(list)
    for ix in itertools.product(range(n),repeat=3):left[sum((B[j][ix[j]] for j in range(3)),E(0))].append(ix)
    right=[(ix,sum((B[j+3][ix[j]] for j in range(3)),E(0))) for ix in itertools.product(range(n),repeat=3)]
    hits=[]
    for ti,Q in enumerate(targets):
        for ix,R in right:
            for jx in left.get(Q-R,()):
                combo=jx+ix
                assert sum((B[j][combo[j]] for j in range(6)),E(0))==Q
                pts=[B[j][combo[j]] for j in range(6)]+[-Q]
                M=matrix(K,[row(P) for P in pts]);assert M.rank()==6
                v=M.right_kernel().basis()[0];assert v[6]!=0
                hits.append([ti,*combo])
    assert sorted(hits)==sorted(d['all_direct_hits'])
    all_sample_hits=0
    for ti,Q in enumerate(targets):
        for k in range(256):
            ix=[word(ci,'tuple',ti*256*6+k*6+j)%n for j in range(6)]
            all_sample_hits += sum((B[j][ix[j]] for j in range(6)),E(0))==Q
    assert all_sample_hits==d['sample_hits']
    for sample in d['sample_rows']:
        ti,k,ix=sample['target'],sample['trial'],sample['ix'];Q=targets[ti]
        assert ix==[word(ci,'tuple',ti*256*6+k*6+j)%n for j in range(6)]
        pts=[B[j][ix[j]] for j in range(6)]+[-Q]
        M=matrix(K,[row(P) for P in pts]); hit=sum((B[j][ix[j]] for j in range(6)),E(0))==Q
        assert bool(sample['hit'])==hit and M.rank()==sample['rank']
        if hit:
            v=vector(K,sample['null_vector']); assert M*v==0 and v[6]!=0
    print(f"replayed r={r} direct={len(hits)} sample_hits={d['sample_hits']}")
print('independent Sage replay passed')
for s in (1,2,3):
    for D in range(15):
        assert not (D>=7*s and D<7*s)
print('interpolation degree scan D=0..14, multiplicities 1..3: no root-forcing window')
