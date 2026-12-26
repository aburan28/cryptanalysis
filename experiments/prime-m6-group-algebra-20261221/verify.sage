"""Independent Sage/group-algebra replay; does not import run.py or use FFT."""
import hashlib,itertools,json,sys
from collections import Counter,defaultdict
from sage.all import GF,EllipticCurve
raw=json.load(open(sys.argv[1]));seed=json.load(open(sys.argv[2]));master=bytes.fromhex(seed['master_hex'])
def word(ci,domain,k):
    z=master+b'\0'+seed['study'].encode()+b'\0'+str(ci).encode()+b'\0'+domain.encode()+b'\0'+k.to_bytes(8,'big')
    return int.from_bytes(hashlib.sha256(z).digest()[:8],'big')
for ci,d in enumerate(raw['curves']):
    p,a,b,r,n=(d[k] for k in ('p','a','b','r','N'))
    K=GF(p);E=EllipticCurve(K,[a,b]); assert E.cardinality()==r and E.is_ordinary()
    used=set()
    for domain,record,attempts,lo,width in [('base',d['base'],d['base_attempts'],0,p//3),('target',d['targets'],d['target_attempts'],(2*p+2)//3,p-(2*p+2)//3)]:
        chosen=[]
        for k,(x,why) in enumerate(attempts):
            assert x==lo+word(ci,domain,k)%width
            rhs=K(x*x*x+a*x+b)
            if x in used:reason='duplicate_x'
            elif not rhs.is_square():reason='nonsquare'
            else:
                reason='accepted';y=int(rhs.sqrt());y=y if y%2==0 else p-y
                used.add(x);chosen.append([x,y])
            assert why==reason
        assert chosen==record
    base=[E(K(x),K(y)) for x,y in d['base']]
    targets=[E(K(x),K(y)) for x,y in d['targets']]
    B=[base[j*n:(j+1)*n] for j in range(6)]
    G=base[0]; assert [int(G[0]),int(G[1])]==d['generator']
    h=hashlib.sha256();table={};P=E(0)
    for k in range(r):
        assert P not in table
        table[P]=k
        x,y=(0,0) if P==E(0) else (int(P[0]),int(P[1]))
        for z in (k,x,y):h.update(z.to_bytes(8,'big'))
        P+=G
    assert P==E(0) and len(table)==r and h.hexdigest()==d['cyclic_table_sha256']
    labels=[[table[P] for P in side] for side in B]
    assert labels==d['factor_base_labels']
    assert [table[Q] for Q in targets]==d['target_labels']
    coefficients=Counter({0:1})
    for side in labels:
        nextc=Counter()
        for k,c in coefficients.items():
            for j in side:nextc[(k+j)%r]+=c
        coefficients=nextc
    assert sum(coefficients.values())==n**6
    assert len(coefficients)==d['fft']['nonzero_coefficients']
    assert max(coefficients.values())==d['fft']['max_coefficient']
    left=defaultdict(list)
    for ix in itertools.product(range(n),repeat=3):left[sum((B[j][ix[j]] for j in range(3)),E(0))].append(ix)
    right=[(ix,sum((B[j+3][ix[j]] for j in range(3)),E(0))) for ix in itertools.product(range(n),repeat=3)]
    hits=[];sample_hits=[]
    for ti,Q in enumerate(targets):
        drow=d['target_rows'][ti]
        assert drow['cyclic_label']==table[Q]
        assert drow['fft_count']==coefficients[table[Q]]
        observed=[]
        for ix,R in right:
            for jx in left.get(Q-R,()):
                combo=jx+ix; assert sum((B[j][combo[j]] for j in range(6)),E(0))==Q
                observed.append([ti,*combo]);hits.append([ti,*combo])
        assert len(observed)==drow['direct_hits']==drow['fft_count']
        samples=[]
        for k in range(256):
            ix=[word(ci,'tuple',ti*256*6+k*6+j)%n for j in range(6)]
            if sum((B[j][ix[j]] for j in range(6)),E(0))==Q:
                samples.append([k,*ix]);sample_hits.append([ti,k,*ix])
        assert samples==drow['sampled_hits']
    assert sorted(hits)==sorted(d['all_direct_hits'])
    assert sample_hits==d['sampled_hits']
    print(f"replayed r={r} cyclic_entries={len(table)} support={len(coefficients)} direct={len(hits)} sample={len(sample_hits)}")
K=GF(127);E=EllipticCurve(K,[2,3]);P=E(K(3),K(6));T=E(K(126),K(0))
assert P+(-P)==E(0) and T+T==E(0) and P[0]==(-P)[0] and P!=-P
print('independent replay and exceptional full-point controls passed')
