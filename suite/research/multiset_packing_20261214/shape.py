from scan import *
from dual import cover
masks,_=incidence(Path(sys.argv[1]))
for deg,scopes in [(10,[L|x for x in [200,516,588,204,712,644,652,708,140,132,76,196]]),(9,[L^1025|x for x in [200,516,128,72,4]])]:
    for s in scopes:
        z=dual(sorted(p for p,m in masks.items() if m&s),deg)
        c=Counter()
        for p,v in z.items():
            k=next((a for a in v if a),1)
            c[bytes(a*pow(k,-1,13)%13 for a in v)]+=1
        print(deg,s,s&716,len(z),len(v),len(c),c[bytes(len(v))],c.most_common(1)[0][1],flush=True)
