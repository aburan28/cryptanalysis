import json,subprocess,sys,statistics as st
A,B,ROUNDS,REPEATS,SEED=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),sys.argv[5]
def cmd(bn):return[bn,"run","secp256k1","--bits","20","--factor-base","prime-abscissa:size=256","--oracle","mitm","--repeats",str(REPEATS),"--rho-runs","0","--seed",SEED,"--json"]
sa=[];sb=[]
for r in range(ROUNDS):
    order=[(A,sa),(B,sb)] if r%2==0 else [(B,sb),(A,sa)]
    for bn,acc in order:
        d=json.loads(subprocess.run(cmd(bn),capture_output=True,text=True).stdout)
        for rep in d["result"]["reports"]: acc.append(rep["decomposition"]["setup"]["wall_ns"])
def s(x):return dict(n=len(x),min=min(x),p10=round(st.quantiles(x,n=10)[0]),median=round(st.median(x)))
print("A(baseline):",s(sa)); print("B(tuned)   :",s(sb))
print(f"min ratio B/A = {min(sb)/min(sa):.4f}  median ratio = {st.median(sb)/st.median(sa):.4f}")
