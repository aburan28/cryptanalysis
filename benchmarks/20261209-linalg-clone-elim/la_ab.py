import json,subprocess,sys,statistics as st
A,B,ROUNDS=sys.argv[1],sys.argv[2],int(sys.argv[3])
def cmd(bn,oracle,size,bits,rep):return[bn,"run","secp256k1","--bits",bits,"--factor-base",f"prime-abscissa:size={size}","--oracle",oracle,"--repeats",str(rep),"--rho-runs","0","--seed","20260922","--json"]
def la(bn,args):
    d=json.loads(subprocess.run(cmd(bn,*args),capture_output=True,text=True).stdout)
    return sum(r["linear_algebra"]["cost"]["wall_ns"] for r in d["result"]["reports"]), d["verified"]
for args in [("mitm","256","20","8"),("subtract","128","18","8")]:
    sa=[];sb=[];va=vb=True
    for r in range(ROUNDS):
        order=[(A,sa),(B,sb)] if r%2==0 else [(B,sb),(A,sa)]
        for bn,acc in order:
            v,ok=la(bn,args); acc.append(v)
    print(f"{args}: A(base) min={min(sa)} median={round(st.median(sa))}  B(tuned) min={min(sb)} median={round(st.median(sb))}  median_ratio={st.median(sb)/st.median(sa):.3f}")
