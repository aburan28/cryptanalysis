import json,subprocess,sys,statistics as st
A,B,ROUNDS=sys.argv[1],sys.argv[2],int(sys.argv[3])
def cmd(bn):return[bn,"run","secp256k1","--bits","20","--factor-base","prime-abscissa:size=512","--oracle","mitm","--repeats","6","--rho-runs","0","--seed","20260922","--json"]
def la(bn):
    d=json.loads(subprocess.run(cmd(bn),capture_output=True,text=True).stdout)
    return (sum(r["linear_algebra"]["cost"]["wall_ns"] for r in d["result"]["reports"]),
            sum(r["linear_algebra"]["cost"]["native"].get("row_ops",0) for r in d["result"]["reports"]) if d["result"]["reports"][0]["linear_algebra"]["cost"].get("native") else None,
            d["verified"])
sa=[];sb=[];ra=set();rb=set()
for r in range(ROUNDS):
    order=[(A,sa,ra),(B,sb,rb)] if r%2==0 else [(B,sb,rb),(A,sa,ra)]
    for bn,acc,rops in order:
        v,ro,ok=la(bn); acc.append(v); rops.add(ro)
print(f"size512 mitm bits20: A(base) min={min(sa)} median={round(st.median(sa))}  B(tuned) min={min(sb)} median={round(st.median(sb))}")
print(f"  min_ratio={min(sb)/min(sa):.3f} median_ratio={st.median(sb)/st.median(sa):.3f}  row_ops A={ra} B={rb}")
