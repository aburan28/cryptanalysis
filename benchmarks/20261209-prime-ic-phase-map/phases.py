import json,subprocess,sys
B=sys.argv[1]
def run(args):
    d=json.loads(subprocess.run([B,"run",*args,"--rho-runs","0","--seed","20260922","--json"],capture_output=True,text=True).stdout)
    reps=d["result"]["reports"]
    agg={}
    for r in reps:
        dec=r["decomposition"]
        comp={
          "factor_base_ns":r["factor_base"]["cost"]["wall_ns"],
          "setup_ns":dec["setup"]["wall_ns"],
          "walk_ns":dec["cost"]["wall_ns"],
          "linalg_ns":r["linear_algebra"]["cost"]["wall_ns"],
          "total_wall_ns":int(r["wall_seconds"]*1e9),
          "trials":dec["cost"]["native"].get("trials",0),
          "relations":dec.get("relations_found",0),
        }
        for k,v in comp.items(): agg[k]=agg.get(k,0)+v
    n=len(reps); 
    for k in agg: agg[k]//=n
    return agg,d["verified"]
for label,args in [
  ("mitm size256 bits20",["secp256k1","--bits","20","--factor-base","prime-abscissa:size=256","--oracle","mitm","--repeats","4"]),
  ("subtract size256 bits20",["secp256k1","--bits","20","--factor-base","prime-abscissa:size=256","--oracle","subtract","--repeats","4"]),
  ("mitm size128 bits18",["secp256k1","--bits","18","--factor-base","prime-abscissa:size=128","--oracle","mitm","--repeats","4"]),
  ("subtract size128 bits18",["secp256k1","--bits","18","--factor-base","prime-abscissa:size=128","--oracle","subtract","--repeats","4"]),
]:
    try:
        a,v=run(args); print(f"{label:28} verified={v} ",{k:a[k] for k in ['factor_base_ns','setup_ns','walk_ns','linalg_ns','total_wall_ns','trials','relations']})
    except Exception as e: print(label,"ERR",e)
