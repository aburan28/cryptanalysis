import json,subprocess,sys,statistics as st
B=sys.argv[1]; INV=int(sys.argv[2])
CONFIGS={
 "mitm-size256-bits20":["secp256k1","--bits","20","--factor-base","prime-abscissa:size=256","--oracle","mitm","--repeats","4"],
 "subtract-size256-bits20":["secp256k1","--bits","20","--factor-base","prime-abscissa:size=256","--oracle","subtract","--repeats","4"],
 "mitm-size128-bits18":["secp256k1","--bits","18","--factor-base","prime-abscissa:size=128","--oracle","mitm","--repeats","4"],
 "subtract-size128-bits18":["secp256k1","--bits","18","--factor-base","prime-abscissa:size=128","--oracle","subtract","--repeats","4"],
}
res={}
for name,args in CONFIGS.items():
    phases={"factor_base_ns":[],"setup_ns":[],"walk_ns":[],"linalg_ns":[],"total_wall_ns":[]}
    verified=True; trials=relations=None
    for _ in range(INV):
        d=json.loads(subprocess.run([B,"run",*args,"--rho-runs","0","--seed","20260922","--json"],capture_output=True,text=True).stdout)
        verified=verified and d["verified"]
        for r in d["result"]["reports"]:
            dec=r["decomposition"]
            phases["factor_base_ns"].append(r["factor_base"]["cost"]["wall_ns"])
            phases["setup_ns"].append(dec["setup"]["wall_ns"])
            phases["walk_ns"].append(dec["cost"]["wall_ns"])
            phases["linalg_ns"].append(r["linear_algebra"]["cost"]["wall_ns"])
            phases["total_wall_ns"].append(int(r["wall_seconds"]*1e9))
            trials=dec["cost"]["native"].get("trials",0); relations=dec.get("relations_found",0)
    res[name]={"verified":verified,"trials":trials,"relations":relations,
               "median_ns":{k:round(st.median(v)) for k,v in phases.items()},
               "min_ns":{k:min(v) for k,v in phases.items()},
               "samples":len(phases["setup_ns"])}
print(json.dumps(res,indent=2))
