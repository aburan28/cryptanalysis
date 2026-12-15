"""Display measured frontiers and the point permutation counts."""
import json
from pathlib import Path
import matplotlib.pyplot as plt

def records(run):
    lines=(Path("..") / run / "tests.stdout").read_text().splitlines()
    return [json.loads(row[row.index("{"):]) for row in lines if "{" in row]

plt.rcParams.update({"svg.fonttype":"none","font.size":9})
fig,(left,right)=plt.subplots(1,2,figsize=(6.6,2.9))
fig.subplots_adjust(left=.10,right=.96,top=.81,bottom=.23,wspace=.42)
matches=[r for r in records("al") if r.get("depth",0)>=9]
for key,name,color in [("23","23 inputs","#007264"),("529","529 inputs","#b75822")]:
    left.plot([r["depth"] for r in matches],[r["matches"].get(key,0) for r in matches],
              "o-",color=color,label=name,markersize=4)
left.set_xticks([9,10,11,12,13])
left.set(yscale="symlog",ylim=(-.1,5000),title="Rational collisions",xlabel="Chain length")
left.set_yticks([0,1,10,100,1000],["0","1","10","100","1,000"])
left.legend(loc="upper left",frameon=False,fontsize=8)
front=[r for r in records("an") if "size" in r]
right.plot([r["depth"] for r in front],[r["size"] for r in front],color="#203852",lw=2)
right.set(xticks=[1,8,16,24,32],title="Distinct joint actions",xlabel="Chain length")
right.set_yticks([0,4000000,8000000,12000000,16000000],["0","4M","8M","12M","16M"])
for ax in (left,right):
    ax.grid(axis="y",color="#dfe6ef")
    ax.tick_params(length=0)
    ax.spines[:].set_visible(False)
for fmt in ["pdf","png","svg"]:
    fig.savefig("joint-slice."+fmt,dpi=150)
p=Path("joint-slice.svg")
p.write_text("".join(line.rstrip()+"\n" for line in p.read_text().splitlines()))
