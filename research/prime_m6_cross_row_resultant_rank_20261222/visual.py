#!/usr/bin/env python3
"""Render the cross-row rank gate as a one-page PDF."""
import json
from pathlib import Path
from reportlab.lib import colors
from reportlab.pdfgen import canvas

HERE = Path(__file__).resolve().parent
ROWS = [json.loads(line) for line in (HERE / "results.jsonl").read_text().splitlines()]
c = canvas.Canvas(str(HERE / "REPORT.pdf"), pagesize=(612,792))
c.setTitle("Cross-row resultant separability component screen")

def label(x,y,value,size=10,bold=False,color=colors.HexColor("#142b3d")):
    c.setFillColor(color)
    c.setFont("Helvetica-Bold" if bold else "Helvetica",size)
    c.drawString(x,y,value)

c.setFillColor(colors.HexColor("#edf4f6"))
c.rect(0,681,612,111,stroke=0,fill=1)
label(44,749,"Cross-row resultant rank",19,True)
label(44,726,"Prime-field six-summand component gate",11)
label(44,706,"Exact separable value-table screen; four ordinary toy curves",9)
label(44,652,"Frozen mechanism",12,True)
label(44,633,"For coordinate-only Q, evaluate H_Q(U,X)=Res_Z(F_Q(Z),S3(U,X,Z)).",9)
label(44,617,"A sum of k separable row/column terms needs k >= matrix rank.",9)
label(44,601,"Natural p_rel = distinct eligible six-sums / (r - 1 - N).",9)
headers=["r","N","m","rank","D6","optimistic / sqrt(r)"]
xs=[48,124,159,200,262,374]
c.setFillColor(colors.HexColor("#153b52"))
c.roundRect(44,547,524,30,6,stroke=0,fill=1)
for x,h in zip(xs,headers): label(x,558,h,9,True,colors.white)
for i,row in enumerate(ROWS):
    y=524-32*i
    if i%2==0:
        c.setFillColor(colors.HexColor("#f1f6f7")); c.rect(44,y-9,524,29,stroke=0,fill=1)
    vals=[f"{row['r']:,}",str(row['n']),str(row['pair_x']),str(row['rank']),f"{row['six_support']:,}",f"{row['optimistic_words_over_sqrt_r']:,.0f}x"]
    for x,v in zip(xs,vals): label(x,y,v,10)
label(44,374,"Observed decision",12,True)
for j,line in enumerate([
    "All four matrices have full rank on the pair-sum x grid.",
    "The exact separable factor table therefore needs 2m^2 words per Q.",
    "With m = Theta(N^2), N = Theta(r^(1/6)) and full rank persisting,",
    "N successful rows cost Omega(r^(5/6)) factor-word work.",
]): label(44,353-18*j,line,9)
label(44,262,"Scope and verification",12,True)
for j,line in enumerate([
    "Sage replay: first two ranks, exact support, six actual resultants.",
    "Grid Fp counts include cold selection, pair sums, F_Q and elimination.",
    "Full rank at toy sizes is not an asymptotic rank theorem.",
    "Other compressed circuits and zero-pattern methods remain open.",
    "No cold ECDLP solve or attack-performance claim is made.",
]): label(44,241-18*j,line,9)
label(44,72,"Source: PROTOCOL.md, results.jsonl, sage_audit.jsonl, REPORT.md",8)
label(44,55,"Frozen source 2494bc92cfd2  |  2026-12-22 UTC",8)
c.save()
