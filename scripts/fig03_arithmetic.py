#!/usr/bin/env python3
"""Figure 3: exact primitive direction classes for (p,q)=(1,1)."""
from pathlib import Path
from math import gcd
import csv
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/"figures"; DATA=ROOT/"data"; OUT.mkdir(exist_ok=True); DATA.mkdir(exist_ok=True)
plt.rcParams.update({"font.family":"serif","font.serif":["STIXGeneral","DejaVu Serif"],"mathtext.fontset":"stix","font.size":8.5,"pdf.fonttype":42,"ps.fonttype":42,"svg.fonttype":"none"})
p=q=1; N0=2; points=[]
for a in range(-8,9):
 for b in range(-8,9):
  if (a,b)==(0,0) or gcd(abs(a),abs(b))!=1: continue
  g1=gcd(abs(p*a-q*b),abs(q*a+p*b))
  g2=gcd(N0,abs(p*a-q*b))
  assert g1==g2
  oddodd=(a%2==1 and b%2==1)
  assert (g1==2)==oddodd
  points.append((a,b,g1))
counts={k:sum(row[2]==k for row in points) for k in (1,2)}
with (DATA/"arithmetic_square_counts.csv").open("w",newline="") as f:
 w=csv.writer(f); w.writerow(["region","radius_or_box","class_g","count","primitive_total","observed_proportion","limiting_proportion"])
 for k in (1,2): w.writerow(["square",8,k,counts[k],len(points),f"{counts[k]/len(points):.12g}","2/3" if k==1 else "1/3"])
# This exact finite square is an illustration only; limits are stated separately.
fig,axs=plt.subplots(1,2,figsize=(6.5,3.0),constrained_layout=True)
blue="#21618c"; orange="#d9772b"; gridc="#d7dce0"
ax=axs[0]; ax.set_title("(a) Ambient-primitive directions",loc="left",fontsize=9)
ax.set_aspect("equal"); ax.set_xlim(-8.8,8.8); ax.set_ylim(-8.8,8.8)
ax.set_xticks(range(-8,9,2)); ax.set_yticks(range(-8,9,2)); ax.grid(color=gridc,lw=.4)
for cls,color,marker in [(1,blue,"o"),(2,orange,"s")]:
 xs=[a for a,b,g in points if g==cls]; ys=[b for a,b,g in points if g==cls]
 ax.scatter(xs,ys,s=11,marker=marker,c=color,edgecolors="white",linewidths=.25,zorder=3,label=fr"$g={cls}$")
ax.axhline(0,color="#59636a",lw=.55); ax.axvline(0,color="#59636a",lw=.55)
ax.set_xlabel("$a$"); ax.set_ylabel("$b$"); ax.tick_params(labelsize=7,length=0)

ax=axs[1]; ax.set_title("(b) Residue classes modulo 2",loc="left",fontsize=9)
classes=[((1,0),"$g=1$"),((0,1),"$g=1$"),((1,1),"$g=2$")]
for idx,((a,b),label) in enumerate(classes):
 xx=idx*1.25; color=orange if (a,b)==(1,1) else blue; marker="s" if color==orange else "o"
 ax.scatter([xx],[.62],s=65,marker=marker,color=color,edgecolor="white",zorder=3)
 ax.text(xx,.43,fr"$({a},{b})$",ha="center",fontsize=8)
 ax.text(xx,.24,label,ha="center",fontsize=8,color=color)
 ax.text(xx,.08,r"limit $1/3$",ha="center",fontsize=7)
ax.set_xlim(-.6,3.1); ax.set_ylim(-.1,1.0); ax.axis("off")
ax.text(.5,-.02,r"Combined: $g=1$ has density $2/3$; $g=2$ has density $1/3$",ha="center",fontsize=7.2)
ax.text(.5,.91,r"$\mathbb{P}^1(\mathbb{F}_2)$: each class has limiting density $1/3$",ha="center",fontsize=7.4)
fig.savefig(OUT/"fig03_arithmetic.pdf",bbox_inches="tight"); fig.savefig(OUT/"fig03_arithmetic.svg",bbox_inches="tight"); fig.savefig(OUT/"fig03_arithmetic.png",dpi=360,bbox_inches="tight")
