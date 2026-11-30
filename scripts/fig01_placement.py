#!/usr/bin/env python3
"""Figure 1: exact translation-count illustration for the placement weight."""
from pathlib import Path
from math import prod
import csv
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures"
DATA = ROOT / "data"
OUT.mkdir(exist_ok=True); DATA.mkdir(exist_ok=True)
plt.rcParams.update({"font.family":"serif", "font.serif":["STIXGeneral","DejaVu Serif"],
                     "mathtext.fontset":"stix", "font.size":8.5,
                     "axes.labelsize":8.5, "pdf.fonttype":42, "ps.fonttype":42,
                     "svg.fonttype":"none"})

n=8; u=(2,3); v=(5,1); X=(1,2)
verts=[X,(X[0]+u[0],X[1]+u[1]),(X[0]+v[0],X[1]+v[1])]
W=max(0,u[0],v[0])-min(0,u[0],v[0]); H=max(0,u[1],v[1])-min(0,u[1],v[1])
anchors=[(x,y) for x in range(n-W) for y in range(n-H)]
def valid(anchor):
    return all(0 <= anchor[0]+dx < n and 0 <= anchor[1]+dy < n
               for dx,dy in [(0,0),u,v])
assert W==5 and H==3 and len(anchors)==15
assert all(valid(a) for a in anchors)
assert sum(valid((x,y)) for x in range(n) for y in range(n))==15
def span_weight(n_,W_,H_): return max(n_-W_,0)*max(n_-H_,0)
assert span_weight(n,n,H)==0 and span_weight(n,W,n)==0
# Directly enumerate translations in two boundary cases with a span of n.
def count_for_legs(legs):
    return sum(all(0 <= x+dx < n and 0 <= y+dy < n
                   for dx,dy in [(0,0),*legs])
               for x in range(n) for y in range(n))
assert count_for_legs([(8,0),(0,1)])==0
assert count_for_legs([(1,0),(0,8)])==0
# Negative-coordinate example: u=(-2,1), v=(1,-2), base anchor (2,2).
neg=[(-2,1),(1,-2)]
Wneg=max(0,*[t[0] for t in neg])-min(0,*[t[0] for t in neg])
Hneg=max(0,*[t[1] for t in neg])-min(0,*[t[1] for t in neg])
assert Wneg==3 and Hneg==3
assert sum(all(0<=a[0]+dx<n and 0<=a[1]+dy<n for dx,dy in [(0,0),*neg])
           for a in [(x,y) for x in range(n) for y in range(n)])==(n-Wneg)*(n-Hneg)
with (DATA/"placement_checks.csv").open("w",newline="") as f:
    w=csv.writer(f); w.writerow(["case","n","u","v","W","H","enumerated_placements","formula_placements"])
    w.writerow(["requested",n,u,v,W,H,15,(n-W)*(n-H)])
    w.writerow(["negative-coordinate",n,neg[0],neg[1],Wneg,Hneg,(n-Wneg)*(n-Hneg),(n-Wneg)*(n-Hneg)])
    w.writerow(["span-W-equals-n",n,(8,0),(0,1),8,1,0,0])
    w.writerow(["span-H-equals-n",n,(1,0),(0,8),1,8,0,0])

fig,axs=plt.subplots(1,2,figsize=(4.95,2.45),constrained_layout=True)
blue="#21618c"; orange="#d9772b"; teal="#168a87"; gray="#68737d"
def grid(ax):
    ax.set_xlim(-.55,7.55); ax.set_ylim(-.65,7.65); ax.set_aspect("equal")
    ax.set_xticks(range(8)); ax.set_yticks(range(8)); ax.grid(color="#d7dce0",lw=.45)
    ax.tick_params(labelsize=7,length=0); ax.set_xlabel("grid points (0 to 7)")
    ax.set_ylabel("grid points (0 to 7)")
    ax.set_axisbelow(True)

ax=axs[0]; grid(ax)
ax.set_title("(a) One placement",loc="left",fontsize=9)
# Bounding box of the three vertices is 5 by 3 unit intervals.
ax.add_patch(Rectangle((1,2),W,H,fill=False,ls=(0,(3,2)),lw=1.1,ec=gray,zorder=2))
ax.add_patch(Polygon(verts,closed=True,facecolor=blue,alpha=.12,edgecolor=blue,lw=1.4,zorder=3))
ax.scatter(*zip(*verts),s=15,color=blue,zorder=4)
ax.scatter([X[0]],[X[1]],s=30,marker="s",color=orange,edgecolor="white",lw=.5,zorder=5)
ax.annotate("$X=(1,2)$",X,xytext=(8,-17),textcoords="offset points",color=orange,fontsize=8)
ax.annotate("$u=(2,3)$",(2.1,3.1),xytext=(-4,8),textcoords="offset points",color=blue,fontsize=8)
ax.annotate("$v=(5,1)$",(3.6,2.9),xytext=(3,-8),textcoords="offset points",color=blue,fontsize=8)
ax.annotate("",xy=(6,1.72),xytext=(1,1.72),arrowprops=dict(arrowstyle="<->",lw=.8,color=gray))
ax.text(3.5,1.42,"$W=5$",ha="center",fontsize=8,color="#252d32")
ax.annotate("",xy=(6.25,5),xytext=(6.25,2),arrowprops=dict(arrowstyle="<->",lw=.8,color=gray))
ax.text(6.15,5.18,"$H=3$",ha="center",fontsize=8,color="#252d32")
ax.text(.02,.02,"8 lattice points per axis = 7 unit intervals",transform=ax.transAxes,fontsize=6.8,color="#424a50")

ax=axs[1]; grid(ax); ax.set_title("(b) Valid anchor positions",loc="left",fontsize=9)
# Two faint valid translated copies.
for anchor,alpha in [((0,0),.18),((2,4),.25)]:
    pts=[(anchor[0]+dx,anchor[1]+dy) for dx,dy in [(0,0),u,v]]
    ax.add_patch(Polygon(pts,closed=True,facecolor=blue,alpha=alpha,edgecolor=blue,lw=.9,zorder=2))
# Set of 15 allowed anchors; circle marker highlights points, not grid cells.
ax.scatter([a[0] for a in anchors],[a[1] for a in anchors],s=15,marker="o",color=orange,
           edgecolor="white",lw=.35,zorder=4,label="15 valid anchors")
ax.legend(loc="upper left",frameon=True,framealpha=.94,fontsize=7,handlelength=1)

fig.savefig(OUT/"fig01_placement.pdf",bbox_inches="tight")
fig.savefig(OUT/"fig01_placement.svg",bbox_inches="tight")
fig.savefig(OUT/"fig01_placement.png",dpi=360,bbox_inches="tight")
