#!/usr/bin/env python3
"""Figure 2: Gaussian multiplication followed by primitive-ray reduction."""
from pathlib import Path
from math import gcd
import matplotlib.pyplot as plt
from matplotlib.patches import Arc
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/"figures"; OUT.mkdir(exist_ok=True)
plt.rcParams.update({"font.family":"serif","font.serif":["STIXGeneral","DejaVu Serif"],"mathtext.fontset":"stix","font.size":8.5,"pdf.fonttype":42,"ps.fonttype":42,"svg.fonttype":"none"})
p=q=1; z=(1,1); c=p*z[0]-q*z[1],q*z[0]+p*z[1]; g=gcd(abs(c[0]),abs(c[1])); y=(c[0]//g,c[1]//g)
assert z==(1,1) and c==(0,2) and g==2 and y==(0,1)
assert gcd(*z)==1 and gcd(*y)==1 and c==(2*y[0],2*y[1])
assert z[0]*y[1]-z[1]*y[0]==1 and z[0]*y[0]+z[1]*y[1]==1
fig,axs=plt.subplots(1,2,figsize=(4.65,2.35),constrained_layout=True)
blue="#21618c"; orange="#d9772b"; teal="#168a87"; gridc="#d7dce0"
for ax in axs:
 ax.set_xlim(-.45,2.55); ax.set_ylim(-.35,2.55); ax.set_aspect("equal")
 ax.set_xticks(range(-0,3)); ax.set_yticks(range(3)); ax.grid(color=gridc,lw=.45)
 ax.axhline(0,color="#49535a",lw=.7); ax.axvline(0,color="#49535a",lw=.7); ax.tick_params(labelsize=7,length=0)
 ax.set_xlabel("real coordinate"); ax.set_ylabel("imaginary coordinate")
ax=axs[0]; ax.set_title("(a) Multiplication by $1+i$",loc="left",fontsize=9)
ax.annotate("",xy=z,xytext=(0,0),arrowprops=dict(arrowstyle="-|>",lw=1.7,color=blue))
ax.scatter([1],[1],s=18,color=blue,zorder=3); ax.text(1.04,1.08,r"$z=(1,1)$",color=blue)
ax.annotate("",xy=c,xytext=(0,0),arrowprops=dict(arrowstyle="-|>",lw=1.5,ls="--",color=orange))
ax.scatter([0],[2],s=22,marker="s",color=orange,zorder=4); ax.text(.08,2.12,r"$(1+i)z=(0,2)$",color=orange)
ax.add_patch(Arc((0,0),.95,.95,theta1=45,theta2=90,color=teal,lw=1.1))
ax.annotate("",xy=(.02,.48),xytext=(.11,.45),arrowprops=dict(arrowstyle="-|>",color=teal,lw=.8))
ax.text(.64,.40,r"$45^\circ$",color=teal)
ax.text(.04,.94,r"$N_0=2$",transform=ax.transAxes,fontsize=8,va="top")
ax=axs[1]; ax.set_title("(b) Divide by the content",loc="left",fontsize=9)
# Same ray, distinct visual encodings and separate vector endpoints are retained.
ax.annotate("",xy=(0,2),xytext=(0,0),arrowprops=dict(arrowstyle="-|>",lw=1.5,ls="--",color=orange))
ax.scatter([0],[2],s=22,marker="s",color=orange,zorder=4)
ax.text(.10,2.08,r"$(c,d)=(0,2)$",color=orange)
ax.annotate("",xy=(0,1),xytext=(0,0),arrowprops=dict(arrowstyle="-|>",lw=1.8,color=blue))
ax.scatter([0],[1],s=20,color=blue,zorder=4)
ax.text(.10,.78,r"$y=(e,f)=(0,1)$",color=blue)
ax.text(1.38,1.72,r"$g=2$",fontsize=7.5)
ax.text(1.38,1.52,r"$(c,d)=g y$",fontsize=7.5)
fig.savefig(OUT/"fig02_primitive.pdf",bbox_inches="tight"); fig.savefig(OUT/"fig02_primitive.svg",bbox_inches="tight"); fig.savefig(OUT/"fig02_primitive.png",dpi=360,bbox_inches="tight")
