#!/usr/bin/env python3
"""Small signed-axis schematic distinguishing M and S span types."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/"figures"; OUT.mkdir(exist_ok=True)
plt.rcParams.update({"font.family":"serif","font.serif":["STIXGeneral","DejaVu Serif"],"mathtext.fontset":"stix","font.size":8.5,"pdf.fonttype":42,"ps.fonttype":42,"svg.fonttype":"none"})
fig,axs=plt.subplots(1,2,figsize=(3.55,1.2),layout="constrained")
blue="#21618c"; orange="#d9772b"; gray="#37434a"
# M case: 0 < A < Bk.
ax=axs[0]; ax.set_title("(a) M: same side",loc="left",fontsize=8.5)
ax.plot([-0.1,2.9],[0,0],color=gray,lw=.8)
for x,label,col in [(0,"$0$",gray),(1.1,"$A$",blue),(2.35,"$Bk$",orange)]:
 ax.plot([x,x],[-.07,.07],color=col,lw=1.2); ax.text(x,.13,label,ha="center",va="bottom",color=col)
ax.add_patch(FancyArrowPatch((0,-.32),(2.35,-.32),arrowstyle="<->",mutation_scale=7,color=gray,lw=.8))
ax.text(1.18,-.55,r"$\max(A,Bk)$",ha="center",va="top")
ax.set_xlim(-.2,3); ax.set_ylim(-.68,.55); ax.axis("off")
# S case: -Bk < 0 < A.
ax=axs[1]; ax.set_title("(b) S: opposite sides",loc="left",fontsize=8.5)
ax.plot([-2.8,1.8],[0,0],color=gray,lw=.8)
for x,label,col in [(-2.25,"$-Bk$",orange),(0,"$0$",gray),(1.25,"$A$",blue)]:
 ax.plot([x,x],[-.07,.07],color=col,lw=1.2); ax.text(x,.13,label,ha="center",va="bottom",color=col)
ax.add_patch(FancyArrowPatch((-2.25,-.32),(1.25,-.32),arrowstyle="<->",mutation_scale=7,color=gray,lw=.8))
ax.text(-.5,-.55,r"$A+Bk$",ha="center",va="top")
ax.set_xlim(-2.9,1.9); ax.set_ylim(-.68,.55); ax.axis("off")
fig.savefig(OUT/"fig_spantypes.pdf",bbox_inches="tight"); fig.savefig(OUT/"fig_spantypes.svg",bbox_inches="tight"); fig.savefig(OUT/"fig_spantypes.png",dpi=360,bbox_inches="tight")
