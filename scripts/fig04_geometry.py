#!/usr/bin/env python3
"""Figure 4: continuous geometric factor G(theta) from the placement integral."""
from pathlib import Path
import csv, math
import numpy as np
import matplotlib.pyplot as plt
from geometry import G_quadrature, G_adaptive_quad
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/"figures"; DATA=ROOT/"data"; OUT.mkdir(exist_ok=True); DATA.mkdir(exist_ok=True)
plt.rcParams.update({"font.family":"serif","font.serif":["STIXGeneral","DejaVu Serif"],"mathtext.fontset":"stix","font.size":8.5,"axes.labelsize":8.5,"pdf.fonttype":42,"ps.fonttype":42,"svg.fonttype":"none"})
# Uniform overall coverage, with dense samples in the exceptional arc.
theta_deg=np.unique(np.concatenate([np.linspace(0,180,181),np.linspace(44.5,53.7,186)]))
rows=[]
for deg in theta_deg:
    th=math.radians(float(deg))
    if deg==0:
        val,err,method=2.0,0.0,"exact endpoint limit (Proposition endpoint limits)"
    elif deg==180:
        val,err,method=1.0,0.0,"exact endpoint limit (Proposition endpoint limits)"
    else:
        lo=G_quadrature(th,64); val=G_quadrature(th,128); err=abs(val-lo)
        method="quarter-turn polar tensor Gauss-Legendre, orders 64/128; difference indicator"
    rows.append((float(deg),float(val),method,float(err)))
with (DATA/"geometry.csv").open("w",newline="") as f:
    w=csv.writer(f); w.writerow(["theta_deg","G","method","error_estimate"]); w.writerows(rows)
# Exact named checks. Endpoint values are theorems; interior checks use direct quadrature.
checks=[
 (0.0,2.0,"exact endpoint"),
 (45.0,math.sqrt(2)*(3*math.log(2)-5/6),"named evaluation"),
 (90.0,10/9+math.pi/12,"named evaluation"),
 (135.0,math.sqrt(2)*(5*math.pi/24+math.log(2)/6),"named evaluation"),
 (180.0,1.0,"exact endpoint"),
]
check_rows=[]
for deg,exact,label in checks:
    if deg in (0.0,180.0):
        order=256; tensor=G_quadrature(math.radians(deg),order)
        check_rows.append((deg,"G",label,exact,order,tensor,"",abs(tensor-exact),"","exact endpoint value used in plot"))
    else:
        order=2048; theta=math.radians(deg)
        tensor=G_quadrature(theta,order); adaptive=G_adaptive_quad(theta)
        check_rows.append((deg,"G",label,exact,order,tensor,adaptive,abs(tensor-exact),abs(adaptive-exact),"tensor GL and independent adaptive QUADPACK"))
# (7,9), exceptional interval; compare both integrations with the manuscript coefficient.
from arithmetic import E_exact
p,q=7,9; th=math.atan2(q,p); N0=p*p+q*q; E=float(E_exact(N0)); order=2048
G79=G_quadrature(th,order); C79=(6/math.pi**2)*E*G79/math.sqrt(N0)
C79_tab=0.375527407368832
G79_adaptive=G_adaptive_quad(th); C79_adaptive=(6/math.pi**2)*E*G79_adaptive/math.sqrt(N0)
check_rows.append((math.degrees(th),"C_{7,9}","table comparison",C79_tab,order,C79,C79_adaptive,abs(C79-C79_tab),abs(C79_adaptive-C79_tab),"tensor GL and independent adaptive QUADPACK; table value rounded"))
with (DATA/"geometry_checks.csv").open("w",newline="") as f:
    w=csv.writer(f); w.writerow(["theta_deg","quantity","check","reference","tensor_GL_order","tensor_GL_value","adaptive_quad_value","tensor_abs_error","adaptive_abs_error","method"]); w.writerows(check_rows)
# Plot continuous function; dashed markers indicate integration-cell regime boundaries.
fig,ax=plt.subplots(figsize=(4.82,2.75),layout="constrained")
deg=np.array([r[0] for r in rows]); gv=np.array([r[1] for r in rows])
ax.axvspan(45,math.degrees(math.atan(4/3)),color="#d9772b",alpha=.10,lw=0,zorder=0)
ax.plot(deg,gv,color="#21618c",lw=1.15,zorder=2)
ax.scatter([0,180],[2,1],s=18,marker="o",facecolor="white",edgecolor="#202a30",zorder=4)
for x in [45,math.degrees(math.atan(4/3)),90,135]: ax.axvline(x,color="#59636a",lw=.65,ls=(0,(3,2)),zorder=1)
ax.annotate(r"$G(0^+)=2$",(0,2),xytext=(7,-13),textcoords="offset points",fontsize=7.5)
ax.annotate(r"$G(\pi^-)=1$",(180,1),xytext=(-54,7),textcoords="offset points",fontsize=7.5)
ax.set_xlim(0,180); ax.set_ylim(.90,2.08); ax.set_xticks([0,45,90,135,180]); ax.set_xlabel(r"$\theta$ (degrees)"); ax.set_ylabel(r"$G(\theta)$")
ax.grid(axis="y",color="#d7dce0",lw=.45); ax.tick_params(labelsize=8)
fig.savefig(OUT/"fig04_geometry.pdf",bbox_inches="tight"); fig.savefig(OUT/"fig04_geometry.svg",bbox_inches="tight"); fig.savefig(OUT/"fig04_geometry.png",dpi=360,bbox_inches="tight")
with (ROOT/"verification_log.txt").open("w") as f:
    f.write("Figure 4 direct placement-integral checks\n")
    for r in check_rows: f.write(f"theta_deg={r[0]:.12g} | quantity={r[1]} | check={r[2]} | reference={r[3]:.16g} | tensor_GL{r[4]}={r[5]:.16g} | adaptive={r[6]} | tensor_abs_error={r[7]:.6g} | adaptive_abs_error={r[8]} | {r[9]}\n")
