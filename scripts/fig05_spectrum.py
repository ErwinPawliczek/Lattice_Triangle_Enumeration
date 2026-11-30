#!/usr/bin/env python3
"""Two-panel spectrum and direct numerical curve for the continuous G(theta)."""
from pathlib import Path
from math import gcd, atan2, degrees, sqrt, pi
from fractions import Fraction
import csv, math
import matplotlib.pyplot as plt
import numpy as np
from arithmetic import E_exact, primitive
from geometry import G_quadrature, G_adaptive_quad
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/"figures"; DATA=ROOT/"data"; OUT.mkdir(exist_ok=True); DATA.mkdir(exist_ok=True)
plt.rcParams.update({"font.family":"serif","font.serif":["STIXGeneral","DejaVu Serif"],"mathtext.fontset":"stix","font.size":8.5,"axes.labelsize":8.5,"pdf.fonttype":42,"ps.fonttype":42,"svg.fonttype":"none"})
# For direct comparison to the existing manuscript plot, use |p|,q <= 12.
pairs=[]
for p in range(-12,13):
 for q in range(1,13):
  if gcd(abs(p),q)==1: pairs.append((p,q))
assert pairs.count((0,1))==1 and all(primitive(p,q) for p,q in pairs)
rows=[]
for i,(p,q) in enumerate(pairs,1):
    N0=p*p+q*q; ef=E_exact(N0); theta=atan2(q,p); height=sqrt(N0)
    if (p,q)==(0,1): gval=G_quadrature(theta,512); gerr=abs(gval-G_quadrature(theta,256))
    else: gval=G_quadrature(theta,128); gerr=abs(gval-G_quadrature(theta,64))
    C=(6/pi**2)*float(ef)*gval/height
    low=3/(8*pi*height); upper=24*float(ef)/(pi*height)
    assert C >= low-2e-4 and C <= upper+2e-4, (p,q,C,low,upper)
    rows.append({"p":p,"q":q,"theta_deg":degrees(theta),"N0":N0,"height":height,
                 "E_num":ef.numerator,"E_den":ef.denominator,"G":gval,"C":C,
                 "method":"direct placement-integral tensor GL; order 128 (0,1: 512)","error_estimate":gerr})
with (DATA/"spectrum.csv").open("w",newline="") as f:
    fields=["p","q","theta_deg","N0","height","E_num","E_den","G","C","method","error_estimate"]
    w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(rows)
# Compare all manuscript table entries inside the chosen cutoff.
expected={
 (12,5):0.242159457690037,(2,1):0.853898044534952,(4,3):0.516082517171207,
 (1,1):1.010057268928804,(7,9):0.375527407368832,(3,4):0.481789054545126,
 (1,2):0.728391172273099,(5,12):0.199471060870129,(0,1):0.834629500707480,
 (-1,7):0.349858542218077,(-3,11):0.276246314395086,(-5,12):0.153071114048591,
 (-1,2):0.535428166795353,(-3,4):0.319322603442094,(-1,1):0.624157134003228,
 (-4,3):0.300449789681966,(-2,1):0.466841600278547}
by_pair={(r['p'],r['q']):r for r in rows}
table_errors=[]
for pair,ref in expected.items():
    p,q=pair; theta=atan2(q,p); N0=p*p+q*q; ef=E_exact(N0)
    g_hi=G_quadrature(theta,2048); g_lo=G_quadrature(theta,1024)
    c_hi=(6/pi**2)*float(ef)*g_hi/sqrt(N0)
    c_indicator=(6/pi**2)*float(ef)*abs(g_hi-g_lo)/sqrt(N0)
    table_errors.append((pair,ref,c_hi,abs(ref-c_hi),c_indicator))
assert len(table_errors)==len(expected)==17 and max(row[3] for row in table_errors)<1e-6
# Direct high-order checks required in brief.
checks=[]
for pair in [(0,1),(1,1),(-1,1),(7,9)]:
    p,q=pair; n0=p*p+q*q; e=E_exact(n0); theta=atan2(q,p)
    gg=G_quadrature(theta,1024)
    ga=G_adaptive_quad(theta)
    cc=(6/pi**2)*float(e)*gg/sqrt(n0)
    ca=(6/pi**2)*float(e)*ga/sqrt(n0)
    checks.append((pair,n0,e.numerator,e.denominator,gg,ga,cc,ca))
assert E_exact(25)==Fraction(7,3)
assert E_exact(50)==Fraction(28,9)
assert E_exact(130)==Fraction(260,63)
with (DATA/"spectrum_checks.csv").open("w",newline="") as f:
    w=csv.writer(f); w.writerow(["p","q","N0","E_num","E_den","G_tensor_order1024","G_adaptive_quad","C_tensor_order1024","C_adaptive_quad"])
    for (p,q),n0,en,ed,gg,ga,cc,ca in checks: w.writerow([p,q,n0,en,ed,gg,ga,cc,ca])
with (DATA/"table_comparison.csv").open("w",newline="") as f:
    w=csv.writer(f); w.writerow(["p","q","table_C","computed_C","absolute_difference","G_order_difference_indicator"])
    for (p,q),ref,val,err,gerr in table_errors: w.writerow([p,q,ref,val,err,gerr])
# A finite coordinate cutoff, not a Gaussian-height cutoff.
curve_deg=np.unique(np.r_[np.linspace(0,180,181),np.linspace(44.5,53.7,186)])
curve=[]
for deg in curve_deg:
    if deg == 0: val=2.0
    elif deg == 180: val=1.0
    else: val=G_quadrature(math.radians(float(deg)),128)
    curve.append(val)
curve=np.asarray(curve)
theta_special=math.degrees(math.atan(4/3))
fig,(ax,bx)=plt.subplots(2,1,figsize=(6.5,4.8),sharex=True,gridspec_kw={"height_ratios":[1.25,1]},layout="constrained")
xs=np.array([r['theta_deg'] for r in rows]); ys=np.array([r['C'] for r in rows])
ax.axhline(0,color="#27343a",lw=.7,zorder=1)
ax.vlines(xs,0,ys,color="#21618c",lw=.48,zorder=2)
ax.scatter(xs,ys,s=8,marker="o",facecolor="#d9772b",edgecolor="#733c18",linewidth=.25,zorder=3)
ax.set_ylabel(r"$C_{p,q}$")
ax.set_title(r"(a) Discrete coefficient samples, $|p|\leq12$, $1\leq q\leq12$, $\gcd(p,q)=1$",loc="left",fontsize=9)
for pair,label,offset in [((1,1),"45°",(4,-12)),((0,1),"90°",(4,3)),((-1,1),"135°",(4,3))]:
    r=by_pair[pair]; ax.annotate(label,(r['theta_deg'],r['C']),xytext=offset,textcoords="offset points",fontsize=7)
bx.axvspan(45,theta_special,color="#d9772b",alpha=.11,lw=0,zorder=0)
bx.plot(curve_deg,curve,color="#168c82",lw=1.0,zorder=2)
bx.scatter([0,180],[2,1],s=16,facecolor="white",edgecolor="#202a30",zorder=3)
for x in [45,theta_special,90,135]: bx.axvline(x,color="#59636a",lw=.6,ls=(0,(3,2)),zorder=1)
bx.annotate(r"$G(0^+)=2$",(0,2),xytext=(6,-13),textcoords="offset points",fontsize=7)
bx.annotate(r"$G(\pi^-)=1$",(180,1),xytext=(-50,6),textcoords="offset points",fontsize=7)
bx.set_ylabel(r"$G(\theta)$")
bx.set_title(r"(b) Direct quadrature of the continuous geometric factor; shaded interval marks configuration-regime boundaries",loc="left",fontsize=9)
bx.set_xlabel(r"$\theta$ (degrees)")
for a in (ax,bx):
    a.set_xlim(0,180); a.set_xticks([0,45,theta_special,90,135,180]); a.grid(axis="y",color="#d7dce0",lw=.45); a.tick_params(labelsize=7)
bx.set_xticklabels(["0","45",f"{theta_special:.2f}","90","135","180"])
fig.savefig(OUT/"fig05_spectrum.pdf",bbox_inches="tight"); fig.savefig(OUT/"fig05_spectrum.svg",bbox_inches="tight"); fig.savefig(OUT/"fig05_spectrum.png",dpi=360,bbox_inches="tight")
with (ROOT/"verification_log.txt").open("a") as f:
    f.write("\nFigure 5 spectrum checks\n")
    f.write(f"pair cutoff: |p|<=12, 1<=q<=12; primitive pairs plotted: {len(rows)}\n")
    f.write(f"max absolute difference from 17 manuscript table coefficients at per-pair order 1024/2048: {max(r[3] for r in table_errors):.8g}\n")
    f.write(f"max 1024/2048 order-difference indicator for table coefficients: {max(r[4] for r in table_errors):.8g}\n")
    for pair,n0,en,ed,gg,ga,cc,ca in checks: f.write(f"pair={pair} N0={n0} E={en}/{ed} G(GL1024)={gg:.16g} G(adaptive)={ga:.16g} C(GL1024)={cc:.16g} C(adaptive)={ca:.16g}\n")
    f.write(f"exact E checks: E(25)=7/3, E(50)=28/9, E(130)=260/63\n")
