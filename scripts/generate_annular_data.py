#!/usr/bin/env python3
"""Regenerate the exact annular inputs with the accompanying C program."""
from pathlib import Path
import csv, subprocess
R=Path(__file__).resolve().parents[1]
exe=R/"build/annuli"
subprocess.run(["cc","-O3","-std=c11",str(R/"scripts/annuli/annuli.c"),"-o",str(exe)],check=True)
all_rows=[]
for p,q,n in ((0,1,4000),(0,1,8000),(1,1,4000),(1,1,8000)):
    result=subprocess.run([str(exe),str(p),str(q),str(n)],check=True,text=True,capture_output=True).stdout
    ref=R/f"scripts/annuli/inputs/annuli_{p}_{q}_{n}.txt"
    if result != ref.read_text():
        raise SystemExit(f"regenerated annular data differ from reference: {ref.name}")
    for line in result.splitlines():
        fields=line.split()
        if fields[0]=="total": continue
        k,inside,full,weight=map(int,fields)
        all_rows.append((p,q,n,k,inside,"" if full<0 else full,weight))
with (R/"data/annular_counts.csv").open("w",newline="") as f:
    w=csv.writer(f); w.writerow(["p","q","n","annulus_k","primitive_in_box","primitive_full_annulus","weighted_occurrence_sum"]); w.writerows(all_rows)
print(f"Regenerated and matched {len(all_rows)} exact annular rows from four runs of annuli.c.")
