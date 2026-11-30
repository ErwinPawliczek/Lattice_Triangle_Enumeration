#!/usr/bin/env python3
"""Rebuild Figure 6 from the exact occurrence counts delivered with the paper."""
from pathlib import Path
import csv, math
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures"
OUT.mkdir(exist_ok=True)
rows = list(csv.DictReader((ROOT / "data/exact_counts.csv").open()))
groups = {}
for row in rows:
    p, q, n = int(row['p']), int(row['q']), int(row['n'])
    key = (p, q)
    groups.setdefault(key, {'C': float(row['C_reference_decimal']), 'values': {}})
    groups[key]['values'][n] = int(row['occurrences'])
assert len(rows) == 40 and all(len(g['values']) == 8 for g in groups.values())
table = {(int(r['p']),int(r['q'])):float(r['table_C'])
         for r in csv.DictReader((ROOT / "data/table_comparison.csv").open())}
assert all(pq in table and abs(g['C']-table[pq])<1e-6 for pq,g in groups.items()), \
       "reference coefficient does not agree with the independently integrated table check"
with (ROOT / "data/estimator_discrepancies.csv").open("w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["p", "q", "n", "2n", "est2", "C_reference", "signed_relative_discrepancy_percent"])
    for (p,q),g in groups.items():
        ns=sorted(g['values']); C=g['C']
        for n in ns[:-1]:
            est=((g['values'][2*n]/(2*n)**4-g['values'][n]/n**4)/math.log(2))
            writer.writerow([p,q,n,2*n,format(est,'.16g'),format(C,'.16g'),format(100*(est/C-1),'.12g')])
with (ROOT / "data/estimator_report.txt").open("w") as f:
    f.write("C references checked against independently integrated closed-form table values (tolerance 1e-6).\n")
    for (p,q),g in groups.items():
        n=1024; C=g['C']
        est=(g['values'][2048]/2048**4-g['values'][1024]/1024**4)/math.log(2)
        f.write(f"(p,q)=({p},{q}) signed_relative_discrepancy_percent={100*(est/C-1):.12g}\n")
labels = {(1,1): r'$45^\circ$', (0,1): r'$90^\circ$', (-1,1): r'$135^\circ$',
          (7,9): r'$(7,9)$', (-3,11): r'$(-3,11)$'}
colors = ['#2878B5', '#E07A24', '#168C82', '#7851A9', '#B54A55']
fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(7.6, 3.45), constrained_layout=True)
for ((pq,g), color) in zip(groups.items(), colors):
    ns = sorted(g['values']); C = g['C']
    normalized = [g['values'][n] / (n**4 * math.log(n)) for n in ns]
    ax0.plot(ns, normalized, marker='o', ms=3.5, lw=1.1, color=color, label=labels[pq])
    ax0.axhline(C, color=color, lw=.7, ls=':', alpha=.8)
    rel = [((g['values'][2*n]/(2*n)**4 - g['values'][n]/n**4)/math.log(2))/C - 1 for n in ns[:-1]]
    ax1.plot(ns[:-1], [100*x for x in rel], marker='o', ms=3.5, lw=1.1, color=color, label=labels[pq])
ax0.set_xscale('log', base=2); ax0.set_xlabel(r'grid size $n$'); ax0.set_ylabel(r'$O_{p,q}(n)/(n^4\ln n)$')
ax0.set_title('(a) Normalized occurrence counts')
ax0.set_ylim(0,1.36)
ax0.legend(frameon=True, framealpha=.94, ncol=3, fontsize=7, loc='upper left',
           borderpad=.35, handlelength=1.25, columnspacing=.7)
ax1.set_xscale('log', base=2); ax1.set_yscale('symlog', linthresh=.001)
ax1.axhline(0, color='#333333', lw=.8)
ax1.set_xlabel(r'base grid size $n$ (estimator uses $n,2n$)')
ax1.set_ylabel(r'Signed discrepancy (%)')
ax1.set_title('(b) Signed estimator discrepancy; symlog scale')
for ax in (ax0, ax1):
    ax.set_xticks([16,64,256,1024]); ax.set_xticklabels(['16','64','256','1024'])
    ax.grid(True, which='major', color='#d9dee5', lw=.55); ax.tick_params(labelsize=8)
fig.savefig(OUT/'fig08_convergence.pdf', bbox_inches='tight'); fig.savefig(OUT/'fig08_convergence.svg', bbox_inches='tight'); fig.savefig(OUT/'fig08_convergence.png', dpi=300, bbox_inches='tight')
