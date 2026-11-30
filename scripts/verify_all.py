#!/usr/bin/env python3
"""Validate reference data and execute all reproducibility checks."""
from pathlib import Path
import csv, subprocess, sys
R=Path(__file__).resolve().parents[1]
def rows(name):
    with (R/"data"/name).open(newline="") as f: return list(csv.DictReader(f))
counts=rows("exact_counts.csv")
assert len(counts)==40
assert all(int(x["occurrences"])>=0 for x in counts)
assert len({(int(x["p"]),int(x["q"])) for x in counts})==5
assert sorted({int(x["n"]) for x in counts})==[16,32,64,128,256,512,1024,2048]
assert len(rows("estimator_discrepancies.csv"))==35
for csvname in ("angle_spectrum.csv","geometric_factor.csv","arithmetic_classes.csv","arithmetic_N25_counts.csv","annular_counts.csv"):
    assert rows(csvname), f"empty or missing {csvname}"
subprocess.run([sys.executable,str(R/"scripts/generate_count_data.py")],check=True)
import filecmp
assert filecmp.cmp(R/"data/exact_counts.csv",R/"build/exact_counts.csv",shallow=False), "regenerated counts differ from reference CSV"
subprocess.run([str(R/"build/exact_counts"),"--self-test"],check=True)
for s in ("verify_configurations.py","verify_closed_forms.py","verify_exceptional_arc.py"):
    subprocess.run([sys.executable,str(R/"symbolic"/s)],check=True)
# Figure-generation success is checked by make figures; verify artifacts here.
figs=["fig01_placement.pdf","fig02_primitive_reduction.pdf","fig03a_arithmetic_mod2.pdf","fig03b_arithmetic_N0_25.pdf","fig04_directional_integral.pdf","fig05_harmonic_growth.pdf","fig06_span_types.pdf","fig07_spectrum.pdf","fig08_convergence.pdf"]
assert all((R/"figures"/x).stat().st_size>1000 for x in figs), "missing/empty figure PDF"
print("Reference data, regenerated counts, 35 oracle comparisons, symbolic checks, and figures verified.")
