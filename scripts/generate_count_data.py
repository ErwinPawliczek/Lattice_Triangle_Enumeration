#!/usr/bin/env python3
"""Compile and run the exact master-identity enumerator."""
from pathlib import Path
import subprocess
R=Path(__file__).resolve().parents[1]
exe=R/"build/exact_counts"
exe.parent.mkdir(exist_ok=True)
subprocess.run(["g++","-std=c++17","-O3","-Wall","-Wextra",str(R/"src/exact_counts.cpp"),"-o",str(exe)],check=True)
with (R/"build/counts.stderr").open("w") as err, (R/"build/exact_counts.csv").open("w") as out:
    subprocess.run([str(exe)],stdout=out,stderr=err,check=True)
print(f"Wrote {R/'build/exact_counts.csv'}")
