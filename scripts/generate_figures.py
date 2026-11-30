#!/usr/bin/env python3
"""Regenerate the eight paper figures and associated numerical tables."""
from pathlib import Path
import os, shutil, subprocess, sys
R=Path(__file__).resolve().parents[1]
PY=sys.executable
MPL=R/"build/matplotlib-cache"
MPL.mkdir(parents=True,exist_ok=True)
ENV={**os.environ,"MPLCONFIGDIR":str(MPL)}
def run(path,cwd=None): subprocess.run([PY,str(path)],cwd=cwd or R,check=True,env=ENV)
# Figures 1, 2, and parity arithmetic classes; Figure 7 spectrum/table data.
for name in ("fig01_placement.py","fig02_primitive.py","fig03_arithmetic.py","fig04_geometry.py","fig05_spectrum.py","fig_spantypes.py"):
    run(R/"scripts"/name)
# Canonical project figure numbering: Figs. 1-3, directional integral, annular
# mechanism, span types, spectrum, and exact-count convergence.
shutil.copy2(R/"figures/fig03_arithmetic.pdf",R/"figures/fig03a_arithmetic_mod2.pdf")
shutil.copy2(R/"figures/fig02_primitive.pdf",R/"figures/fig02_primitive_reduction.pdf")
run(R/"scripts/arithmetic_N25/fig9_classes_25.py",R/"scripts/arithmetic_N25")
shutil.copy2(R/"scripts/arithmetic_N25/out/fig9_classes_25.pdf",R/"figures/fig03b_arithmetic_N0_25.pdf")
run(R/"scripts/directional/fig4_multiplier_domain.py",R/"scripts/directional")
shutil.copy2(R/"scripts/directional/out/fig4_multiplier_domain.pdf",R/"figures/fig04_directional_integral.pdf")
run(R/"scripts/annuli/fig8_log_annuli.py",R/"scripts/annuli")
shutil.copy2(R/"scripts/annuli/out/fig8_log_annuli.pdf",R/"figures/fig05_harmonic_growth.pdf")
# Script-generated figures already have stable names.
shutil.copy2(R/"figures/fig_spantypes.pdf",R/"figures/fig06_span_types.pdf")
shutil.copy2(R/"figures/fig05_spectrum.pdf",R/"figures/fig07_spectrum.pdf")
shutil.copy2(R/"data/spectrum.csv",R/"data/angle_spectrum.csv")
shutil.copy2(R/"data/geometry.csv",R/"data/geometric_factor.csv")
shutil.copy2(R/"data/geometry_checks.csv",R/"data/geometric_factor_checks.csv")
shutil.copy2(R/"data/arithmetic_square_counts.csv",R/"data/arithmetic_classes.csv")
shutil.copy2(R/"figures/fig05_spectrum.png",R/"figures/fig07_spectrum_preview.png")
run(R/"scripts/plot_convergence.py")
# Drop source-numbered/intermediate artifacts to keep the deliverable directory clear.
for name in ("fig02_primitive.pdf","fig02_primitive.svg","fig02_primitive.png",
             "fig03_arithmetic.pdf","fig03_arithmetic.svg","fig03_arithmetic.png",
             "fig04_geometry.pdf","fig04_geometry.svg","fig04_geometry.png",
             "fig05_spectrum.pdf","fig05_spectrum.svg","fig05_spectrum.png",
             "fig_spantypes.pdf","fig_spantypes.svg","fig_spantypes.png",
             "fig01_placement.svg","fig01_placement.png",
             "fig08_convergence.svg","fig08_convergence.png"):
    (R/"figures"/name).unlink(missing_ok=True)
for name in ("geometry.csv","geometry_checks.csv","spectrum.csv","arithmetic_square_counts.csv"):
    (R/"data"/name).unlink(missing_ok=True)
(R/"verification_log.txt").unlink(missing_ok=True)
expected=["fig01_placement.pdf","fig02_primitive_reduction.pdf","fig03a_arithmetic_mod2.pdf","fig03b_arithmetic_N0_25.pdf","fig04_directional_integral.pdf","fig05_harmonic_growth.pdf","fig06_span_types.pdf","fig07_spectrum.pdf","fig08_convergence.pdf"]
missing=[x for x in expected if not (R/"figures"/x).is_file()]
if missing: raise SystemExit(f"missing figures: {missing}")
print(f"Generated {len(expected)} publication figure assets (Figure 3 has two panels/files).")
