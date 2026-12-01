"""Regenerate every publication figure from results/archiveii/*.

Usage (from the repository root):
    python figures_src/make_all.py

Outputs: figures/<name>.{pdf,svg,png} and figures/stats/<name>.csv
(the exact plotted numbers, with n and CI definitions in the header).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import fig1_workflow
import fig2_accuracy
import fig3_paired
import fig4_uncertainty

if __name__ == "__main__":
    for mod in (fig1_workflow, fig2_accuracy, fig3_paired, fig4_uncertainty):
        mod.main()
