# Publication figures

Reproducible scripts for the ArchiveII benchmark figures. They read only `results/archiveii/*` (produced by `scripts/run_archiveii.py`) and write to `figures/`.

```bash
python -m pip install -r figures_src/requirements.txt
python figures_src/make_all.py
```

| Script | Output | Type |
|---|---|---|
| `fig1_workflow.py` | `figures/fig1_workflow.{pdf,svg,png}` | Conceptual schematic (counts read from the manifest and exclusions) |
| `fig2_accuracy.py` | `figures/fig2_accuracy.*` | F1 distributions, pooled precision and recall |
| `fig3_paired.py` | `figures/fig3_paired.*` | Paired ΔF1 vs. MFE; share of records better, tied or worse |
| `fig4_uncertainty.py` | `figures/fig4_uncertainty.*` | Ensemble diversity vs. MFE F1 |

- `style.py`: the shared theme. It sets Arial at 8 pt or larger, the Okabe-Ito palette with a fixed marker for each estimator, and 85/180 mm widths. It also handles PDF/SVG (editable text) and 600-dpi PNG export, and runs an automated layout check that flags overlapping text and exports wider than the target width.
- `data.py`: loads the results and computes organism-cluster bootstrap confidence intervals. The organism key is parsed from the record ID.
- `figures/stats/*.csv`: the exact plotted values, with n and CI definitions in the file header.
- `figures/captions.tex`: an `\includegraphics` snippet and caption for each figure.

The legacy `scripts/plot_archiveii.py` and `figures/archiveii/` are superseded. They are kept untouched for provenance.
