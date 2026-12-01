"""Figure 4 — Thermodynamic ensemble diversity vs. MFE accuracy, per family.

x: ensemble diversity per nucleotide = expected base-pair distance of the
   Boltzmann ensemble (ViennaRNA mean_bp_distance) / sequence length.
y: per-record F1 of the MFE structure.
Points: individual records. Line + band: median and interquartile range of
F1 within equal-count bins of diversity (descriptive trend, no model fit).
ρ: Spearman correlation with 95 % organism-cluster bootstrap CI.

Note: the legacy script reported ρ(diversity, 1 − F1); here ρ is reported
for F1 itself, so the sign is reversed and the magnitude identical.
"""
from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import data
import style as S

METHOD = "MFE"


def fmt_rho(r) -> str:
    f = lambda v: f"{v:.2f}".replace("-", "−")
    return f"ρ = {f(r.spearman_rho_f1)} [{f(r.ci_lo)}, {f(r.ci_hi)}]"


def binned_quantiles(x: np.ndarray, y: np.ndarray, n_bins: int):
    edges = np.unique(np.quantile(x, np.linspace(0, 1, n_bins + 1)))
    idx = np.clip(np.digitize(x, edges[1:-1]), 0, len(edges) - 2)
    out = []
    for b in range(len(edges) - 1):
        sel = idx == b
        if sel.sum() >= 5:
            out.append((np.median(x[sel]), *np.percentile(y[sel], [25, 50, 75])))
    return np.array(out)


def main():
    S.apply()
    df = data.load_predictions()
    d = df[df.method == METHOD].dropna(subset=["f1", "diversity_per_nt"])
    rows = []
    for fam in S.FAMILIES:
        g = d[d.family == fam]
        rho, lo, hi = data.cluster_bootstrap_spearman(g.diversity_per_nt.values, g.f1.values, g.cluster)
        rows.append(dict(family=fam, method=METHOD, n_records=len(g), n_clusters=g.cluster.nunique(),
                         spearman_rho_f1=rho, ci_lo=lo, ci_hi=hi))
    st = pd.DataFrame(rows)
    data.write_stats(st, "fig4_uncertainty",
                     "Figure 4 values. Spearman rho between ensemble diversity per nt and MFE F1; "
                     "CI = 95% organism-cluster bootstrap (2000 resamples). Descriptive only.")

    fig, axes = plt.subplots(1, 4, figsize=(S.DOUBLE_COL, 2.1), sharey=True)
    fig.subplots_adjust(left=0.07, right=0.995, bottom=0.21, top=0.80, wspace=0.12)
    xmax = np.ceil(d.diversity_per_nt.max() * 20) / 20
    color = S.METHOD_COLORS[METHOD]
    for i, (ax, fam) in enumerate(zip(axes, S.FAMILIES)):
        g = d[d.family == fam]
        r = st[st.family == fam].iloc[0]
        ax.scatter(g.diversity_per_nt, g.f1, s=4 if len(g) > 100 else 9, color=color,
                   alpha=0.25 if len(g) > 100 else 0.6, linewidths=0, rasterized=True)
        n_bins = 8 if len(g) >= 200 else 4
        q = binned_quantiles(g.diversity_per_nt.values, g.f1.values, n_bins)
        ax.fill_between(q[:, 0], q[:, 1], q[:, 3], color=S.INK, alpha=0.12, lw=0)
        ax.plot(q[:, 0], q[:, 2], color=S.INK, lw=1.1, marker="o", ms=2.2)
        ax.set_xlim(0, xmax)
        ax.set_ylim(-0.03, 1.03)
        ax.set_xticks(np.arange(0, xmax + 1e-9, 0.1))
        ax.set_title(f"{S.FAMILY_LABELS[fam]} (n = {r.n_records:,})", pad=14)
        ax.text(0.5, 1.0, fmt_rho(r),
                transform=ax.transAxes, ha="center", va="bottom", color=S.MUTED)
        if i:
            ax.tick_params(axis="y", labelleft=False)
        S.panel_label(ax, "abcd"[i], dx_pt=-20 if i else -30, dy_pt=14)
    axes[0].set_ylabel("MFE per-record F1")
    fig.text(0.07, 0.03, "Ensemble diversity (expected base-pair distance per nt)",
             ha="left", va="center")
    handles = [plt.Line2D([], [], marker="o", ls="", color=color, alpha=0.5, ms=3, label="Record"),
               plt.Line2D([], [], color=S.INK, lw=1.1, marker="o", ms=2.2, label="Binned median"),
               plt.Rectangle((0, 0), 1, 1, fc=S.INK, alpha=0.12, label="IQR")]
    fig.legend(handles=handles, loc="center right", bbox_to_anchor=(0.995, 0.03), ncol=3)
    S.save(fig, "fig4_uncertainty")


if __name__ == "__main__":
    main()
