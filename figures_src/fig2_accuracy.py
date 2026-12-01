"""Figure 2 — Per-record F1 distributions and pooled precision / recall.

a  Distribution of per-record F1 for each estimator within each RNA family
   (violin, kernel density truncated to the observed range), with the
   median (white bar) and the mean ± 95 % organism-cluster bootstrap CI.
b  Micro (pair-pooled) precision, c  micro recall, each with 95 % cluster CI.

n = records per family (identical for the three estimators: paired design).
"""
from __future__ import annotations

import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

import data
import style as S


def compute(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (fam, m), g in df.groupby(["family", "method"]):
        f1 = data.cluster_bootstrap_mean(g.f1.values, g.cluster)
        prec = data.cluster_bootstrap_ratio(g.tp.values.astype(float), (g.tp + g.fp).values.astype(float), g.cluster)
        rec = data.cluster_bootstrap_ratio(g.tp.values.astype(float), (g.tp + g.fn).values.astype(float), g.cluster)
        rows.append(dict(family=fam, method=m, n_records=len(g), n_clusters=g.cluster.nunique(),
                         median_f1=g.f1.median(),
                         mean_f1=f1[0], mean_f1_lo=f1[1], mean_f1_hi=f1[2],
                         micro_precision=prec[0], micro_precision_lo=prec[1], micro_precision_hi=prec[2],
                         micro_recall=rec[0], micro_recall_lo=rec[1], micro_recall_hi=rec[2]))
    return pd.DataFrame(rows)


MEDIAN_FX = [pe.Stroke(linewidth=2.4, foreground=S.INK), pe.Normal()]


def dodge(i_method: int, width: float = 0.8) -> float:
    return (i_method - 1) * width / 3


def main():
    S.apply()
    df = data.load_predictions()
    st = compute(df)
    data.write_stats(st, "fig2_accuracy",
                     "Figure 2 values. CI = 95% percentile organism-cluster bootstrap "
                     f"({data.N_BOOT} resamples, seed {data.SEED}).")

    fig = plt.figure(figsize=(S.DOUBLE_COL, 4.3))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.35, 1], hspace=0.55, wspace=0.32)
    ax = fig.add_subplot(gs[0, :])
    axp, axr = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])

    # ---- a: violins -------------------------------------------------------
    sns.violinplot(data=df, x="family", y="f1", hue="method", order=S.FAMILIES,
                   hue_order=S.METHODS, palette=S.METHOD_COLORS, cut=0, inner=None,
                   density_norm="width", width=0.8, linewidth=0.5, saturation=1,
                   ax=ax, legend=False)
    for coll in ax.collections:
        coll.set_alpha(0.35)
        coll.set_edgecolor(coll.get_facecolor()[0][:3])
    for i_f, fam in enumerate(S.FAMILIES):
        for i_m, m in enumerate(S.METHODS):
            r = st[(st.family == fam) & (st.method == m)].iloc[0]
            x = i_f + dodge(i_m)
            ax.plot([x - 0.07, x + 0.07], [r.median_f1] * 2, color="white", lw=1.4, zorder=3,
                    solid_capstyle="butt", path_effects=MEDIAN_FX)
            ax.errorbar(x, r.mean_f1, yerr=[[r.mean_f1 - r.mean_f1_lo], [r.mean_f1_hi - r.mean_f1]],
                        fmt=S.METHOD_MARKERS[m], ms=3.6, mfc=S.METHOD_COLORS[m], mec=S.INK, mew=0.5,
                        ecolor=S.INK, elinewidth=0.8, capsize=0, zorder=4)
    n_by_fam = st.groupby("family").n_records.first()
    ax.set_xticks(range(len(S.FAMILIES)))
    ax.set_xticklabels([f"{S.FAMILY_LABELS[f]}\n(n = {n_by_fam[f]:,})" for f in S.FAMILIES])
    ax.set_xlabel("")
    ax.set_ylabel("Per-record F1")
    ax.set_ylim(0, 1.03)
    ax.set_yticks(np.linspace(0, 1, 6))
    ax.set_xlim(-0.55, len(S.FAMILIES) - 0.45)
    ax.tick_params(axis="x", length=0)
    handles = [plt.Line2D([], [], marker=S.METHOD_MARKERS[m], ls="", mfc=S.METHOD_COLORS[m], mec=S.INK,
                          mew=0.5, ms=4.5, label=S.METHOD_LABELS[m]) for m in S.METHODS]
    handles.append(plt.Line2D([], [], color="white", lw=1.4, solid_capstyle="butt",
                              path_effects=MEDIAN_FX, label="Median"))
    handles.append(plt.Line2D([], [], color=S.INK, lw=0.8, marker="o", ms=2.5, mfc="white", mec=S.INK,
                              label="Mean ± 95% CI"))
    ax.legend(handles=handles, ncol=5, loc="lower center", bbox_to_anchor=(0.5, 1.01))
    S.panel_label(ax, "a")

    # ---- b, c: pooled precision / recall dot plots --------------------------
    for a, key, label, letter in [(axp, "micro_precision", "Precision (pooled base pairs)", "b"),
                                  (axr, "micro_recall", "Recall (pooled base pairs)", "c")]:
        for i_f, fam in enumerate(S.FAMILIES):
            for i_m, m in enumerate(S.METHODS):
                r = st[(st.family == fam) & (st.method == m)].iloc[0]
                y = i_f + dodge(i_m, 0.66)
                a.errorbar(r[key], y, xerr=[[r[key] - r[key + "_lo"]], [r[key + "_hi"] - r[key]]],
                           fmt=S.METHOD_MARKERS[m], ms=3.6, mfc=S.METHOD_COLORS[m], mec=S.INK, mew=0.5,
                           ecolor=S.METHOD_COLORS[m], elinewidth=1.0, capsize=0)
        a.set_yticks(range(len(S.FAMILIES)))
        a.set_yticklabels([S.FAMILY_LABELS[f] for f in S.FAMILIES])
        a.invert_yaxis()
        a.set_ylim(len(S.FAMILIES) - 0.5, -0.5)
        a.set_xlabel(label)
        a.tick_params(axis="y", length=0)
        for i in range(1, len(S.FAMILIES)):
            a.axhline(i - 0.5, color="#E5E5E5", lw=0.5, zorder=0)
        S.panel_label(a, letter, dx_pt=-62)
    # Shared x-range so b and c are directly comparable.
    lo = min(st.micro_precision_lo.min(), st.micro_recall_lo.min())
    hi = max(st.micro_precision_hi.max(), st.micro_recall_hi.max())
    pad = 0.03
    for a in (axp, axr):
        a.set_xlim(np.floor((lo - pad) * 20) / 20, np.ceil((hi + pad) * 20) / 20)

    S.save(fig, "fig2_accuracy")


if __name__ == "__main__":
    main()
