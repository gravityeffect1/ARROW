"""Figure 3 — Paired estimator differences on identical records.

ΔF1 = F1(estimator) − F1(MFE) for the same sequence/reference pair.
a  Mean ΔF1 per family with 95 % organism-cluster bootstrap CI.
b  Share of records where the estimator is better, tied (|ΔF1| < 1e-9),
   or worse than MFE. Ties dominate, which a histogram of Δ hides.
"""
from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import data
import style as S

CONTRASTS = ["Centroid", "MEA"]


def compute(d: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (fam, m), g in d.groupby(["family", "method"]):
        est, lo, hi = data.cluster_bootstrap_mean(g.delta.values, g.cluster)
        rows.append(dict(family=fam, contrast=f"{m} − MFE", method=m, n_records=len(g),
                         n_clusters=g.cluster.nunique(), mean_delta=est, ci_lo=lo, ci_hi=hi,
                         median_delta=g.delta.median(),
                         better=(g.delta > data.TIE_TOL).mean(),
                         tied=(g.delta.abs() <= data.TIE_TOL).mean(),
                         worse=(g.delta < -data.TIE_TOL).mean()))
    return pd.DataFrame(rows)


def main():
    S.apply()
    d = data.paired_deltas(data.load_predictions())
    st = compute(d)
    data.write_stats(st, "fig3_paired",
                     "Figure 3 values. delta = F1(method) - F1(MFE), same record. "
                     f"CI = 95% organism-cluster bootstrap ({data.N_BOOT} resamples, seed {data.SEED}). "
                     f"Tie: |delta| <= {data.TIE_TOL}.")

    fig, (ax, axb) = plt.subplots(1, 2, figsize=(S.DOUBLE_COL, 2.6), sharey=True,
                                  gridspec_kw=dict(width_ratios=[1, 1.15]))
    fig.subplots_adjust(left=0.175, right=0.985, bottom=0.17, top=0.86, wspace=0.12)
    off = {"Centroid": -0.18, "MEA": 0.18}
    n = st.groupby("family").n_records.first()

    # ---- a: forest plot -----------------------------------------------------
    for i_f, fam in enumerate(S.FAMILIES):
        for m in CONTRASTS:
            r = st[(st.family == fam) & (st.method == m)].iloc[0]
            ax.errorbar(r.mean_delta, i_f + off[m], xerr=[[r.mean_delta - r.ci_lo], [r.ci_hi - r.mean_delta]],
                        fmt=S.METHOD_MARKERS[m], ms=4, mfc=S.METHOD_COLORS[m], mec=S.INK, mew=0.5,
                        ecolor=S.METHOD_COLORS[m], elinewidth=1.1, capsize=0)
    ax.axvline(0, **S.REF_LINE)
    ax.set_yticks(range(len(S.FAMILIES)))
    ax.set_yticklabels([f"{S.FAMILY_LABELS[f]}\n(n = {n[f]:,})" for f in S.FAMILIES])
    ax.set_ylim(len(S.FAMILIES) - 0.5, -0.5)
    ax.tick_params(axis="y", length=0)
    for a in (ax, axb):
        for i in range(1, len(S.FAMILIES)):
            a.axhline(i - 0.5, color="#E5E5E5", lw=0.5, zorder=0)
    ax.set_xlabel("Mean paired ΔF1 vs. MFE (95% CI)")
    span = st.ci_hi.max() - min(st.ci_lo.min(), 0)
    ax.set_xlim(min(st.ci_lo.min(), 0) - 0.08 * span, st.ci_hi.max() + 0.08 * span)
    handles = [plt.Line2D([], [], marker=S.METHOD_MARKERS[m], ls="-", color=S.METHOD_COLORS[m],
                          mfc=S.METHOD_COLORS[m], mec=S.INK, mew=0.5, ms=4, lw=1.1, label=f"{m} − MFE")
               for m in CONTRASTS]
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2)
    S.panel_label(ax, "a", dx_pt=-88)

    # ---- b: better / tied / worse (rows aligned with a) ----------------------
    for i_f, fam in enumerate(S.FAMILIES):
        for m in CONTRASTS:
            r = st[(st.family == fam) & (st.method == m)].iloc[0]
            y, left = i_f + off[m], 0.0
            for k in ("better", "tied", "worse"):
                axb.barh(y, r[k], left=left, height=0.32, color=S.OUTCOME_COLORS[k],
                         edgecolor=S.INK, linewidth=0.4)
                if r[k] >= 0.09:
                    axb.text(left + r[k] / 2, y, f"{100 * r[k]:.0f}", ha="center", va="center",
                             color="white" if k == "better" else S.INK)
                left += r[k]
            # method key glyph to the left of each bar
            axb.plot(-0.035, y, marker=S.METHOD_MARKERS[m], ms=4, mfc=S.METHOD_COLORS[m],
                     mec=S.INK, mew=0.5, clip_on=False, ls="")
    axb.set_xlim(0, 1)
    axb.set_xticks(np.linspace(0, 1, 5))
    axb.set_xticklabels([f"{int(v * 100)}" for v in np.linspace(0, 1, 5)])
    axb.set_xlabel("Records (%), outcome vs. MFE")
    axb.spines["left"].set_visible(False)
    axb.tick_params(axis="y", length=0, labelleft=False)
    handles = [plt.Rectangle((0, 0), 1, 1, fc=S.OUTCOME_COLORS[k], ec=S.INK, lw=0.4,
                             label=k.capitalize())
               for k in ("better", "tied", "worse")]
    axb.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=3)
    S.panel_label(axb, "b", dx_pt=-22)

    S.save(fig, "fig3_paired")


if __name__ == "__main__":
    main()
