"""Figure 1 — Benchmark workflow schematic (conceptual diagram, not a data plot).

A flat, BioRender-style flow diagram drawn with matplotlib patches so it
exports as true vector art with editable text. All counts shown (input
records, exclusions by reason, included records per family, ViennaRNA
version, MEA gamma, length cap) are read from results/archiveii/manifest.json,
exclusions.csv and predictions.csv — nothing is typed in by hand.
"""
from __future__ import annotations

import textwrap

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, FancyBboxPatch, Polygon, Rectangle

import data
import style as S

W, H = S.DOUBLE_COL - 0.06, 3.45
MARGIN, GAP_X, GAP_Y = 0.04, 0.30, 0.36
CARD_W = (W - 2 * MARGIN - 2 * GAP_X) / 3
CARD_H = (H - 2 * MARGIN - GAP_Y) / 2
HEADER_H = 0.25
LINE = S.FONT_SIZE * 1.3 / 72  # line height in inches
ICON_COL = 0.58                 # width reserved for the icon column
PAD = 0.09                      # inner right padding
CARDS: list[tuple[float, float]] = []  # lower-left corners, for the containment check
_RENDERER = None

# Stage colours: pale fills with a stronger accent for headers / icons.
STAGES = {
    "data":     dict(fill="#EAF2FA", accent="#0072B2"),
    "curation": dict(fill="#FDF4E3", accent="#C77C00"),
    "model":    dict(fill="#E7F5EF", accent="#00855F"),
    "analysis": dict(fill="#F4ECF3", accent="#A6527F"),
}

REASON_LABELS = {
    "outside_selected_families": "Other RNA families",
    "unsupported_reference_notation": "Pseudoknot notation",
    "exact_duplicate": "Exact duplicate",
    "length": "Length > {max_length} nt",
    "noncanonical_sequence": "Non-ACGU sequence",
    "length_mismatch": "Sequence/structure mismatch",
    "malformed_reference": "Malformed dot-bracket",
}


# --------------------------------------------------------------------------- #
# Drawing helpers (all coordinates in inches)
# --------------------------------------------------------------------------- #
def card(ax, x, y, number, title, stage):
    c = STAGES[stage]
    CARDS.append((x, y))
    ax.add_patch(FancyBboxPatch((x, y), CARD_W, CARD_H, boxstyle="round,pad=0,rounding_size=0.08",
                                fc=c["fill"], ec=c["accent"], lw=0.8))
    ax.add_patch(FancyBboxPatch((x, y + CARD_H - HEADER_H), CARD_W, HEADER_H,
                                boxstyle="round,pad=0,rounding_size=0.08", fc=c["accent"], ec="none"))
    # square-off the header's lower corners
    ax.add_patch(Rectangle((x, y + CARD_H - HEADER_H), CARD_W, HEADER_H / 2, fc=c["accent"], ec="none"))
    cy = y + CARD_H - HEADER_H / 2
    ax.add_patch(Circle((x + 0.15, cy), 0.085, fc="white", ec="none"))
    ax.text(x + 0.15, cy, str(number), ha="center", va="center", fontweight="bold", color=c["accent"])
    ax.text(x + 0.30, cy, title, ha="left", va="center", fontweight="bold", color="white")
    return c


def text_width(ax, txt, **kw) -> float:
    """Rendered width of a string in inches (uses the real font metrics)."""
    t = ax.text(0, 0, txt, **kw)
    w = t.get_window_extent(_RENDERER).width / ax.figure.dpi
    t.remove()
    return w


def wrap_measured(ax, txt, max_w, **kw) -> list[str]:
    out, cur = [], ""
    for word in txt.split(" "):
        trial = f"{cur} {word}".strip()
        if cur and text_width(ax, trial, **kw) > max_w:
            out.append(cur)
            cur = word
        else:
            cur = trial
    return out + [cur]


def lines(ax, x, y_top, rows, max_w, color=S.INK, **kw):
    """Draw text rows wrapped to max_w inches; '**' prefix = bold. Returns next y."""
    y = y_top
    for row in rows:
        style = dict(fontweight="bold" if row.startswith("**") else "normal", **kw)
        for ln in wrap_measured(ax, row.strip("*"), max_w, **style):
            ax.text(x, y, ln, ha="left", va="top", color=color, **style)
            y -= LINE
    return y


def check_containment(fig, ax) -> list[str]:
    """Every text in the schematic must lie inside the card it belongs to."""
    fig.canvas.draw()
    inv = ax.transData.inverted()
    bad = []
    for t in ax.texts:
        bb = t.get_window_extent(_RENDERER)
        (x0, y0), (x1, y1) = inv.transform([[bb.x0, bb.y0], [bb.x1, bb.y1]])
        cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
        home = [(x, y) for x, y in CARDS if x <= cx <= x + CARD_W and y <= cy <= y + CARD_H]
        if home:
            x, y = home[0]
            if x0 < x + 0.02 or x1 > x + CARD_W - 0.02 or y0 < y + 0.02 or y1 > y + CARD_H:
                bad.append(f"text spills out of card: {t.get_text()!r}")
    return bad


def arrow(ax, p0, p1, connection="arc3", color=S.MUTED):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>,head_length=4,head_width=2.4",
                                 connectionstyle=connection, color=color, lw=1.0,
                                 shrinkA=0, shrinkB=0, mutation_scale=1))


def icon_database(ax, cx, cy, color):
    w, h, dh = 0.40, 0.08, 0.13
    for k in range(3):
        yk = cy + 0.13 - k * dh
        ax.add_patch(Rectangle((cx - w / 2, yk - dh), w, dh, fc="white", ec="none", zorder=2))
        ax.plot([cx - w / 2, cx - w / 2], [yk, yk - dh], color=color, lw=0.9, zorder=3)
        ax.plot([cx + w / 2, cx + w / 2], [yk, yk - dh], color=color, lw=0.9, zorder=3)
        ax.add_patch(Ellipse((cx, yk - dh), w, h, fc="white", ec=color, lw=0.9, zorder=2.5 - k * 0.1))
    ax.add_patch(Ellipse((cx, cy + 0.13), w, h, fc=color, ec=color, lw=0.9, alpha=0.35, zorder=4))
    ax.add_patch(Ellipse((cx, cy + 0.13), w, h, fc="none", ec=color, lw=0.9, zorder=4))


def icon_funnel(ax, cx, cy, color):
    ax.add_patch(Polygon([(cx - 0.22, cy + 0.18), (cx + 0.22, cy + 0.18), (cx + 0.05, cy - 0.02),
                          (cx + 0.05, cy - 0.2), (cx - 0.05, cy - 0.14), (cx - 0.05, cy - 0.02)],
                         closed=True, fc="white", ec=color, lw=0.9))
    rng = np.random.default_rng(3)
    for _ in range(9):
        ax.add_patch(Circle((cx + rng.uniform(-0.15, 0.15), cy + rng.uniform(0.22, 0.34)), 0.022,
                            fc=color, ec="none", alpha=0.7))
    ax.add_patch(Circle((cx, cy - 0.27), 0.025, fc=color, ec="none"))


def icon_hairpin(ax, cx, cy, color):
    """Stem-loop: 4 base pairs closed by a 5-nt hairpin loop."""
    dx, dy, r, lr = 0.075, 0.075, 0.024, 0.115
    ys = [cy - 0.22 + k * dy for k in range(4)]
    for yk in ys:
        ax.plot([cx - dx, cx + dx], [yk, yk], color=color, lw=0.9, zorder=1)
        ax.add_patch(Circle((cx - dx, yk), r, fc=color, ec="none", zorder=2))
        ax.add_patch(Circle((cx + dx, yk), r, fc="white", ec=color, lw=0.8, zorder=2))
    lc = (cx, ys[-1] + np.sqrt(lr ** 2 - dx ** 2))
    a0 = np.arctan2(ys[-1] - lc[1], -dx)          # left stem end (≈ 229°)
    a1 = np.arctan2(ys[-1] - lc[1], dx)           # right stem end (≈ -49°)
    arc = np.linspace(a0, a0 - (a0 - a1) % (2 * np.pi), 60)
    ax.plot(lc[0] + lr * np.cos(arc), lc[1] + lr * np.sin(arc), color=color, lw=0.6, zorder=0)
    for a in np.linspace(arc[0], arc[-1], 7)[1:-1]:
        ax.add_patch(Circle((lc[0] + lr * np.cos(a), lc[1] + lr * np.sin(a)), r,
                            fc="white", ec=color, lw=0.8, zorder=2))
    ax.plot([cx - dx, cx - dx], [ys[0], ys[-1]], color=color, lw=0.6, zorder=0)
    ax.plot([cx + dx, cx + dx], [ys[0], ys[-1]], color=color, lw=0.6, zorder=0)


def icon_venn(ax, cx, cy, color):
    r, off = 0.145, 0.085
    ax.add_patch(Circle((cx - off, cy), r, fc="#0072B2", ec="none", alpha=0.28))
    ax.add_patch(Circle((cx + off, cy), r, fc="#E69F00", ec="none", alpha=0.35))
    ax.add_patch(Circle((cx - off, cy), r, fc="none", ec="#0072B2", lw=0.8))
    ax.add_patch(Circle((cx + off, cy), r, fc="none", ec="#B57A00", lw=0.8))
    ax.text(cx - off, cy + r + 0.02, "R", ha="center", va="bottom", fontweight="bold", color="#0072B2")
    ax.text(cx + off, cy + r + 0.02, "P", ha="center", va="bottom", fontweight="bold", color="#B57A00")


def icon_chart(ax, cx, cy, color):
    x0, y0 = cx - 0.2, cy - 0.17
    ax.plot([x0, x0, x0 + 0.42], [y0 + 0.36, y0, y0], color=S.INK, lw=0.8)
    for k, (m, yv) in enumerate(zip(S.METHODS, [0.15, 0.22, 0.24])):
        xk = x0 + 0.1 + k * 0.12
        ax.plot([xk, xk], [y0 + yv - 0.06, y0 + yv + 0.06], color=S.INK, lw=0.8)
        ax.plot(xk, y0 + yv, marker=S.METHOD_MARKERS[m], ms=4, mfc=S.METHOD_COLORS[m], mec=S.INK, mew=0.4)


# --------------------------------------------------------------------------- #
def main():
    S.apply()
    man = data.load_manifest()
    exc = data.load_exclusions()
    pred = data.load_predictions()
    fam_n = pred[pred.method == "MFE"].groupby("family").size().reindex(S.FAMILIES)
    exc_n = exc.reason.value_counts()
    assert fam_n.sum() == man["included_n"], "manifest and predictions disagree"
    assert exc_n.sum() == man["excluded_n"], "manifest and exclusions disagree"

    global _RENDERER
    fig = plt.figure(figsize=(W, H))
    _RENDERER = fig.canvas.get_renderer()
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.axis("off")

    xs = [MARGIN + i * (CARD_W + GAP_X) for i in range(3)]
    y_top, y_bot = MARGIN + CARD_H + GAP_Y, MARGIN
    tx_off = ICON_COL
    wrap = CARD_W - ICON_COL - PAD  # text column width (inches)
    body_top = lambda y: y + CARD_H - HEADER_H - 0.08

    # 1 — data source
    c = card(ax, xs[0], y_top, 1, "Reference data", "data")
    icon_database(ax, xs[0] + 0.32, y_top + CARD_H / 2 - 0.12, c["accent"])
    lines(ax, xs[0] + tx_off, body_top(y_top), [
        "**ArchiveII",
        f"{man['input_n']:,} RNAs with sequence and reference secondary structure",
        f"SHA-256 {man['input_sha256'][:10]}…",
    ], wrap)

    # 2 — curation
    c = card(ax, xs[1], y_top, 2, "Eligibility filters", "curation")
    icon_funnel(ax, xs[1] + 0.30, y_top + CARD_H / 2 - 0.12, c["accent"])
    y = body_top(y_top)
    ax.text(xs[1] + tx_off, y, f"Excluded: {man['excluded_n']:,}", ha="left", va="top", fontweight="bold")
    y -= LINE * 1.1
    for reason, n in exc_n.items():
        label = REASON_LABELS.get(reason, reason).format(max_length=man["max_length"])
        ax.text(xs[1] + tx_off, y, label, ha="left", va="top")
        ax.text(xs[1] + CARD_W - 0.08, y, f"{n:,}", ha="right", va="top", color=c["accent"],
                fontweight="bold")
        y -= LINE
    lines(ax, xs[1] + tx_off, y - 0.03, ["Pseudoknotted entries are excluded, never stripped"],
          wrap, color=S.MUTED, style="italic")

    # 3 — benchmark set (bars ∝ n)
    c = card(ax, xs[2], y_top, 3, "Benchmark set", "data")
    y = body_top(y_top)
    ax.text(xs[2] + 0.12, y, f"Included: {man['included_n']:,} RNAs, 4 families", ha="left", va="top",
            fontweight="bold")
    y -= LINE * 1.35
    label_w, bar_x0 = 0.80, xs[2] + 0.12 + 0.80
    bar_max = CARD_W - 0.12 - label_w - 0.45
    for fam in S.FAMILIES:
        ax.text(xs[2] + 0.12, y, S.FAMILY_LABELS[fam], ha="left", va="center")
        bw = bar_max * fam_n[fam] / fam_n.max()
        ax.add_patch(Rectangle((bar_x0, y - 0.055), max(bw, 0.01), 0.11, fc=c["accent"], ec="none",
                               alpha=0.75))
        ax.text(bar_x0 + bw + 0.05, y, f"{fam_n[fam]:,}", ha="left", va="center")
        y -= LINE * 1.3
    ax.text(xs[2] + 0.12, y + 0.02, f"Length ≤ {man['max_length']} nt; pseudoknot-free", ha="left",
            va="top", color=S.MUTED, style="italic")

    # 4 — folding
    c = card(ax, xs[0], y_bot, 4, f"ViennaRNA {man['viennarna_version']}", "model")
    icon_hairpin(ax, xs[0] + 0.30, y_bot + CARD_H / 2 - 0.12, c["accent"])
    lines(ax, xs[0] + tx_off, body_top(y_bot), [
        "**Three fixed estimators",
        "MFE: minimum free energy",
        "Centroid of the Boltzmann ensemble",
        f"MEA (γ = {man['mea_gamma']:g})",
        "Ensemble diversity per nt",
    ], wrap)

    # 5 — scoring
    c = card(ax, xs[1], y_bot, 5, "Exact base-pair scoring", "model")
    icon_venn(ax, xs[1] + 0.27, y_bot + CARD_H / 2 - 0.16, c["accent"])
    lines(ax, xs[1] + tx_off, body_top(y_bot), [
        "R: reference pairs",
        "P: predicted pairs",
        "TP = |R ∩ P|",
        "FP = |P − R|",
        "FN = |R − P|",
        "F1 = 2TP / (2TP + FP + FN)",
    ], wrap)

    # 6 — analysis
    c = card(ax, xs[2], y_bot, 6, "Paired analysis", "analysis")
    icon_chart(ax, xs[2] + 0.30, y_bot + CARD_H / 2 - 0.12, c["accent"])
    lines(ax, xs[2] + tx_off, body_top(y_bot), [
        "**Outputs",
        "F1 by family (Fig. 2)",
        "Paired ΔF1 vs. MFE (Fig. 3)",
        "Diversity vs. F1 (Fig. 4)",
        "95% organism-cluster bootstrap CIs",
    ], wrap)

    # Arrows: 1→2→3, 3 ⤵ 4, 4→5→6
    ym = y_top + CARD_H / 2
    for i in range(2):
        arrow(ax, (xs[i] + CARD_W + 0.05, ym), (xs[i + 1] - 0.05, ym))
    yb = y_bot + CARD_H / 2
    for i in range(2):
        arrow(ax, (xs[i] + CARD_W + 0.05, yb), (xs[i + 1] - 0.05, yb))
    y_mid = y_bot + CARD_H + GAP_Y / 2
    x3, x4 = xs[2] + CARD_W / 2, xs[0] + CARD_W / 2
    ax.plot([x3, x3, x4], [y_top - 0.04, y_mid, y_mid], color=S.MUTED, lw=1.0, solid_joinstyle="round")
    arrow(ax, (x4, y_mid), (x4, y_bot + CARD_H + 0.04))

    for msg in check_containment(fig, ax):
        print(f"[fig1_workflow] {msg}")
    S.save(fig, "fig1_workflow")


if __name__ == "__main__":
    main()
