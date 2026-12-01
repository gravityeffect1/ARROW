"""Shared figure theme for all ARROW publication figures.

Every figure script imports this module so that fonts, line widths, marker
sizes, palettes and export settings are identical across figures.

Sizing follows Nature (89 / 183 mm) and Frontiers (85 / 180 mm) column
widths; we use the narrower of the two so a figure fits either venue.
All text is >= 8 pt at the exported (print) size.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt

MM = 1 / 25.4
SINGLE_COL = 85 * MM   # 3.35 in
DOUBLE_COL = 180 * MM  # 7.09 in

FONT_SIZE = 8          # minimum text size at print size
PANEL_LABEL_SIZE = 10  # bold lowercase panel letters (Nature style)

# Okabe-Ito colour-blind-safe palette. Each estimator also gets a unique
# marker so figures stay legible in greyscale.
METHODS = ["MFE", "Centroid", "MEA"]
METHOD_COLORS = {"MFE": "#0072B2", "Centroid": "#E69F00", "MEA": "#009E73"}
METHOD_MARKERS = {"MFE": "o", "Centroid": "s", "MEA": "D"}
METHOD_LABELS = {"MFE": "MFE", "Centroid": "Centroid", "MEA": "MEA (γ = 1)"}

# Paired-outcome encoding (greyscale, independent of the method colours).
OUTCOME_COLORS = {"better": "#3B3B3B", "tied": "#BDBDBD", "worse": "#F2F2F2"}

# Family order (largest n first) and human-readable labels.
FAMILIES = ["5S_rRNA", "SRP", "tRNA", "RNaseP"]
FAMILY_LABELS = {"5S_rRNA": "5S rRNA", "SRP": "SRP RNA", "tRNA": "tRNA", "RNaseP": "RNase P RNA"}

INK = "#222222"
MUTED = "#6B6B6B"
REF_LINE = dict(color="#8C8C8C", lw=0.6, ls=(0, (3, 2)), zorder=0)

FIG_DIR = Path(__file__).resolve().parents[1] / "figures"


def apply() -> None:
    """Install the shared rcParams."""
    import sys
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size": FONT_SIZE,
        "axes.titlesize": FONT_SIZE,
        "axes.labelsize": FONT_SIZE,
        "xtick.labelsize": FONT_SIZE,
        "ytick.labelsize": FONT_SIZE,
        "legend.fontsize": FONT_SIZE,
        "legend.title_fontsize": FONT_SIZE,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "xtick.minor.size": 1.5,
        "ytick.minor.size": 1.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": False,
        "lines.linewidth": 1.0,
        "lines.markersize": 4,
        "patch.linewidth": 0.6,
        "legend.frameon": False,
        "legend.handlelength": 1.2,
        "legend.handletextpad": 0.4,
        "legend.borderaxespad": 0.2,
        "legend.columnspacing": 1.0,
        "figure.dpi": 150,
        "savefig.dpi": 600,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.02,
        "pdf.fonttype": 42,        # embed TrueType: editable text in Illustrator
        "ps.fonttype": 42,
        "svg.fonttype": "none",    # keep text as text in SVG
        "axes.unicode_minus": True,
    })


def panel_label(ax, letter: str, dx_pt: float = -30, dy_pt: float = 6) -> None:
    """Bold lowercase panel letter offset (in points) from the axes' top-left corner."""
    from matplotlib.transforms import ScaledTranslation
    trans = ax.transAxes + ScaledTranslation(dx_pt / 72, dy_pt / 72, ax.figure.dpi_scale_trans)
    ax.text(0, 1, letter, transform=trans, fontsize=PANEL_LABEL_SIZE,
            fontweight="bold", va="bottom", ha="left")


def check_layout(fig) -> list[str]:
    """Return a list of problems: text outside the figure or overlapping text.

    Used after every render as an automated guard against clipped labels,
    colliding tick labels and legends sitting on top of annotations.
    """
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    # Tick labels whose tick lies outside the view limits are never drawn.
    hidden = set()
    for ax in fig.axes:
        for axis, lim in ((ax.xaxis, ax.get_xlim()), (ax.yaxis, ax.get_ylim())):
            lo, hi = min(lim), max(lim)
            for tick in axis.get_major_ticks():
                if not (lo - 1e-9 <= tick.get_loc() <= hi + 1e-9):
                    hidden.update({id(tick.label1), id(tick.label2)})
    texts = [t for t in fig.findobj(mpl.text.Text)
             if t.get_visible() and t.get_text().strip() and id(t) not in hidden]
    boxes = [(t, t.get_window_extent(r)) for t in texts]
    problems = []
    # With bbox="tight" nothing is clipped, but anything outside the canvas
    # widens the exported file beyond the column width, so that fonts shrink
    # below 8 pt once placed at column width. Flag that explicitly.
    tb = fig.get_tightbbox(r)
    w_in, h_in = fig.get_size_inches()
    if tb.width > w_in + 0.03:
        problems.append(f"exported width {tb.width / MM / 1:.0f} mm exceeds target {w_in / MM:.0f} mm")
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            (t1, b1), (t2, b2) = boxes[i], boxes[j]
            if b1.width == 0 or b2.width == 0:
                continue
            ov_w = min(b1.x1, b2.x1) - max(b1.x0, b2.x0)
            ov_h = min(b1.y1, b2.y1) - max(b1.y0, b2.y0)
            if ov_w > 1 and ov_h > 1:
                problems.append(f"overlap: {t1.get_text()!r} x {t2.get_text()!r}")
    return problems


def save(fig, name: str) -> list[Path]:
    """Export PDF + SVG (vector) and a 600-dpi PNG preview to figures/."""
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    problems = check_layout(fig)
    paths = []
    for ext in ("pdf", "svg", "png"):
        p = FIG_DIR / f"{name}.{ext}"
        fig.savefig(p, metadata={"Creator": "ARROW figures_src"} if ext != "png" else None)
        paths.append(p)
    plt.close(fig)
    status = "OK" if not problems else "; ".join(problems)
    print(f"[{name}] layout check: {status}")
    return paths
