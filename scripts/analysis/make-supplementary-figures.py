#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Build the supplementary figures S1-S3 from the published benchmark result CSVs."""

import argparse
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager as fm
from matplotlib.legend_handler import HandlerBase
from matplotlib.lines import Line2D
from matplotlib.markers import MarkerStyle
from matplotlib.patches import Rectangle
from matplotlib.path import Path as MPath
from matplotlib.transforms import Affine2D

CM = 1 / 2.54  # cm -> inch

HERE = Path(__file__).resolve().parent
DOCS = HERE.parent.parent / "docs"


# ---- shared style ----

# The first installed font wins; the fallbacks are the other Palatino designs.
FONT_CANDIDATES = ["Book Antiqua", "Palatino Linotype", "Palatino", "TeX Gyre Pagella",
                   "P052", "URW Palladio L"]
# Office on macOS hides Book Antiqua in the app bundle, where matplotlib does not look.
OFFICE_FONT_DIRS = [f"/Applications/Microsoft {app}.app/Contents/Resources/DFonts"
                    for app in ("Word", "PowerPoint", "Excel")]
OFFICE_FONT_FILES = {"bkant.ttf", "antquab.ttf", "antquai.ttf", "antquabi.ttf"}

C_BLACK = "#000000"
C_OURS = "#C00000"   # Stage-Dock
C_DARK = "#595959"   # emphasis grey
C_GRID = "#BFBFBF"   # horizontal grid lines
C_AXIS = "#000000"   # bottom axis line

LW_LINE = 0.45       # polyline
LW_MARK = 0.45       # marker edge, same weight as the polyline
LW_BAR = 0.4         # bar edge
LW_AXIS = 0.4        # bottom axis line
LW_GRID = 0.3        # horizontal grid lines
LW_HATCH = 0.3       # bar pattern lines

FS_TICK = 7.5        # tick labels
FS_LABEL = 8         # axis titles
FS_LEGEND = 7.5
FS_NOTE = 7          # in-plot annotations
FS_VALUE = 6         # small numeric labels
FS_SUBCAP = 8.5      # (a), (b) panel captions

# The Excel "star" marker: an X with a vertical stroke.
_STAR = MarkerStyle(
    MPath([(-1, -1), (1, 1), (-1, 1), (1, -1), (0, -1), (0, 1)],
          [MPath.MOVETO, MPath.LINETO] * 3),
    capstyle="butt",
)

# Colour and marker per method; ms is tuned per shape so the markers look equal [pt].
SERIES = {
    "stage_dock": dict(color=C_OURS,  marker="o",   ms=3.3),
    "sr":         dict(color=C_BLACK, marker="s",   ms=3.0),
    "sh":         dict(color=C_BLACK, marker="^",   ms=3.6),
    "hyperband":  dict(color=C_BLACK, marker="D",   ms=2.7),
    "lucb":       dict(color=C_BLACK, marker=_STAR, ms=3.6),
    # the uncorrected estimator is stage_dock minus one component, so it keeps the circle
    "uncorrected": dict(color=C_BLACK, marker="o", ms=3.3),
    "weighted":    dict(color=C_DARK,  marker="o", ms=3.3),
}

HATCH_GAP = 2.4      # spacing between bar hatch lines [pt]
DOT_PITCH = 2.6      # spacing between bar dots [pt]
DOT_SIZE = 0.8       # dot diameter [pt]

FORMATS = ("png", "svg", "pdf")

#: Timestamps and tool names would make two builds differ; SVG ids are salted instead.
NO_METADATA = {"pdf": {"CreationDate": None, "Creator": None, "Producer": None},
               "svg": {"Date": None, "Creator": None},
               "png": {"Software": None}}


def setup_style():
    for folder in map(Path, OFFICE_FONT_DIRS):
        if folder.is_dir():
            for file in folder.iterdir():
                if file.name.lower() in OFFICE_FONT_FILES:
                    fm.fontManager.addfont(str(file))
    installed = {f.name for f in fm.fontManager.ttflist}
    font = next((name for name in FONT_CANDIDATES if name in installed), "DejaVu Serif")
    plt.rcParams.update({
        "font.family": font,
        "font.size": FS_TICK,
        # Math text ($c$, $M$, $\eta$, $\psi$) in the same font, italic.
        "mathtext.fontset": "custom",
        "mathtext.rm": font,
        "mathtext.it": f"{font}:italic",
        "mathtext.bf": f"{font}:bold",
        "mathtext.cal": font,
        "mathtext.sf": font,
        "mathtext.tt": font,
        "axes.unicode_minus": True,
        "axes.linewidth": LW_AXIS,
        "axes.labelsize": FS_LABEL,
        "axes.labelpad": 3,
        "xtick.labelsize": FS_TICK,
        "ytick.labelsize": FS_TICK,
        "legend.fontsize": FS_LEGEND,
        "lines.dash_capstyle": "butt",
        "lines.solid_capstyle": "butt",
        # PDF embeds the font; SVG outlines the glyphs, so the shapes survive without it
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "path",
        "svg.hashsalt": "stage-dock-supplementary",
        "savefig.dpi": 600,
    })
    return font


def new_figure(width_cm, height_cm):
    return plt.figure(figsize=(width_cm * CM, height_cm * CM))


def add_axes(fig, left, bottom, right, top):
    """Margins in inches. Saving does not crop, so the canvas size is the figure size."""
    w, h = fig.get_size_inches()
    return fig.add_axes([left / w, bottom / h, (w - left - right) / w, (h - bottom - top) / h])


def excel_axes(ax, axis_color=C_AXIS):
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(axis_color)
    ax.spines["bottom"].set_linewidth(LW_AXIS)
    ax.tick_params(axis="both", which="both", length=0, pad=3)
    ax.yaxis.grid(True, color=C_GRID, linewidth=LW_GRID)
    ax.xaxis.grid(False)
    ax.set_axisbelow(True)


def draw_series(ax, x, y, key, filled=(), zorder=2.0):
    """filled=True fills every point; a list fills only those indices."""
    s = SERIES[key]
    for i, (xi, yi) in enumerate(zip(x, y)):
        fill = filled is True or (filled is not False and i in filled)
        ax.plot([xi], [yi], ls="none", marker=s["marker"], ms=s["ms"],
                mfc=s["color"] if fill else "none", mec=s["color"], mew=LW_MARK,
                zorder=zorder, clip_on=False)
    ax.plot(x, y, color=s["color"], lw=LW_LINE, solid_joinstyle="round", zorder=zorder + 0.05)


def series_handle(key, label, filled=False):
    s = SERIES[key]
    return Line2D([], [], color=s["color"], lw=LW_LINE, marker=s["marker"], ms=s["ms"],
                  mfc=s["color"] if filled else "none", mec=s["color"], mew=LW_MARK, label=label)


class Swatch(Rectangle):
    """A bar sample for the legend (kind: None = solid fill, "/" = hatch, "." = dots)."""

    def __init__(self, label, facecolor="white", kind=None):
        super().__init__((0, 0), 1, 1, facecolor=facecolor, edgecolor=C_BLACK,
                         linewidth=LW_BAR, label=label)
        self.kind = kind


class SwatchHandler(HandlerBase):
    def create_artists(self, legend, handle, xdescent, ydescent, width, height, fontsize, trans):
        x0, y0 = -xdescent, -ydescent
        box = Rectangle((x0, y0), width, height, facecolor=handle.get_facecolor(),
                        edgecolor=C_BLACK, linewidth=LW_BAR, transform=trans)
        return [box] + hatch_artists(handle.kind, x0, y0, x0 + width, y0 + height, trans)


def top_legend(ax, handles, ncol, gap_pt=4.5, **kwargs):
    """A frameless legend centred above the axes; gap_pt is the gap to them [pt]."""
    axes_height_pt = ax.get_position().height * ax.figure.get_figheight() * 72
    opts = dict(loc="lower center", bbox_to_anchor=(0.5, 1 + gap_pt / axes_height_pt),
                ncol=ncol, frameon=False, borderaxespad=0, borderpad=0, handlelength=2.0,
                handletextpad=0.5, columnspacing=1.6, labelspacing=0.35)
    opts.update(kwargs)
    return ax.legend(handles=handles, handler_map={Swatch: SwatchHandler()}, **opts)


def hatch_artists(kind, x0, y0, x1, y1, transform, zorder=2.5):
    """The pattern inside (x0, y0)-(x1, y1) [pt] out of real lines or dots: matplotlib's
    own hatch becomes an SVG pattern fill that some word processors drop."""
    w, h = x1 - x0, y1 - y0
    xs, ys = [], []
    if kind == "/":
        step = HATCH_GAP * math.sqrt(2)                 # vertical spacing of adjacent lines
        c = step * (math.floor(-w / step) + 1)          # line: y - y0 = (x - x0) + c
        while c < h:
            start = (x0, y0 + c) if c >= 0 else (x0 - c, y0)
            end = (x0 + h - c, y1) if h - c <= w else (x1, y0 + w + c)
            xs += [start[0], end[0], math.nan]
            ys += [start[1], end[1], math.nan]
            c += step
        return [Line2D(xs, ys, color=C_BLACK, lw=LW_HATCH, solid_capstyle="butt",
                       transform=transform, zorder=zorder)]
    if kind == ".":
        q = DOT_PITCH / math.sqrt(2)                    # pitch of the staggered grid
        margin = DOT_SIZE / 2 + LW_BAR / 2 + 0.45       # clearance from the bar edge
        xc = (x0 + x1) / 2                              # symmetric about the bar centre
        n = int((w / 2 - margin) // q)
        row = 0
        while y0 + margin + row * q <= y1 - margin:
            for i in range(-n, n + 1):
                if (i + row) % 2 == 0:
                    xs.append(xc + i * q)
                    ys.append(y0 + margin + row * q)
            row += 1
        return [Line2D(xs, ys, ls="none", marker="o", ms=DOT_SIZE, mfc=C_BLACK, mec="none",
                       transform=transform, zorder=zorder)]
    return []


def patterned_bars(ax, centers, values, width, facecolor="white", kind=None):
    """Patterned bars from the axis bottom; call after the limits are set."""
    (xa, xb), (ya, yb) = ax.get_xlim(), ax.get_ylim()
    ax.bar(centers, [v - ya for v in values], width=width, bottom=ya, facecolor=facecolor,
           edgecolor=C_BLACK, linewidth=LW_BAR, zorder=2)
    if kind is None:
        return
    fig = ax.figure
    box = ax.get_position()
    fig_w, fig_h = fig.get_size_inches()
    w_pt, h_pt = box.width * fig_w * 72, box.height * fig_h * 72
    # pt coordinates with the lower-left corner of the axes as the origin
    to_pt = (Affine2D().scale(1 / 72).translate(box.x0 * fig_w, box.y0 * fig_h)
             + fig.dpi_scale_trans)
    for x, v in zip(centers, values):
        left = (x - width / 2 - xa) / (xb - xa) * w_pt
        right = (x + width / 2 - xa) / (xb - xa) * w_pt
        top = (v - ya) / (yb - ya) * h_pt
        for artist in hatch_artists(kind, left, 0, right, top, to_pt):
            ax.add_artist(artist)


def save(fig, out_dir, name):
    # every artist is inside the axes, so clipping off keeps the SVG free of clip paths
    for artist in fig.findobj():
        artist.set_clip_on(False)
    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in FORMATS:
        fig.savefig(out_dir / f"{name}.{ext}", metadata=NO_METADATA[ext])
    plt.close(fig)


# ---- data access: every figure reads its values from these CSVs ----

MACRO = ["dockings_per_ligand", "recall", "depth"]


def _macro(frame, by):
    """Mean over the seeds within a target, then unweighted over the targets."""
    cols = [c for c in MACRO if c in frame.columns]
    per_target = frame.groupby(by + ["target"])[cols].mean()
    return per_target.groupby(by).mean()


def threshold_curve(tables):
    raw = pd.read_csv(tables / "supplementary-heldout-threshold-raw.csv")
    return _macro(raw, ["c"]).sort_values("dockings_per_ligand")


def drift(tables):
    """Offset deviation by depth, restricted to the depths every run reached."""
    d = pd.read_csv(tables / "supplementary-offset-drift.csv")
    return d[d["runs"] == d["runs"].max()].sort_values("depth")


def resampling(tables):
    agg = pd.read_csv(tables / "supplementary-acs-resampling.csv")
    return agg[agg["block"] == "run"].set_index("scheme")


def bootstrap(tables):
    return pd.read_csv(tables / "supplementary-bootstrap-count.csv").sort_values("B")


# ---- Fig. S1: structure-offset drift ----

def fig_s1(out_dir, tables):
    dr = drift(tables)

    fig = new_figure(12.2, 6.0)
    axa = add_axes(fig, 0.52, 0.42, 2.62, 0.62)
    axb = add_axes(fig, 3.12, 0.42, 0.12, 0.62)
    x = np.arange(len(dr))
    ticks = [str(int(v)) for v in dr["depth"]]
    ref = float(dr["mean_b_full_sd"].iloc[0])

    for ax, obs, surv, cap, ylab in (
            (axa, "mae_observed", "mae_survivors", "(a)", "MAE (kcal/mol)"),
            (axb, "rmse_observed", "rmse_survivors", "(b)", "RMSE (kcal/mol)")):
        excel_axes(ax)
        ax.set_xlim(-0.45, len(dr) - 0.55)
        ax.set_ylim(0.0, 0.56)
        ax.set_yticks([0.0, 0.14, 0.28, 0.42, 0.56])
        ax.set_xticks(x)
        ax.set_xticklabels(ticks)
        ax.set_xlabel("Observation depth $d$")
        ax.set_ylabel(ylab)
        ax.axhline(ref, color=C_DARK, lw=LW_LINE, ls=(0, (2.2, 1.6)), zorder=1.5)
        ax.annotate("spread of the reference offsets", xy=(x[0], ref),
                    xytext=(-2.0, -3.0), textcoords="offset points",
                    fontsize=FS_NOTE, color=C_DARK, ha="left", va="top")
        draw_series(ax, x, dr[obs].tolist(), "sr")
        draw_series(ax, x, dr[surv].tolist(), "weighted")
        ax.text(0.5, 1.0, cap, transform=ax.transAxes, fontsize=FS_SUBCAP,
                ha="center", va="bottom")
        top_legend(ax, [series_handle("sr", "all observers"),
                        series_handle("weighted", "survivors")],
                   ncol=2, gap_pt=14.0, columnspacing=0.9, handlelength=1.7)

    save(fig, out_dir, "figureS1-offset-drift")


# ---- Fig. S2: resampling schemes on the cost-accuracy curve ----

def fig_s2(out_dir, tables):
    curve = threshold_curve(tables)
    run = resampling(tables)

    fig = new_figure(7.5, 7.5)
    ax = add_axes(fig, 0.56, 0.44, 0.14, 0.46)
    excel_axes(ax)
    ax.set_xlim(4.4, 8.8)
    ax.set_ylim(0.90, 1.0)
    ax.set_yticks([0.90, 0.925, 0.95, 0.975, 1.0])
    ax.set_xticks([5, 6, 7, 8])
    ax.set_xlabel("Dockings per ligand")
    ax.set_ylabel("Recall")

    x = curve["dockings_per_ligand"].tolist()
    y = curve["recall"].tolist()
    dedup = run.loc["dedup (shipped)"]
    default_i = x.index(min(x, key=lambda v: abs(v - float(dedup["dockings_per_ligand"]))))
    draw_series(ax, x, y, "stage_dock", filled=[default_i])

    w = run.loc["weighted"]
    s = SERIES["weighted"]
    ax.plot([float(w["dockings_per_ligand"])], [float(w["recall"])], ls="none",
            marker=s["marker"], ms=s["ms"], mfc=s["color"], mec=s["color"],
            mew=LW_MARK, zorder=2.4, clip_on=False)

    top_legend(ax, [series_handle("stage_dock", r"deduplicated, $c$ sweep", filled=True),
                    series_handle("weighted",
                                  r"multiplicity-weighted, $c$ = 0.94", filled=True)],
               ncol=1, gap_pt=4.5)

    save(fig, out_dir, "figureS2-resampling-scheme")


# ---- Fig. S3: sensitivity to the number of resamples ----

def fig_s3(out_dir, tables):
    b = bootstrap(tables)
    default_i = int(np.argmin(np.abs(b["B"].values - 6)))

    fig = new_figure(12.2, 6.6)
    axa = add_axes(fig, 0.52, 0.42, 2.58, 0.82)
    axb = add_axes(fig, 3.18, 0.42, 0.12, 0.82)
    x = np.arange(len(b))
    ticks = [str(int(v)) for v in b["B"]]

    # ---- (a) recall and observation cost against B ----
    excel_axes(axa)
    axa.set_xlim(-0.45, len(b) - 0.55)
    axa.set_ylim(0.970, 0.990)
    axa.set_yticks([0.970, 0.975, 0.980, 0.985, 0.990])
    axa.set_xticks(x)
    axa.set_xticklabels(ticks)
    axa.set_xlabel("Number of resamples $B$")
    axa.set_ylabel("Recall")
    draw_series(axa, x, b["recall"].tolist(), "stage_dock", filled=[default_i])

    axc = axa.twinx()
    axc.set_ylim(6.8, 7.8)
    axc.set_yticks([6.8, 7.05, 7.3, 7.55, 7.8])
    axc.set_ylabel("Dockings per ligand")
    for side in ("top", "left", "right"):
        axc.spines[side].set_visible(False)
    axc.spines["bottom"].set_color(C_AXIS)
    axc.spines["bottom"].set_linewidth(LW_AXIS)
    axc.tick_params(axis="both", which="both", length=0, pad=3)
    axc.xaxis.grid(False)
    axc.yaxis.grid(False)
    draw_series(axc, x, b["dockings_per_ligand"].tolist(), "sr")
    axa.text(0.5, 1.0, "(a)", transform=axa.transAxes, fontsize=FS_SUBCAP,
             ha="center", va="bottom")
    top_legend(axa, [series_handle("stage_dock", "Recall, left axis", filled=True),
                     series_handle("sr", "D/N, right axis")],
               ncol=1, gap_pt=13.0, labelspacing=0.45)

    # ---- (b) CPU time of a run and of the stability test within it ----
    excel_axes(axb)
    axb.set_xlim(-0.45, len(b) - 0.55)
    axb.set_ylim(0, 3200)
    axb.set_yticks([0, 800, 1600, 2400, 3200])
    axb.set_xticks(x)
    axb.set_xticklabels(ticks)
    axb.set_xlabel("Number of resamples $B$")
    axb.set_ylabel("CPU time per run (ms)")
    draw_series(axb, x, b["run_cpu_ms"].tolist(), "sh")
    draw_series(axb, x, b["stability_cpu_ms"].tolist(), "stage_dock",
                filled=[default_i])
    axb.text(0.5, 1.0, "(b)", transform=axb.transAxes, fontsize=FS_SUBCAP,
             ha="center", va="bottom")
    top_legend(axb, [series_handle("sh", "whole run"),
                     series_handle("stage_dock", "stability test", filled=True)],
               ncol=1, gap_pt=13.0, labelspacing=0.45)

    save(fig, out_dir, "figureS3-resample-count")


FIGURES = {"s1": fig_s1, "s2": fig_s2, "s3": fig_s3}


def main():
    ap = argparse.ArgumentParser(
        description="Build supplementary figures S1-S3 from the published result CSVs.")
    ap.add_argument("out_dir", nargs="?", default=str(DOCS / "assets"),
                    help="directory the figures are written to; default docs/assets")
    ap.add_argument("tables", nargs="?", default=str(DOCS / "tables"),
                    help="directory the result CSVs are read from; default docs/tables")
    ap.add_argument("--only", nargs="*", choices=sorted(FIGURES), default=sorted(FIGURES),
                    help="build only these figures; default all three")
    args = ap.parse_args()

    out_dir, tables = Path(args.out_dir), Path(args.tables)
    font = setup_style()
    print("font: %s%s" % (font, "" if font == FONT_CANDIDATES[0]
                          else "  (%s not found, using a fallback)" % FONT_CANDIDATES[0]))
    for key in args.only:
        FIGURES[key](out_dir, tables)
        print("wrote %s -> %s" % (key.upper(), ", ".join(
            "%s.%s" % (out_dir.name, ext) for ext in FORMATS)))


if __name__ == "__main__":
    main()
