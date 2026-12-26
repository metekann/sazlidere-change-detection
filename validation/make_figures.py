"""Slide figures for the validation part (EHB 466E, Sazlidere).
Usage: python make_figures.py METRICS_CSV CROPS_DIR OUT_DIR
METRICS_CSV is metrics.csv from validate.py. CROPS_DIR holds screenshots of Esri
Wayback crops, two points per sheet, 160 m wide, columns = 2017, 2020, 2025."""
import sys
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Rectangle

BLUE, GREY, DARK = "#1F5FA8", "#6B6B6B", "#222222"
plt.rcParams.update({"font.size": 20, "axes.titlesize": 20, "axes.labelsize": 20, "xtick.labelsize": 18,
                     "ytick.labelsize": 20, "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.dpi": 200, "figure.facecolor": "white"})
NAMES = {"V6.3 (with water mask)": "V6.3 (ours)", "V6.2 (no water mask)": "V6.2 (no water mask)",
         "Dynamic World": "Dynamic World", "v5 persistent rule": "Our old rule (v5)",
         "NDVI only (ablation)": "NDVI only", "NDVI + NDBI, 2025": "NDVI + NDBI", "Zha et al. (2003)": "Zha et al. 2003"}


def scores(csv):
    t = pd.read_csv(csv).set_index(["method", "kind"])
    fig, axes = plt.subplots(1, 3, figsize=(13, 6.4), sharey=True, layout="constrained")
    panels = [("F1", "points", "F1 score"), ("MCC", "points", "MCC"), ("F1", "area-weighted", "F1, weighted by area")]
    for ax, (m, kind, label) in zip(axes, panels):
        for i, name in enumerate(NAMES):
            r = t.loc[(name, kind)]
            c, first = (BLUE, True) if i == 0 else (GREY, False)
            ax.plot([r[m + "_lo"], r[m + "_hi"]], [i, i], color=c, lw=5 if first else 3, solid_capstyle="butt")
            ax.plot(r[m], i, "o" if first else "s", color=c, ms=14 if first else 10)
            if first:
                ax.text(r[m], i - 0.28, f"{r[m]:.2f}", color=c, ha="center", va="bottom", fontweight="bold")
        ax.set(xlabel=label, xlim=(-0.12, 1.04), ylim=(6.5, -0.85), xticks=[0, .25, .5, .75, 1])
        ax.set_xticklabels(["0", "", "0.5", "", "1"])
        ax.grid(axis="x", color="#DDDDDD", lw=0.8)
        ax.set_axisbelow(True)
        ax.tick_params(axis="y", length=0)
    axes[0].set_yticks(range(7), NAMES.values())
    return fig


def errors(crops):
    # sheet, row, column of the earlier image, its date, title, reason
    ex = [("sheet_216_37.jpg", 0, 1, "Jul 2020", "Reservoir shore", "Water in May, but dry in\nthe summer images"),
          ("sheet_216_37.jpg", 1, 0, "Feb 2017", "Bare field", "Green in summer 2018,\nbare in 2025"),
          ("sheet_86_134.jpg", 0, 0, "Jul 2017", "Narrow park path", "Grass beside the path\nkeeps NDVI high"),
          ("sheet_86_134.jpg", 1, 0, "Feb 2017", "Edge of a yard", "Box is part yard,\npart bushes")]
    fig, axes = plt.subplots(2, 4, figsize=(13, 6.7))
    fig.subplots_adjust(left=0.005, right=0.995, top=0.835, bottom=0.185, wspace=0.03, hspace=0.03)
    for k, (sheet, row, col, before, title, why) in enumerate(ex):
        im = plt.imread(crops / sheet)
        s = im.shape[1] / 3
        for ax, c, date in ((axes[0, k], col, before), (axes[1, k], 2, "May 2025")):
            a = im[int(row * s) + 2:int((row + 1) * s) - 2, int(c * s) + 2:int((c + 1) * s) - 2]
            ax.imshow(a, extent=(0, 160, 160, 0))
            ax.add_patch(Rectangle((70, 70), 20, 20, fill=False, ec="#FFE100", lw=3))
            ax.text(5, 130, date, color="white", fontsize=18, va="bottom",
                    bbox=dict(fc="black", ec="none", alpha=0.75, pad=3))
            ax.set_ylim(135, 25)
            ax.axis("off")
        axes[0, k].set_title(title, loc="left", pad=8)
        axes[1, k].text(0, 139, why, fontsize=18, va="top", color=DARK)
    for x0, x1, txt in ((0.005, 0.49, "False alarms: V6.3 says built, it is not"), (0.51, 0.995, "Missed: built, V6.3 did not see it")):
        fig.text(x0, 0.942, txt, fontsize=21, fontweight="bold", va="bottom")
        fig.add_artist(plt.Line2D([x0, x1], [0.927, 0.927], color=DARK, lw=1.5))
    fig.text(0.995, 0.005, "Images: Esri World Imagery Wayback. Yellow box: 20 m.", fontsize=18, ha="right", va="bottom", color=GREY)
    return fig


if __name__ == "__main__":
    out = Path(sys.argv[3]); out.mkdir(parents=True, exist_ok=True)
    scores(sys.argv[1]).savefig(out / "scores_with_ci.png")
    errors(Path(sys.argv[2])).savefig(out / "error_examples.png")
