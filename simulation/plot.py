"""Plot graph and coefficient recovery from locally generated summaries."""

import argparse
import csv
from itertools import product
from math import isfinite
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
GRAPHS = {"random": "Random graphs", "hub": "Hub graphs", "chain": "Chain graphs"}
SIZES = (1000, 2000, 3000, 4000, 5000)
METHODS = ("CHARGE", "LiNGAM", "RFCI", "LRpS-GES")
METRICS = ("FDR", "TPR", "SHD", "JI")
COLORS = ("#3498db", "#e74c3c", "#2ecc71", "#f39c12")


def read_summary(path, *, structure):
    keys = ("graph", "n", "method") if structure else ("graph", "n")
    fields = METRICS if structure else METHODS[:2]
    groups = (GRAPHS, SIZES, METHODS) if structure else (GRAPHS, SIZES)
    expected = set(product(*groups))
    data = {}
    with path.open(encoding="utf-8-sig", newline="") as file:
        rows = csv.DictReader(file)
        missing = set(keys + fields).difference(rows.fieldnames or ())
        if missing:
            raise ValueError(f"{path} is missing columns {sorted(missing)}")
        for row in rows:
            location = f"{path}, line {rows.line_num}"
            if row["graph"] == "chain" and row.get("split", "false").lower() not in ("false", "0"):
                raise ValueError(f"{location} must describe the full chain")
            key = (row["graph"], int(row["n"]))
            if structure:
                key += (row["method"],)
            if key not in expected or key in data:
                raise ValueError(f"{location} has an unexpected or repeated key {key}")
            values = {name: float(row[name]) for name in fields}
            for name, value in values.items():
                if not isfinite(value) or value < 0 or (name in ("FDR", "TPR", "JI") and value > 1):
                    raise ValueError(f"{location} has an invalid value for {name}")
            data[key] = values
    if expected != data.keys():
        raise ValueError(f"{path} is missing rows for {sorted(expected - data.keys())}")
    return data


def decorate(ax):
    ax.set_facecolor("white")
    for spine in ax.spines.values():
        spine.set_color("gray")
        spine.set_linewidth(0.8)


def save_figure(fig, output, name, preview_dpi):
    fig.patch.set_facecolor("white")
    fig.savefig(output / f"{name}.pdf", bbox_inches="tight", dpi=300,
                metadata={"CreationDate": None})
    fig.savefig(output / f"{name}.png", bbox_inches="tight", dpi=preview_dpi)
    plt.close(fig)


def plot_coefficients(loss, output):
    """Compare mean Frobenius losses for CHARGE and LiNGAM."""
    plt.style.use("default")
    fig, axes = plt.subplots(1, 3, figsize=(17, 5))
    plt.rcParams.update({"font.size": 18, "axes.titlesize": 20, "axes.labelsize": 18,
                         "xtick.labelsize": 16, "ytick.labelsize": 16,
                         "legend.fontsize": 18, "pdf.fonttype": 42})
    width = 0.35
    positions = np.arange(len(SIZES))
    for ax, (graph, title) in zip(axes, GRAPHS.items()):
        heights = []
        for i, method in enumerate(METHODS[:2]):
            values = [loss[graph, n][method] for n in SIZES]
            heights.extend(values)
            ax.bar(positions + (i - 0.5) * width, values, width, color=COLORS[i],
                   label=method, alpha=0.9, edgecolor="white", linewidth=0.5,
                   hatch=("//", "\\\\")[i])
        ax.set_title(title, fontsize=20, fontweight="bold", pad=11)
        ax.set_xlabel("$n$", fontsize=18)
        ax.set_ylabel(r"$\ell_2$-loss", fontsize=18)
        ax.set_xticks(positions, labels=SIZES, fontsize=16)
        pad = 0.1 * (max(heights) - min(heights))
        ax.set_ylim(0, max(heights) + pad or 1)
        ax.tick_params(axis="y", labelsize=16)
        ax.grid(True, axis="y", alpha=0.3)
        ax.grid(True, axis="x", alpha=0.1)
        decorate(ax)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="center right",
               bbox_to_anchor=(1.02, 0.5), fontsize=18, fancybox=False,
               framealpha=1, facecolor="white", edgecolor="white", labelspacing=1.5)
    fig.tight_layout(rect=(0, 0, 1, 0.946))
    fig.subplots_adjust(right=0.88, wspace=0.3)
    save_figure(fig, output, "bar_plot", 125)


def plot_structure(metrics, output):
    plt.style.use("default")
    plt.rcParams.update({"font.size": 22, "axes.titlesize": 18, "axes.labelsize": 22,
                         "xtick.labelsize": 20, "ytick.labelsize": 20,
                         "legend.fontsize": 22, "legend.title_fontsize": 16,
                         "pdf.fonttype": 42})
    fig, axes = plt.subplots(3, 4, figsize=(26, 16))
    for i, graph in enumerate(GRAPHS):
        for j, measure in enumerate(METRICS):
            ax = axes[i, j]
            for k, method in enumerate(METHODS):
                values = [metrics[graph, n, method][measure] for n in SIZES]
                ax.plot(SIZES, values, color=COLORS[k], linestyle=("-", "--", "-.", ":")[k],
                        marker=("o", "s", "^", "D")[k], markersize=10, linewidth=3,
                        label=method)
            ax.set_xlabel("$n$")
            ax.set_xticks(SIZES, labels=SIZES)
            ax.set_ylabel(measure)
            if measure != "SHD":
                ax.set_ylim(-0.05, 1.05)
                ax.set_yticks(np.arange(6) / 5, labels=[f"{k / 5:.1f}" for k in range(6)])
            elif graph == "random":
                high = max(metrics[graph, n, m][measure] for n in SIZES for m in METHODS)
                ax.set_yticks(range(0, max(11, 1 + int(high)), 5))
            ax.grid(True, alpha=0.3)
            decorate(ax)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="lower center",
               bbox_to_anchor=(0.5, 0.02), ncol=4, fancybox=False, framealpha=1,
               facecolor="white", edgecolor="white", columnspacing=5)
    fig.tight_layout()
    fig.subplots_adjust(left=0.10, right=0.95, top=0.92, bottom=0.12, wspace=0.20, hspace=0.30)
    for ax, title in zip(axes[:, 0], GRAPHS.values()):
        box = ax.get_position()
        fig.text(box.x0 - 0.048, (box.y0 + box.y1) / 2, title, fontsize=25,
                 rotation=90, fontweight="bold", ha="center", va="center")
    save_figure(fig, output, "line_plot", 90)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, metavar="DIR", default=HERE.parent / "generated" / "simulation",
                        help="Read floss.csv and structure.csv from DIR (default: generated/simulation).")
    parser.add_argument("--output", type=Path, metavar="DIR", default=HERE.parent / "generated" / "simulation",
                        help="Save PDF and PNG figures in DIR (default: generated/simulation).")
    args = parser.parse_args()
    try:
        losses = read_summary(args.input / "floss.csv", structure=False)
        metrics = read_summary(args.input / "structure.csv", structure=True)
    except (OSError, ValueError, TypeError) as error:
        parser.error(str(error))

    args.output.mkdir(parents=True, exist_ok=True)
    plot_coefficients(losses, args.output)
    plot_structure(metrics, args.output)
    print(f"Saved bar_plot and line_plot as PDF and PNG in {args.output.resolve()}")


if __name__ == "__main__":
    main()
