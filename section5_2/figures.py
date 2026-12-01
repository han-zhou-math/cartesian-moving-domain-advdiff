"""Render the panels for revision Figures 2 through 5."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from field_io import read_eulerian_field

campaign = Path(__file__).resolve().parent
out = campaign / "figures"
out.mkdir(exist_ok=True)
data = campaign / "results"

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm",
    "axes.formatter.use_mathtext": True, "axes.unicode_minus": False, "axes.linewidth": 0.6,
    "lines.linewidth": 1.3, 
    "font.size": 9, "axes.labelsize": 9, "legend.fontsize": 8,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "pdf.fonttype": 42,
})
# Okabe-Ito palette (color-blind safe).
BLUE, VERM, ORANGE, SKY, PURPLE, BLACK = (
    "#0072B2", "#D55E00", "#E69F00", "#56B4E9", "#CC79A7", "#000000")
TITLES = {"circle": "Circular interface (interior)",
          "star": "Star-shaped interface (exterior)"}


def snapshots():
    """One row of four snapshots per case, N = 256."""
    grid, times = 256, (0.2, 0.8, 1.4, 2.0)
    cases = (("circle", "fixCircleIn", 1, ""), ("star", "fixStarOut", -1, "frun_"))
    for shape, suite, side, prefix in cases:
        run = campaign / "runs" / shape / f"N{grid}"
        meta = json.loads((run / "timing.json").read_text())
        assert meta["complete"] and meta["N"] == grid
        dt = meta["dt"]
        panels = []
        for t in times:
            step = round(t / dt)
            assert np.isclose(step * dt, t)
            field, tag = read_eulerian_field(
                run / f"{prefix}eulerian_field_{step:04d}.bin")
            xy = np.loadtxt(run / f"{prefix}interface_data_{step:04d}.dat",
                            usecols=(0, 1))
            assert field.shape == (grid, grid)
            panels.append((t, np.ma.masked_where(tag != side, field), xy))
        vmax = max(float(np.abs(p[1]).max()) for p in panels)
        fig, axes = plt.subplots(1, 4, figsize=(9.2, 2.45), sharey=True)
        for ax, (t, masked, xy) in zip(axes, panels):
            im = ax.imshow(masked, extent=[-1, 1, -1, 1], origin="lower",
                           cmap="viridis", vmin=-vmax, vmax=vmax)
            closed = np.vstack([xy, xy[0]])
            ax.plot(closed[:, 0], closed[:, 1], "w-", lw=1.4, alpha=0.9)
            ax.plot(closed[:, 0], closed[:, 1], "k-", lw=0.6)
            ax.set_aspect("equal")
            ax.set_xticks([-0.5, 0, 0.5])
            ax.set_yticks([-0.5, 0, 0.5])
            ax.set_xlabel("$x$")
            ax.text(0.04, 0.96, f"$t={t:.1f}$", transform=ax.transAxes,
                    va="top", fontsize=8, color="white",
                    bbox=dict(boxstyle="round", facecolor="black", alpha=0.55,
                              linewidth=0))
        axes[0].set_ylabel("$y$")
        fig.subplots_adjust(left=0.06, right=0.9, bottom=0.17, top=0.97,
                            wspace=0.06)
        cbar = fig.colorbar(im, cax=fig.add_axes([0.915, 0.19, 0.014, 0.76]))
        cbar.set_label("$c_h$")
        fig.savefig(out / f"{shape}_snapshots.pdf", dpi=300)
        plt.close(fig)


def read_summary():
    rows = {}
    with (data / "case_summary.csv").open() as stream:
        for r in csv.DictReader(stream):
            rows.setdefault(r["shape"], []).append(
                (float(r["physical_h"]), float(r["sampled_bulk"]),
                 float(r["sampled_trace"])))
    return {k: np.array(sorted(v)) for k, v in rows.items()}


def convergence():
    summary = read_summary()
    report = []
    for shape in ("circle", "star"):
        h, bulk, trace = summary[shape].T
        assert len(h) == 5
        fig, ax = plt.subplots(figsize=(4.4, 3.3))
        for err, color, marker, style, name in (
                (bulk, BLUE, "o", "-", r"$E_{\Omega,\infty}$"),
                (trace, VERM, "s", "--", r"$E_{\Gamma,\infty}$")):
            order = np.polyfit(np.log(h), np.log(err), 1)[0]
            report.append((shape, name, order))
            ax.loglog(h, err, style, color=color, marker=marker, markersize=5,
                      linewidth=1.3,
                      markerfacecolor="none" if marker == "s" else color,
                      label=f"{name} (order {order:.2f})")
        ax.loglog(h, bulk[0] * (h / h[0]) ** 2 * 0.45, ":", color="0.4",
                  linewidth=1.0, label=r"$O(h^2)$")
        ax.set_xlabel("$h$")
        ax.set_ylabel(r"$\ell^\infty$ error")
        ax.legend(loc="upper left", frameon=False)
        fig.tight_layout(pad=0.4)
        fig.savefig(out / f"{shape}_error.pdf")
        plt.close(fig)
    return report


def gmres():
    series = {}
    with (data / "every_step.csv").open() as stream:
        for r in csv.DictReader(stream):
            series.setdefault((r["shape"], int(r["N"])), []).append(
                (float(r["time"]), int(r["gmres_iterations"])))
    colors = {64: BLACK, 128: ORANGE, 256: SKY, 512: VERM, 1024: BLUE}
    styles = {64: "-", 128: "--", 256: "-.", 512: ":", 1024: "-"}
    report = []
    for shape in ("circle", "star"):
        fig, ax = plt.subplots(figsize=(4.4, 3.3))
        lo, hi = 99, 0
        for n in (64, 128, 256, 512, 1024):
            t, its = np.array(series[(shape, n)]).T
            lo, hi = min(lo, int(its.min())), max(hi, int(its.max()))
            report.append((shape, n, int(its.min()), float(its.mean()), int(its.max())))
            ax.step(t, its, where="post", color=colors[n], linestyle=styles[n],
                    linewidth=1.6 if n == 1024 else 1.1, label=f"$N={n}$")
        ax.set_yticks(range(lo, hi + 1))
        ax.set_ylim(lo - 0.4, hi + 1.9)
        ax.set_xlim(0, 2)
        ax.set_xlabel("$t$")
        ax.set_ylabel("GMRES iterations")
        ax.legend(loc="upper center", ncol=3, frameon=False)
        fig.tight_layout(pad=0.4)
        fig.savefig(out / f"{shape}_gmres.pdf")
        plt.close(fig)
    return report


if __name__ == "__main__":
    snapshots()
    with (out / "figures_summary.txt").open("w") as stream:
        for row in convergence():
            print("order", *row, file=stream)
        for row in gmres():
            print("gmres", *row, file=stream)
    print((out / "figures_summary.txt").read_text())
