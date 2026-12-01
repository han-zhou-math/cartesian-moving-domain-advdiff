"""Render the panels for revision Figures 6 and 7."""
import re
import struct
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

study = Path(__file__).resolve().parent
out = study / "figures"
out.mkdir(exist_ok=True)
LEVELS = {64: 0.05, 128: 0.0125, 256: 0.003125, 512: 0.00078125}
C0, SAVE_DT, T = 1.0, 0.05, 3.0
TIMES = (0.5, 1.0, 2.0, 3.0)
PANEL = (2.95, 2.5)
BLACK, BLUE, ORANGE, VERM, SKY = "#000000", "#0072B2", "#E69F00", "#D55E00", "#56B4E9"
NSTYLE = {64: (BLACK, "-"), 128: (ORANGE, "--"), 256: (SKY, "-."), 512: (VERM, ":")}
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm",
    "axes.formatter.use_mathtext": True, "axes.unicode_minus": False, "axes.linewidth": 0.6,
    "lines.linewidth": 1.3, "font.size": 9, "axes.labelsize": 9, "legend.fontsize": 8,
                     "xtick.labelsize": 8, "ytick.labelsize": 8, "pdf.fonttype": 42})


def ddir(n):
    return study / "runs" / f"Data_Manual_{n}"


def read_volume(path, n):
    with open(path, "rb") as f:
        nx, ny = struct.unpack("ii", f.read(8))
        assert (nx, ny) == (n, n)
        u = np.frombuffer(f.read(8 * n * n), dtype=np.float64).reshape((n, n))
        idf = np.frombuffer(f.read(4 * n * n), dtype=np.int32).reshape((n, n))
    return u, idf


def read_iface_values(path):
    with open(path, "rb") as f:
        npts = struct.unpack("i", f.read(4))[0]
        return np.frombuffer(f.read(8 * npts), dtype=np.float64)


def read_iface_coords(path):
    with open(path) as f:
        f.readline()
        return np.loadtxt(f)


def snapshots(n=512):
    dt = LEVELS[n]
    panels = []
    for t in TIMES:
        step = round(t / dt)
        assert np.isclose(step * dt, t)
        merged = np.full((n, n), np.nan)
        for tag, side in (("out", -1), ("in", 1)):
            u, idf = read_volume(ddir(n) / f"u_{tag}_step{step}.bin", n)
            merged[idf == side] = (u + C0)[idf == side]
        assert np.isfinite(merged).all()
        panels.append((t, merged, read_iface_coords(ddir(n) / f"interface_step{step}.txt")))
    vmin = min(p[1].min() for p in panels)
    vmax = max(p[1].max() for p in panels)
    edges = np.linspace(-1.0, 1.0, n + 1)
    fig, axes = plt.subplots(1, 4, figsize=(9.2, 2.45), sharey=True)
    for ax, (t, merged, xy) in zip(axes, panels):
        im = ax.pcolormesh(edges, edges, merged, vmin=vmin, vmax=vmax,
                           cmap="viridis", shading="auto", rasterized=True)
        closed = np.vstack([xy, xy[0]])
        ax.plot(closed[:, 0], closed[:, 1], "w-", lw=1.4, alpha=0.9)
        ax.plot(closed[:, 0], closed[:, 1], "k-", lw=0.6)
        ax.set_aspect("equal")
        ax.set_xticks([-0.5, 0, 0.5])
        ax.set_yticks([-0.5, 0, 0.5])
        ax.set_xlabel("$x$")
        ax.text(0.04, 0.96, f"$t={t:.1f}$", transform=ax.transAxes, va="top",
                fontsize=8, color="white",
                bbox=dict(boxstyle="round", facecolor="black", alpha=0.55, linewidth=0))
    axes[0].set_ylabel("$y$")
    fig.subplots_adjust(left=0.06, right=0.9, bottom=0.17, top=0.97, wspace=0.06)
    cbar = fig.colorbar(im, cax=fig.add_axes([0.915, 0.19, 0.014, 0.76]))
    cbar.set_label("$c_h$")
    fig.savefig(out / "coupled_snapshots.pdf", dpi=300)
    plt.close(fig)
    print(f"snapshots N={n} range {vmin:.4f} {vmax:.4f}")


def gmres():
    fig, ax = plt.subplots(figsize=PANEL)
    summary = []
    for n, dt in LEVELS.items():
        its = [int(x) for x in re.findall(r"iterations:\s+(\d+)", (ddir(n) / "solver.log").read_text())]
        nsteps = round(T / dt)
        assert len(its) == 2 * nsteps, (n, len(its))
        mean = np.array(its, float).reshape(nsteps, 2).mean(axis=1)
        summary.append((n, min(its), float(np.mean(its)), max(its)))
        every = round(SAVE_DT / dt)
        color, style = NSTYLE[n]
        ax.plot(SAVE_DT * np.arange(1, 61), mean[every - 1::every], color=color,
                linestyle=style, linewidth=1.3, label=f"$N={n}$")
    ax.set_xlim(0, T)
    lo = min(s[1] for s in summary)
    hi = max(s[3] for s in summary)
    ax.set_yticks(range(lo, hi + 1))
    ax.set_ylim(lo - 0.4, hi + 2.2)
    ax.set_xlabel("$t$")
    ax.set_ylabel("GMRES iterations")
    ax.legend(frameon=False, ncol=2, loc="upper center", columnspacing=1.0, handlelength=1.8)
    fig.tight_layout(pad=0.4)
    fig.savefig(out / "coupled_gmres.pdf")
    plt.close(fig)
    for s in summary:
        print("gmres N=%d min %d mean %.3f max %d" % s)


def conservation():
    figs = [plt.subplots(figsize=PANEL) for _ in range(2)]
    axes = [f[1] for f in figs]
    for n, dt in LEVELS.items():
        data = np.loadtxt(ddir(n) / "mass_history.csv", delimiter=",", skiprows=1)
        assert data.shape[0] == round(T / dt)
        t, cm, em = data[:, 1], data[:, 2], data[:, 3]
        np.testing.assert_allclose(np.sqrt(np.cumsum(dt * cm ** 2)), em, rtol=1e-6, atol=1e-14)
        every = round(SAVE_DT / dt)
        color, style = NSTYLE[n]
        axes[0].plot(t[every - 1::every], cm[every - 1::every], color=color, linestyle=style, label=f"$N={n}$")
        axes[1].semilogy(t[every - 1::every], em[every - 1::every], color=color, linestyle=style, label=f"$N={n}$")
    axes[0].axhline(0, color="0.5", linewidth=0.5)
    axes[0].set_ylabel("$C_m$")
    axes[1].set_ylabel("$E_{m,2}$")
    for (fig, ax), name in zip(figs, ("coupled_mass_defect.pdf", "coupled_mass_accumulated.pdf")):
        ax.set_xlim(0, T)
        ax.set_xlabel("$t$")
        fig.tight_layout(pad=0.4)
        fig.savefig(out / name)
        plt.close(fig)


if __name__ == "__main__":
    snapshots()
    gmres()
    conservation()
