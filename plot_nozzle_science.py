from pathlib import Path
import logging
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import scienceplots  # noqa: F401
from matplotlib.ticker import AutoMinorLocator, LogLocator, NullFormatter


ROOT = Path(__file__).resolve().parent
DATA_FILE = ROOT / "results" / "nozzle_solution.csv"
OUT_DIR = ROOT / "results" / "scienceplots"


def configure_matplotlib():
    plt.style.use(["science", "ieee", "no-latex"])
    plt.rcParams.update(
        {
            "font.family": "serif",
            "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
            "mathtext.fontset": "stix",
            "figure.dpi": 300,
            "savefig.dpi": 600,
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.015,
            "axes.linewidth": 0.7,
            "axes.labelsize": 8,
            "axes.titlesize": 8,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7,
            "legend.fontsize": 7,
            "lines.linewidth": 1.35,
            "lines.markersize": 3.0,
            "xtick.major.width": 0.7,
            "ytick.major.width": 0.7,
            "xtick.minor.width": 0.5,
            "ytick.minor.width": 0.5,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "xtick.top": True,
            "ytick.right": True,
            "axes.grid": False,
            "legend.frameon": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def style_axis(ax, y_minor=True):
    ax.tick_params(which="both", direction="in", top=True, right=True)
    ax.xaxis.set_minor_locator(AutoMinorLocator())
    if y_minor:
        ax.yaxis.set_minor_locator(AutoMinorLocator())


def save_figure(fig, stem):
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png", "tif"):
        fig.savefig(OUT_DIR / f"{stem}.{ext}")
    plt.close(fig)


def plot_flow_variables(df):
    x = df["x_m"].to_numpy()
    panels = [
        (df["Mach_CFD"], df["Mach_Exact"], r"$M$", "(a) Mach number"),
        (df["p_CFD_kPa"], df["p_Exact_kPa"], r"$p$ (kPa)", "(b) Static pressure"),
        (df["T_CFD_K"], df["T_Exact_K"], r"$T$ (K)", "(c) Static temperature"),
        (df["rho_CFD"], df["rho_Exact"], r"$\rho$ (kg m$^{-3}$)", "(d) Density"),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(7.16, 4.65), constrained_layout=True)
    for ax, (cfd, exact, ylabel, title) in zip(axes.flat, panels):
        ax.plot(x, cfd, color="#0072B2", label="CFD")
        ax.plot(x, exact, color="#D55E00", linestyle="--", dashes=(4, 2), label="Isentropic")
        ax.set_xlabel(r"$x$ (m)")
        ax.set_ylabel(ylabel)
        ax.set_title(title, loc="left")
        ax.set_xlim(x.min(), x.max())
        style_axis(ax)

    axes[0, 0].legend(loc="upper left", handlelength=2.2)
    save_figure(fig, "fig1_flow_variables")


def plot_error_and_conservation(df):
    x = df["x_m"].to_numpy()
    mass = df["MassFlow"].to_numpy()
    mach_err = np.abs(df["Mach_CFD"].to_numpy() - df["Mach_Exact"].to_numpy())
    p_err = np.abs(df["p_CFD_kPa"].to_numpy() - df["p_Exact_kPa"].to_numpy())

    fig, axes = plt.subplots(1, 2, figsize=(7.16, 2.55), constrained_layout=True)

    ax = axes[0]
    ax.plot(x, mass / np.mean(mass), color="#009E73")
    ax.axhline(1.0, color="0.25", linestyle="--", linewidth=0.9)
    ax.set_xlabel(r"$x$ (m)")
    ax.set_ylabel(r"$\dot{m}/\overline{\dot{m}}$")
    ax.set_title("(a) Mass-flow conservation", loc="left")
    ax.set_xlim(x.min(), x.max())
    style_axis(ax)

    ax = axes[1]
    ax.semilogy(x, mach_err, color="#0072B2", label=r"$|M-M_{\rm iso}|$")
    ax.semilogy(x, p_err, color="#D55E00", linestyle="--", dashes=(4, 2), label=r"$|p-p_{\rm iso}|$")
    ax.set_xlabel(r"$x$ (m)")
    ax.set_ylabel("Absolute error")
    ax.set_title("(b) Deviation from isentropic solution", loc="left")
    ax.set_xlim(x.min(), x.max())
    ax.yaxis.set_major_locator(LogLocator(base=10))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10) * 0.1))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.legend(loc="best", handlelength=2.2)
    style_axis(ax, y_minor=False)

    save_figure(fig, "fig2_conservation_error")


def plot_compact_profile(df):
    x = df["x_m"].to_numpy()
    rho0 = df["rho_CFD"].iloc[0]

    fig, ax1 = plt.subplots(figsize=(3.5, 2.45), constrained_layout=True)
    ax2 = ax1.twinx()

    l1 = ax1.plot(x, df["Mach_CFD"], color="#0072B2", label=r"$M$")
    l2 = ax2.plot(x, df["p_CFD_kPa"] / df["p_CFD_kPa"].iloc[0], color="#D55E00", label=r"$p/p_{\rm in}$")
    l3 = ax2.plot(x, df["T_CFD_K"] / df["T_CFD_K"].iloc[0], color="#009E73", linestyle="--", dashes=(4, 2), label=r"$T/T_{\rm in}$")
    l4 = ax2.plot(x, df["rho_CFD"] / rho0, color="#CC79A7", linestyle="-.", label=r"$\rho/\rho_{\rm in}$")

    ax1.set_xlabel(r"$x$ (m)")
    ax1.set_ylabel(r"$M$")
    ax2.set_ylabel("Normalized variables")
    ax1.set_xlim(x.min(), x.max())
    ax1.set_ylim(bottom=0)
    ax2.set_ylim(bottom=0)
    ax1.set_title("(a) Quasi-1D nozzle profile", loc="left")

    for ax in (ax1, ax2):
        style_axis(ax)

    lines = l1 + l2 + l3 + l4
    labels = [line.get_label() for line in lines]
    ax1.legend(lines, labels, loc="center right", handlelength=2.1)

    save_figure(fig, "fig3_compact_profile")


def main():
    logging.getLogger("fontTools.subset").setLevel(logging.ERROR)
    warnings.filterwarnings("ignore", message="meta NOT subset.*")
    configure_matplotlib()
    df = pd.read_csv(DATA_FILE)
    plot_flow_variables(df)
    plot_error_and_conservation(df)
    plot_compact_profile(df)
    print(f"SciencePlots figures saved to: {OUT_DIR}")


if __name__ == "__main__":
    main()
