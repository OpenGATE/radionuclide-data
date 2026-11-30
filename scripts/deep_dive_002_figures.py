#!/usr/bin/env python3
"""
Figures of the opengate deep dive 002 (radionuclide decay data), in
docs/source/deep_dives/figures/dd_002/ of opengate.

1. run scripts/compare.py -> csv tables in --data (default: a temporary folder)
2. read the csv and the database (python API) -> figures in --out

Usage: python scripts/deep_dive_002_figures.py --out <opengate>/docs/source/deep_dives/figures/dd_002
"""
import argparse
import tempfile
import subprocess
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

RND = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(RND))
import radionuclide_data as rd  # noqa: E402

DATA, FIG = None, None  # set in main
COLOR = {"ensdf": "#257de0", "ddep": "#f47230", "icrp107": "#00b894"}
LABEL = {"ensdf": "ENSDF", "ddep": "DDEP", "icrp107": "ICRP 107"}
INK, INK2, GRID = "#222222", "#666666", "#e4e4e4"
plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.axisbelow": True, "legend.frameon": False, "savefig.dpi": 200,
    "savefig.bbox": "tight",
})

# main lines shown in figure 3: (nuclide, energy keV)
MAIN_LINES = [("Tc-99m", 140.5), ("In-111", 171.3), ("In-111", 245.4), ("I-123", 159.0),
              ("I-131", 364.5), ("I-131", 637.0), ("I-124", 602.7), ("I-124", 1691.0),
              ("Zr-89", 909.2), ("Ga-68", 1077.3), ("Tl-201", 167.4), ("Sm-153", 103.2),
              ("Ho-166", 80.6), ("Re-188", 155.0), ("Re-188", 633.0), ("Lu-177", 113.0),
              ("Lu-177", 208.4), ("Pb-212", 238.6), ("Bi-212", 727.3), ("Ra-223", 154.2),
              ("Ra-223", 269.5), ("Ra-223", 323.9), ("Ac-225", 99.8)]


def save(fig, name):
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / name)
    plt.close(fig)
    print(FIG / name)


def fig_years():
    years = {}
    for db in ["ensdf", "ddep"]:
        y = []
        for n in rd.nuclides(db):
            d = rd.load(n, db)["source"].get("evaluation_date")
            if d:
                y.append(int(d[:4]))
        years[db] = np.array(y)
    fig, axes = plt.subplots(2, 1, figsize=(6.5, 3.6), sharex=True)
    bins = np.arange(1989.5, 2027.5, 1)
    for ax, db in zip(axes, ["ensdf", "ddep"]):
        y = years[db]
        ax.hist(y, bins=bins, color=COLOR[db], rwidth=0.8)
        ax.axvline(2008, color=COLOR["icrp107"], lw=2)
        ax.set_ylabel("nuclides")
        ax.text(0.01, 0.92, f"{LABEL[db]}: {len(y)} nuclides, median {int(np.median(y))}",
                transform=ax.transAxes, va="top")
    axes[1].text(2007.6, axes[1].get_ylim()[1] * 0.72, "ICRP 107 (2008)", color=INK2, va="top", ha="right")
    axes[1].set_xlabel("year of the evaluation (ENSDF: publication cut-off)")
    save(fig, "fig_evaluation_years.png")


def ratios(g, a, b, min_i=0.01):
    s = g[g[f"I_{a}"].notna() & g[f"I_{b}"].notna()]
    s = s[(s[f"I_{a}"] >= min_i) | (s[f"I_{b}"] >= min_i)]
    s = s[(s[f"I_{a}"] > 0) & (s[f"I_{b}"] > 0)]
    return (s[f"I_{a}"] / s[f"I_{b}"]).to_numpy()


def fig_gamma_ratios(g):
    fig, axes = plt.subplots(1, 2, figsize=(6.5, 2.6), sharey=True)
    lo, hi = 0.8, 1.2
    bins = np.linspace(lo, hi, 41)
    for ax, db in zip(axes, ["ddep", "icrp107"]):
        r = ratios(g, db, "ensdf")
        w = np.full(len(r), 100 / len(r))
        ax.hist(np.clip(r, lo + 1e-6, hi - 1e-6), bins=bins, weights=w, color=COLOR[db], rwidth=0.85)
        out = np.mean(np.abs(r - 1) > 0.05) * 100
        ax.set_title(f"{LABEL[db]} / ENSDF ({len(r)} lines)", fontsize=9)
        ax.text(0.03, 0.95, f"|ratio-1| > 5 %:\n{out:.0f} % of the lines", transform=ax.transAxes,
                va="top")
        ax.set_xlabel("intensity ratio (edges: beyond ±20 %)")
    axes[0].set_ylabel("% of the lines")
    save(fig, "fig_gamma_ratios.png")


def fig_main_lines(g):
    rows = []
    for n, e in MAIN_LINES:
        s = g[(g.nuclide == n) & (np.abs(g.energy_keV - e) < 0.5)]
        r = s.loc[s[["I_ensdf", "I_ddep", "I_icrp107"]].max(axis=1).idxmax()]  # the main line
        rows.append((f"{n}  {r.energy_keV:.1f} keV", r.I_ensdf, r.I_ddep, r.I_icrp107))
    fig, ax = plt.subplots(figsize=(6.5, 5.6))
    y = np.arange(len(rows))[::-1]
    ax.axvspan(0.98, 1.02, color="#f2f2f2", zorder=0)
    ax.axvline(1, color=INK2, lw=0.8)
    for k, db, marker, dy in [(2, "ddep", "o", 0.15), (3, "icrp107", "D", -0.15)]:
        x = [r[k] / r[1] if r[1] and r[k] == r[k] else np.nan for r in rows]
        ax.scatter(x, y + dy, s=30, marker=marker, color=COLOR[db], edgecolor="white", linewidth=1,
                   label=f"{LABEL[db]} / ENSDF", zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows])
    ax.set_xlabel("intensity ratio to ENSDF (gray band: ±2 %)")
    ax.grid(axis="y", visible=False)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
    save(fig, "fig_main_lines.png")


def fig_beta_normalisation():
    b = pd.read_csv(DATA / "beta_spectra.csv")
    b = b[b.sum_of_lines > 0]
    b["r"] = b.integral / b.sum_of_lines
    fig, axes = plt.subplots(1, 3, figsize=(6.5, 2.4), sharey=True)
    lo, hi = 0.8, 1.2
    bins = np.linspace(lo, hi, 41)
    for ax, (db, t, title) in zip(axes, [("ensdf", "beta-", "ENSDF beta-"), ("ensdf", "beta+", "ENSDF beta+"),
                                         ("icrp107", None, "ICRP 107 (all)")]):
        s = b[(b.database == db) & ((b.type == t) if t else True)]
        r = s.r.to_numpy()
        ax.hist(np.clip(r, lo + 1e-6, hi - 1e-6), bins=bins, weights=np.full(len(r), 100 / len(r)),
                color=COLOR[db], rwidth=0.85)
        ax.set_title(f"{title} ({len(r)})", fontsize=9)
        ax.text(0.03, 0.95, f"within 1 %:\n{np.mean(np.abs(r - 1) < 0.01) * 100:.0f} %",
                transform=ax.transAxes, va="top")
    axes[1].set_xlabel("spectrum integral / sum of the beta lines (edges: beyond ±20 %)")
    axes[0].set_ylabel("% of the spectra")
    save(fig, "fig_beta_normalisation.png")


def fig_lu177_beta():
    b = pd.read_csv(DATA / "beta_spectra.csv")
    fig, ax = plt.subplots(figsize=(6.5, 2.6))
    for db in ["ensdf", "icrp107"]:
        s = rd.spectrum("Lu-177", "beta-", db)
        mean = b[(b.nuclide == "Lu-177") & (b.database == db)].mean_keV.iloc[0]
        ax.plot(s["energy_keV"], s["dn_de"] * 1000, color=COLOR[db], lw=2,
                label=f"{LABEL[db]} ({len(s['energy_keV'])} points, mean {mean:.1f} keV)")
    ax.set_xlabel("energy (keV)")
    ax.set_ylabel("dN/dE (per MeV per decay)")
    ax.legend(loc="upper right")
    save(fig, "fig_lu177_beta.png")


def main():
    global DATA, FIG
    p = argparse.ArgumentParser()
    p.add_argument("--out", required=True, help="folder of the figures")
    p.add_argument("--data", help="folder of the csv tables (default: temporary)")
    p.add_argument("--no-compare", action="store_true", help="use the csv already in --data")
    args = p.parse_args()
    FIG = Path(args.out)
    with tempfile.TemporaryDirectory() as tmp:
        DATA = Path(args.data or tmp)
        if not args.no_compare:
            subprocess.run([sys.executable, str(RND / "scripts" / "compare.py"), "--out", str(DATA),
                            "--nuclides"], check=True, stdout=subprocess.DEVNULL)
        g = pd.read_csv(DATA / "gamma_lines.csv")
        fig_years()
        fig_gamma_ratios(g)
        fig_main_lines(g)
        fig_beta_normalisation()
        fig_lu177_beta()


if __name__ == "__main__":
    main()
