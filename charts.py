"""Step 6: charts.   ./venv/bin/python charts.py -> charts/00_cover.png, 01_kidney_rates.png, 02_kidney_mix.png, 03_berkeley.png, 04_odds.png"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).parent
R = HERE / "results"
INK, DIM, GRID, BG, BLUE, ORANGE, GRAY = "#f2f2f0", "#8a8a87", "#1d1d1d", "#0b0b0b", "#3987e5", "#d95926", "#9a9a96"
plt.rcParams.update({"figure.facecolor": BG, "axes.facecolor": BG, "savefig.facecolor": BG, "text.color": INK,
                     "axes.edgecolor": "#3a3a3a", "axes.labelcolor": DIM, "xtick.color": DIM, "ytick.color": DIM,
                     "axes.grid": True, "axes.axisbelow": True, "grid.color": GRID, "grid.linewidth": 1,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "font.family": ["Helvetica Neue", "Arial", "DejaVu Sans"], "font.size": 11, "axes.titlesize": 13,
                     "axes.titlelocation": "left", "axes.titlepad": 12})


def save(fig, name):
    fig.tight_layout(); fig.savefig(HERE / "charts" / name, dpi=150); plt.close(fig)


def kidney_rates(ax, compact=False):
    r = pd.read_csv(R / "kidney_rates.csv").set_index(["arm", "stratum"])
    cats = [("all", "All 700 patients"), ("small", "Small stones"), ("large", "Large stones")]
    x = np.arange(3)
    for off, arm, color, name in [(-0.2, "A", BLUE, "A: open surgery"), (0.2, "B", ORANGE, "B: keyhole (PCNL)")]:
        d = r.loc[arm].loc[[c for c, _ in cats]]
        ax.bar(x + off, d["rate"], width=0.38, color=color, label=name, yerr=[d["rate"] - d["lo"], d["hi"] - d["rate"]], ecolor=INK, error_kw={"linewidth": 1, "capsize": 3})
        for xi, (_, row) in zip(x + off, d.iterrows()):
            ax.text(xi, 12, f"{row['rate']:.0f}%\n{int(row['success'])}/{int(row['n'])}", ha="center", color="#0b0b0b" if not compact else "#0b0b0b", fontsize=9 if compact else 10)
    ax.set_xticks(x); ax.set_xticklabels([n for _, n in cats]); ax.set_ylim(0, 105); ax.set_ylabel("% of treatments that succeeded"); ax.grid(axis="x", visible=False)
    ax.legend(frameon=False, labelcolor=INK, fontsize=9, loc="upper right", ncol=2)
    ax.set_title("Kidney stones: B is ahead overall, A is ahead within each stone size")


def berkeley(ax):
    r = pd.read_csv(R / "berkeley_rates.csv"); depts = ["A", "B", "C", "D", "E", "F", "all"]
    y = np.arange(len(depts))[::-1]
    for yi, d in zip(y, depts):
        m = r[(r["arm"] == "Male") & (r["stratum"] == d)].iloc[0]; f = r[(r["arm"] == "Female") & (r["stratum"] == d)].iloc[0]
        ax.plot([m["rate"], f["rate"]], [yi, yi], color=DIM, linewidth=2, zorder=1)
        ax.scatter([m["rate"]], [yi], color=BLUE, s=70, zorder=3, label="men" if d == "A" else None)
        ax.scatter([f["rate"]], [yi], color=ORANGE, s=70, zorder=3, label="women" if d == "A" else None)
        ax.text(88, yi, f"{int(f['n'])} women, {int(m['n'])} men", va="center", color=DIM, fontsize=9)
    ax.set_yticks(y); ax.set_yticklabels([f"Dept {d}" if d != "all" else "All six" for d in depts]); ax.set_xlim(0, 112); ax.set_xticks(range(0, 101, 20))
    ax.set_xlabel("% of applicants admitted"); ax.grid(axis="y", visible=False); ax.legend(frameon=False, labelcolor=INK, fontsize=9, loc="upper left")
    ax.set_title("Berkeley 1973: men admitted more often overall, women in four of six departments")


def main():
    (HERE / "charts").mkdir(exist_ok=True)
    fig, (a, b) = plt.subplots(1, 2, figsize=(14, 8), gridspec_kw={"width_ratios": [1, 1.1]})
    kidney_rates(a, compact=True); berkeley(b)
    a.set_title("Kidney stones: B ahead overall, A ahead in each size", fontsize=15); b.set_title("Berkeley 1973: men ahead overall, women in 4 of 6 departments", fontsize=15)
    fig.suptitle("Simpson's paradox in two real datasets: the overall answer reverses inside the groups", x=0.01, ha="left", fontsize=20, color=INK, y=0.98)
    fig.tight_layout(rect=(0, 0, 1, 0.94)); fig.savefig(HERE / "charts" / "00_cover.png", dpi=100); plt.close(fig)

    fig, ax = plt.subplots(figsize=(10, 3.8)); kidney_rates(ax); save(fig, "01_kidney_rates.png")

    m = pd.read_csv(R / "kidney_mix.csv"); fig, ax = plt.subplots(figsize=(10, 3.2))
    for yi, arm, name in [(1, "A", "A: open surgery (350 patients)"), (0, "B", "B: keyhole, PCNL (350 patients)")]:
        d = m[m["arm"] == arm].set_index("stratum")
        ax.barh(yi, d.loc["small", "share_pct"], color=BLUE, height=0.55, label="small stones" if arm == "A" else None)
        ax.barh(yi, d.loc["large", "share_pct"], left=d.loc["small", "share_pct"], color=GRAY, height=0.55, label="large stones" if arm == "A" else None)
        ax.text(d.loc["small", "share_pct"] / 2, yi, f"{d.loc['small', 'share_pct']:.0f}% small", ha="center", va="center", color=BG, fontsize=11)
        ax.text(d.loc["small", "share_pct"] + d.loc["large", "share_pct"] / 2, yi, f"{d.loc['large', 'share_pct']:.0f}% large", ha="center", va="center", color=BG, fontsize=11)
    ax.set_yticks([1, 0]); ax.set_yticklabels(["A: open surgery", "B: keyhole (PCNL)"]); ax.set_xlim(0, 100); ax.set_xlabel("% of the treatment's patients"); ax.grid(axis="y", visible=False)
    rates = m.drop_duplicates("stratum").set_index("stratum")["stratum_rate_pct"]
    ax.set_title(f"Why: A got mostly large stones, which succeed less often ({rates['large']:.0f}% against {rates['small']:.0f}% for small)")
    save(fig, "02_kidney_mix.png")

    fig, ax = plt.subplots(figsize=(10, 4.2)); berkeley(ax); save(fig, "03_berkeley.png")

    k, bk = json.load(open(R / "kidney_tests.json")), json.load(open(R / "berkeley_tests.json"))
    rows = [("Kidney stones, crude (A vs B)", k["crude_or"], k["crude_or_lo"], k["crude_or_hi"], ORANGE),
            ("Kidney stones, within stone size", k["mh_or"], k["mh_or_lo"], k["mh_or_hi"], BLUE),
            ("Berkeley, crude (men vs women)", bk["crude_or"], bk["crude_or_lo"], bk["crude_or_hi"], ORANGE),
            ("Berkeley, within department", bk["mh_or"], bk["mh_or_lo"], bk["mh_or_hi"], BLUE)]
    fig, ax = plt.subplots(figsize=(10, 3.8)); y = np.arange(4)[::-1]
    for yi, (name, o, lo, hi, c) in zip(y, rows):
        ax.plot([lo, hi], [yi, yi], color=c, linewidth=3); ax.scatter([o], [yi], color=c, s=80, zorder=3)
        ax.text(hi * 1.06, yi, f"{o:.2f} ({lo:.2f} to {hi:.2f})", va="center", color=INK, fontsize=10)
    ax.axvline(1, color=DIM, linestyle="--", linewidth=1); ax.set_xscale("log"); ax.minorticks_off(); ax.set_xlim(0.4, 8); ax.set_xticks([0.5, 1, 2, 4]); ax.set_xticklabels(["0.5", "1", "2", "4"])
    ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows]); ax.set_ylim(-0.6, 3.6); ax.grid(axis="y", visible=False)
    ax.set_xlabel("odds ratio for success (log scale); above 1 favours treatment A, or men"); ax.set_title("Crude and adjusted odds ratios point opposite ways (orange: crude, blue: within groups)")
    save(fig, "04_odds.png")


if __name__ == "__main__":
    main()
