# SPDX-License-Identifier: GPL-3.0-or-later
"""Plot the archived eight-thread CPU searches. No alignment or scoring step."""
import csv
import json
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator

ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / "public"


def read_tsv(relative):
    with (PUBLIC / relative).open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def observations():
    comparison = json.loads((PUBLIC / "comparison.json").read_text())
    extra = comparison["comparison_20270102"]
    scope = comparison["scope_accuracy"]
    reference = next(r for r in read_tsv("cpu/summary.tsv")
                     if r["dataset"] == "scope" and r["threads"] == "8")
    times = {r["arm"]: r for r in read_tsv("remote/times.tsv") if r["case"] == "scope"}
    scores = json.loads((PUBLIC / "cpu/accuracy_8t.json").read_text())

    # name, elapsed seconds, remote AUC1, timing replicates, label offsets (pt)
    yield ("DIAMOND default", float(reference["D_seconds_med"]),
           scope["diamond"]["remote_auc1"], 6, 6, 0)
    for name, code, arm, dx, dy in [
        ("CULET standard", "std", "C", 0, 11),
        ("CULET remote", "remote", "F", 6, 0),
        ("DIAMOND ultra-sensitive", "ultra", "U", -6, -1),
        ("PARALLAX CPU fast", "parallax", "P", -6, 1),
    ]:
        yield (name, float(times[arm]["median_s"]), scope[code]["remote_auc1"],
               int(times[arm]["n"]), dx, dy)
    yield ("DIAMOND sensitive", comparison["scope_sensitive"]["DIAMOND"]["seconds"],
           scores["S"]["remote_auc1"], 1, 6, 0)
    for label, code in [("diamond-fast default", "fast"), ("diamond-fast sensitive", "sensitive")]:
        yield (label, extra["scope-" + code]["seconds"], scope[code]["remote_auc1"], 1, -6, 0)


def main():
    mpl.rcParams.update({
        "font.family": "Arial", "font.size": 7.5, "axes.linewidth": 0.65,
        "pdf.fonttype": 42, "ps.fonttype": 42, "text.usetex": False,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": False, "figure.facecolor": "white", "axes.facecolor": "white",
    })
    fig, ax = plt.subplots(figsize=(154 / 25.4, 75 / 25.4))
    fig.subplots_adjust(left=0.105, right=0.975, top=0.96, bottom=0.18)
    ax.set_xscale("log")
    ax.set_xlim(0.235, 10.5)
    ax.set_xticks([0.25, 0.5, 1, 2, 4, 8], ["0.25", "0.5", "1", "2", "4", "8"])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_ylim(0.012, 0.178)
    ax.set_yticks([0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.14, 0.16])
    ax.tick_params(length=2.8, width=0.65, pad=3)
    ax.set_xlabel("Elapsed time (seconds, log scale)", labelpad=5)
    ax.set_ylabel("Remote AUC1", labelpad=5)
    groups = {}
    for name, x, y, n, dx, dy in observations():
        repeated = n > 1
        point = ax.scatter([x], [y], s=27, marker="o" if repeated else "D",
                           color="#4393C3" if repeated else "#E69F60", edgecolors="none")
        groups[repeated] = point
        ax.annotate(name, (x, y), xytext=(dx, dy), textcoords="offset points",
                    va="center", ha="right" if dx < 0 else ("center" if dx == 0 else "left"))
    ax.legend([groups[True], groups[False]], ["Median of 3–6 runs", "Single run"],
              loc="lower right", frameon=False, handlelength=1, borderaxespad=0.55)
    folder = ROOT / "figures"
    folder.mkdir(exist_ok=True)
    fig.savefig(folder / "scope.pdf", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(folder / "scope.png", dpi=250)
    plt.close(fig)


if __name__ == "__main__":
    main()
