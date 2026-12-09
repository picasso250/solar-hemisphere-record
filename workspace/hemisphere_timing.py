"""Reproduce the cycle-quartile comparison. Run with --fetch to restore inputs."""
import argparse
import calendar
import csv
import hashlib
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import requests

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
BASE = "https://www.sidc.be/SILSO/DATA/"
FILES = {
    "HEMI/Veronig/Catalogue_B.csv": "a2398fb2d85be30088e0bc4813e2b58a118ab62a27fda567cc8272408b488419",
    "Cycles/TableCyclesMiMa.csv": "7dfb1e9debb427193528193a6c45c8505e9fb9662124f057b431b7d09dea5f25",
}
# Zero-based CSV columns including the date column.
COL = {"area": 5, "T06": 9, "SILSO": 13}


def inputs(fetch):
    paths = []
    for relative, digest in FILES.items():
        path = DATA / Path(relative).name
        if fetch and not path.exists():
            response = requests.get(BASE + relative, timeout=45)
            response.raise_for_status()
            if hashlib.sha256(response.content).hexdigest() != digest:
                raise ValueError(f"Archive version changed at {relative}")
            DATA.mkdir(exist_ok=True)
            path.write_bytes(response.content)
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Input hash mismatch: {path}")
        paths.append(path)
    return paths


def ordinal(year, month):
    return 12 * int(year) + int(month) - 1


def date_label(i):
    return f"{i // 12:04d}-{i % 12 + 1:02d}"


def load(catalog, boundary_file):
    with catalog.open() as f:
        records = list(csv.reader(f, delimiter=";"))
    dates = [ordinal(*row[0].split("-")) for row in records]
    assert dates == list(range(dates[0], dates[-1] + 1))
    values = np.array([row[1:] for row in records], dtype=float)
    assert values.shape == (len(dates), 16)
    with boundary_file.open(encoding="latin1") as f:
        rows = list(csv.reader(f, delimiter=";"))[2:]
    starts = {int(row[0]): ordinal(*row[1:3]) for row in rows}
    return dates[0], values, starts


def quartiles(weights):
    cumulative = np.r_[0.0, weights.cumsum()]
    targets = cumulative[-1] * np.array([0.25, 0.5, 0.75])
    # First crossing also handles a plateau that starts exactly at a quartile.
    right = np.searchsorted(cumulative, targets, side="left")
    left = right - 1
    return left + (targets - cumulative[left]) / weights[left]


def save_table(name, rows):
    with (HERE / name).open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def run(fetch):
    first, values, starts = load(*inputs(fetch))
    days = np.array([calendar.monthrange(t // 12, t % 12 + 1)[1]
                     for t in range(first, first + len(values))])

    def sample(method, start, end):
        if start < first or end > first + len(values):
            return None
        col = COL[method] - 1
        block = values[start-first:end-first, col:col+2]
        if np.all(np.isfinite(block) & (block >= 0)) and np.all(block.sum(axis=0) > 0):
            return block
        return None

    selected, coverage = [], []
    for cycle in sorted(starts)[:-1]:
        lo, hi = starts[cycle], starts[cycle+1]
        available = {m: sample(m, lo, hi) is not None for m in COL}
        count = next((m for m in ("SILSO", "T06") if available[m]), None)
        coverage.append(dict(cycle=cycle, start=date_label(lo), end_exclusive=date_label(hi),
                             **available, eligible=bool(count and available["area"])))
        if count and available["area"]:
            selected.append((cycle, lo, hi, count))
    save_table("cycle_coverage.csv", coverage)

    results = []
    fig, axes = plt.subplots(1, len(selected), figsize=(10.6, 3.5), sharey=True, squeeze=False)
    for ax, (cycle, lo, hi, count) in zip(axes[0], selected):
        for method, color, marker in [(count, "#005a86", "o"), ("area", "#b04c13", "s")]:
            block = sample(method, lo, hi)
            north, south = map(quartiles, block.T)
            lags = north - south
            day_n, day_s = map(quartiles, (block * days[lo-first:hi-first, None]).T)
            widths = []
            for start in range(lo-6, lo+7):
                for end in range(hi-6, hi+7):
                    varied = sample(method, start, end)
                    if varied is not None:
                        n, s = map(quartiles, varied.T)
                        widths.append(np.ptp(n) - np.ptp(s))
            results.append(dict(cycle=cycle, method=method, months=hi-lo,
                                lag25=lags[0], lag50=lags[1], lag75=lags[2],
                                north_width=np.ptp(north), south_width=np.ptp(south),
                                width_diff=lags[2]-lags[0], days_diff=np.ptp(day_n)-np.ptp(day_s),
                                boundary_min=min(widths), boundary_max=max(widths), windows=len(widths)))
            ax.plot([25,50,75], lags, marker=marker, color=color,
                    label="Area reconstruction" if method == "area" else "Count series")
        ax.axhline(0, lw=0.7, color="0.45")
        ax.set(xticks=[25,50,75], xlim=(18,82), title=f"Cycle {cycle}")
        ax.spines[["top","right"]].set_visible(False)
    axes[0,0].set_ylabel("North minus south timing (months)")
    fig.supxlabel("Cumulative share of each hemisphere’s activity (%)", y=0.02, fontsize=10)
    fig.legend(*axes[0,0].get_legend_handles_labels(), loc="upper center", ncol=2, frameon=False)
    fig.tight_layout(rect=(0,0.07,1,0.91))
    fig.savefig(HERE / "quartile_lags.png", dpi=180)
    plt.close(fig)
    save_table("cycle_timing.csv", results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    run(parser.parse_args().fetch)
