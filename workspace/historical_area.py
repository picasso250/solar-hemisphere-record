"""Compare historical hemispheric area timing. Run at project root, optionally --fetch."""
import argparse
import csv
import hashlib
import io
from collections import defaultdict
from fractions import Fraction

import numpy as np
import pandas as pd
import requests

from hemisphere_timing import BASE, DATA, HERE, plt, quartiles

AREA_URL = "https://solarcyclescience.com/AR_Database/daily_area.txt"
AREA_HASH = "b9169b994a171ad0ec059edbe4e6d399a80539d70047402832fa18c3572c814a"
MINIMA_HASH = "7bf72ae31b9e63e304f7a5f7469f5884b897f5d46ea50cd1409c5a09de573530"
SIDES = ["north", "south"]


def read_input(name, url, fetch, digest, subset=None):
    path = DATA / name
    if path.exists():
        raw = path.read_bytes()
    elif fetch:
        response = requests.get(url, timeout=90)
        response.raise_for_status()
        raw = response.content
    else:
        raise FileNotFoundError(path)
    locked = raw if subset is None else subset(raw)
    if hashlib.sha256(locked).hexdigest() != digest:
        raise ValueError(f"Archive revision differs: {name}")
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(raw)
    return locked


def area_subset(raw):
    return b"\n".join(line for line in raw.splitlines() if line.strip()[:4].isdigit()
                      and 1878 <= int(line.split()[0]) <= 2019) + b"\n"


def minima_subset(raw):
    rows = []
    for line in raw.splitlines():
        fields = line.split(b";")
        if fields[0].strip().isdigit() and 12 <= int(fields[0]) <= 25:
            rows.append(b";".join(str(int(value)).encode("ascii") for value in fields[:3]))
    return b"\n".join(rows) + b"\n"


def exact_months(raw):
    """Independent arithmetic on text values, using exact monthly means."""
    totals = defaultdict(lambda: [0, 0, 0])
    for line in raw.decode("ascii").splitlines():
        year, month, day, full, north, south = line.split()
        if Fraction(full) >= 0:
            row = totals[int(year), int(month)]
            row[0] += 1
            row[1] += Fraction(north)
            row[2] += Fraction(south)
    return totals


def exact_crossing(values, q):
    target = sum(values) * q
    mass = 0
    for i, value in enumerate(values):
        if mass + value >= target:
            return float(i + (target - mass) / value)
        mass += value
    raise ValueError("No crossing")


def analyze(fetch):
    raw = read_input("hathaway/daily_area.txt", AREA_URL, fetch, AREA_HASH, area_subset)
    bounds = read_input("TableCyclesMiMa.csv", BASE + "Cycles/TableCyclesMiMa.csv", fetch,
                        MINIMA_HASH, minima_subset)
    starts = {int(r[0]): pd.Timestamp(int(r[1]), int(r[2]), 1)
              for r in csv.reader(bounds.decode("ascii").splitlines(), delimiter=";")}
    frame = pd.read_csv(io.BytesIO(raw), sep=r"\s+", names=["year","month","day","total",*SIDES])
    frame.index = pd.DatetimeIndex(pd.to_datetime(frame[["year","month","day"]]), name="date")
    assert frame.index.equals(pd.date_range("1878-01-01", "2019-12-31"))
    area = frame[["total", *SIDES]]
    missing = area.eq(-1).all(axis=1)
    assert (area.ge(0).all(axis=1) | missing).all()
    valid = area.loc[~missing]
    np.testing.assert_allclose(valid.north + valid.south, valid.total, rtol=0, atol=1e-9)
    daily = area[SIDES].mask(missing, axis=0)
    means = daily.resample("MS").mean()
    audit = means.join(daily.north.resample("MS").count().rename("valid"))
    audit["calendar"] = audit.index.days_in_month
    filled = daily.interpolate(limit_area="inside")
    audit["unfilled"] = filled.north.isna().resample("MS").sum()
    audit = audit.join(filled.resample("MS").mean().add_suffix("_filled"))
    exact = exact_months(raw)
    coverage, results = [], []
    for cycle in range(12, 25):
        start, stop = starts[cycle], starts[cycle+1]
        block = audit.loc[(audit.index >= start) & (audit.index < stop)].copy()
        assert len(block) == (stop.year-start.year)*12 + stop.month-start.month
        role = ("RGO" if stop <= pd.Timestamp(1977,1,1) else "transition" if start < pd.Timestamp(1977,1,1)
                else "selected" if cycle == 24 else "USAF_NOAA")
        block["cycle"] = cycle
        coverage.append(block)
        meta = dict(cycle=cycle, role=role, start=start.date(), end_exclusive=stop.date(),
                    months=len(block), valid=block.valid.sum(), missing=(block.calendar-block.valid).sum(),
                    min_valid=block.valid.min(), months_under10=(block.valid < 10).sum(),
                    unfilled=block.unfilled.sum())
        for method, cols in [("observed", SIDES), ("interpolated", ["north_filled", "south_filled"])]:
            row = dict(**meta, method=method)
            if block.valid.min() > 0 and (method == "observed" or not row["unfilled"]):
                for j, (side, col) in enumerate(zip(SIDES, cols), start=1):
                    t50, t75 = quartiles(block[col].to_numpy())[1:]
                    if method == "observed":
                        raw_months = [exact[d.year, d.month] for d in block.index]
                        values = [v[j] / v[0] for v in raw_months]
                        ref = [exact_crossing(values, q) for q in (Fraction(1,2), Fraction(3,4))]
                        np.testing.assert_allclose([t50, t75], ref, rtol=0, atol=1e-10)
                    row.update({side + "50": t50, side + "75": t75, side + "_width": t75 - t50})
                row["contrast"] = row["north_width"] - row["south_width"]
                row["absolute"] = abs(row["contrast"])
                row["fraction_cycle"] = row["contrast"] / len(block)
            results.append(row)
    pd.concat(coverage).to_csv(HERE / "historical_area_months.csv")
    out = pd.DataFrame(results)
    out.to_csv(HERE / "historical_area_cycles.csv", index=False)
    observed = out[out.method.eq("observed")]
    fig, ax = plt.subplots(figsize=(8,3.7))
    styles = {"RGO": ("#306787","RGO"), "transition": ("#808080","RGO / USAF transition"),
              "USAF_NOAA": ("#298168","USAF/NOAA"), "selected": ("#b34720","Selected cycle")}
    ax.axhline(0, lw=.8, color="0.4")
    for role, (color, label) in styles.items():
        part = observed[observed.role == role].dropna(subset=["contrast"])
        ax.bar(part.cycle, part.contrast, width=.67, color=color, label=label)
    ax.set(xticks=observed.cycle, xlabel="Solar cycle", ylabel="North minus south (months)",
           title="Time to accumulate 50% to 75% of each hemisphere’s sunspot area")
    ax.spines[["top","right"]].set_visible(False)
    ax.legend(loc="upper left", ncol=2, fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(HERE / "historical_area_contrast.png", dpi=160)
    plt.close(fig)
    print(out[["cycle","method","valid","missing","min_valid","months_under10","unfilled",
               "north_width","south_width","contrast","fraction_cycle"]].round(4).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    analyze(parser.parse_args().fetch)
