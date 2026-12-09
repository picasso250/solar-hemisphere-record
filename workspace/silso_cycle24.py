"""Compare cycle 24 with the cycle 23 reference on a common fractional-month axis."""
import argparse
import hashlib
import io

import numpy as np
import pandas as pd
import requests

from hemisphere_timing import BASE, COL, DATA, HERE, date_label, inputs, load, quartiles
from matplotlib import pyplot as plt

# Hashes of the complete 1996-2020 rows, preserving fields and normalizing newlines.
# The archive appends observations each month; additions outside these years are harmless.
HISTORICAL = {
    "SN_m_hem_V2.0.csv": "da5ea250ec6e7ad7e1b5958c7c24cd4cd237573b1956b4b1084ebea23da310b9",
    "SN_d_hem_V2.0.csv": "aa78cfa10ba5d0316fd5d379daeee7b8333725696e2df0aa4a691c6ad8d56684",
}


def series(filename, daily, fetch):
    path = DATA / filename
    if path.exists():
        raw = path.read_bytes()
    elif fetch:
        reply = requests.get(BASE + filename, timeout=90)
        reply.raise_for_status()
        raw = reply.content
    else:
        raise FileNotFoundError(path)
    rows = b"".join(line + b"\n" for line in raw.splitlines() if 1996 <= int(line[:4]) <= 2020)
    if hashlib.sha256(rows).hexdigest() != HISTORICAL[filename]:
        raise ValueError(f"Historical fields changed in {filename}")
    if not path.exists():
        path.write_bytes(raw)
    table = pd.read_csv(io.BytesIO(rows), sep=";", header=None)
    day = table[2] if daily else 1
    dates = pd.to_datetime(dict(year=table[0], month=table[1], day=day))
    start = 4 if daily else 3
    result = table.iloc[:, [start, start+1, start+2, -1]].copy()
    result.columns = ["total", "north", "south", "definitive"]
    result.index = pd.DatetimeIndex(dates, name="date")
    assert result.index.is_unique and result.index.is_monotonic_increasing
    return result


def summary(cycle, method, points):
    north, south = points
    out = dict(cycle=cycle, measure=method)
    for label, values in [("north", north), ("south", south), ("lag", north-south)]:
        out.update({f"{label}{q}": value for q, value in zip([25, 50, 75], values)})
    out.update(width_n=np.ptp(north), width_s=np.ptp(south), width_diff=np.ptp(north)-np.ptp(south))
    return out


def measure(months):
    values = months[["north", "south"]].to_numpy()
    if not np.all(np.isfinite(values) & (values >= 0)) or not np.all(values.sum(axis=0) > 0):
        raise ValueError("Incomplete monthly series")
    return np.array([quartiles(hem) for hem in values.T])


def daily_points(days, start):
    positions = np.array([quartiles(hem) for hem in days[["north", "south"]].to_numpy().T])
    result = np.empty_like(positions)
    for key, value in np.ndenumerate(positions):
        whole = int(value)
        date = days.index[0] + pd.Timedelta(days=whole)
        months = 12*(date.year-start.year) + date.month-start.month
        result[key] = months + (date.day-1 + value-whole) / date.days_in_month
    return result


def plot(months, primary):
    fig, ax = plt.subplots(figsize=(8, 4.3))
    for side, color in [("north", "#085684"), ("south", "#ab461d")]:
        weights = months[side].to_numpy()
        ax.plot(np.arange(len(weights)+1), np.r_[0, weights.cumsum()]/weights.sum(),
                color=color, lw=2, label=side.capitalize())
        ax.scatter([primary[f"{side}{q}"] for q in [25, 50, 75]], [.25,.5,.75],
                   color=color, s=33, zorder=3)
    ticks = [i for i, d in enumerate(months.index) if d.month == 1 and d.year % 2 == 0]
    ax.set(xticks=ticks, xticklabels=[months.index[i].year for i in ticks],
           yticks=[0,.25,.5,.75,1], yticklabels=["0%","25%","50%","75%","100%"],
           xlim=(0,len(months)), xlabel="Calendar year", ylabel="Share of hemisphere’s cycle total",
           title="Cycle 24 cumulative hemispheric sunspot numbers")
    ax.grid(axis="y", alpha=.25)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(HERE / "silso24_cumulative.png", dpi=160)
    plt.close(fig)


def run(fetch):
    first, old, boundaries = load(*inputs(fetch))
    monthly = series("SN_m_hem_V2.0.csv", False, fetch)
    daily = series("SN_d_hem_V2.0.csv", True, fetch)
    results = []
    for cycle in (23, 24):
        a, b = boundaries[cycle], boundaries[cycle+1]
        start, stop = [pd.Timestamp(date_label(v)+"-01") for v in (a,b)]
        months = monthly.reindex(pd.date_range(start, stop, freq="MS", inclusive="left", name="date"))
        assert months.definitive.eq(1).all()
        points = measure(months)
        primary = summary(cycle, "equal_month", points)
        results.append(primary)
        if cycle == 23:
            col = COL["SILSO"]-1
            before = old[a-first:b-first, col:col+2]
            print("23 max monthly differences vs catalogue B (N,S)",
                  np.abs(before-months[["north","south"]].to_numpy()).max(axis=0))
            results.append(summary(23, "catalogue_B", np.array([quartiles(x) for x in before.T])))
            continue
        results.append(summary(24, "calendar_weighted_month",
                               measure(months.mul(months.index.days_in_month, axis=0))))
        days = daily.reindex(pd.date_range(start, stop, inclusive="left", name="date"))
        values = days[["north", "south"]]
        valid = values.ge(0).all(axis=1) & np.isfinite(values).all(axis=1)
        counts = valid.resample("MS").sum()
        audit = months.join(counts.rename("valid_days"))
        audit["calendar_days"] = audit.index.days_in_month
        daily_means = values.where(valid, np.nan, axis=0).resample("MS").mean()
        for side in ("north", "south"):
            audit[f"daily_mean_{side}"] = daily_means[side]
            audit[f"daily_mean_minus_published_{side}"] = daily_means[side]-months[side]
        audit.to_csv(HERE / "silso24_monthly_audit.csv")
        print("Valid daily pairs and definitive records", valid.sum(), days.definitive.eq(1).sum(), "/", len(days))
        if valid.all():
            results.append(summary(24, "daily", daily_points(days, start)))
        windows = []
        for left in range(-6, 7):
            for right in range(-6, 7):
                dates = pd.date_range(start+pd.DateOffset(months=left), stop+pd.DateOffset(months=right),
                                      freq="MS", inclusive="left")
                varied = summary(24, "equal_month", measure(monthly.reindex(dates)))
                windows.append(dict(start_shift=left, end_shift=right, width_diff=varied["width_diff"]))
        window_table = pd.DataFrame(windows)
        window_table.to_csv(HERE / "silso24_boundaries.csv", index=False)
        print("Boundary extrema", window_table.width_diff.agg(["min","max"]).to_dict())
        print("Max absolute daily mean minus published",
              audit.filter(like="minus_published").abs().max().to_dict())
        plot(months, primary)
    out = pd.DataFrame(results)
    out.to_csv(HERE / "silso24_results.csv", index=False)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="restore missing source files")
    run(parser.parse_args().fetch)
