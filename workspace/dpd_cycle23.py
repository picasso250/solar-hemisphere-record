"""Measure hemispheric timing from archived DPD group records for cycle 23."""
import argparse
import csv
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
import requests

from hemisphere_timing import quartiles
from matplotlib import pyplot as plt

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data" / "dpd"
DATES = pd.date_range("1996-08-01", "2008-11-30", name="date")
MEASURES = ["area_n", "area_s", "groups_n", "groups_s"]


def inputs(fetch):
    DATA.mkdir(exist_ok=True, parents=True)
    with (HERE / "dpd_inputs.csv").open() as f:
        for row in csv.DictReader(f):
            path = DATA / row["filename"]
            if fetch and not path.exists():
                response = requests.get(row["url"], timeout=90)
                response.raise_for_status()
                if hashlib.sha256(response.content).hexdigest() != row["sha256"]:
                    raise ValueError(f"Remote hash mismatch: {path.name}")
                path.write_bytes(response.content)
            if hashlib.sha256(path.read_bytes()).hexdigest() != row["sha256"]:
                raise ValueError(f"Local hash mismatch: {path.name}")
            if path.suffix == ".txt":
                yield path


def exposures(paths):
    rows = []
    for path in paths:
        with path.open(encoding="ascii") as f:
            for line in f:
                kind = line[:1]
                if kind == "d":
                    stamp = line[2:21]
                    row = dict(date=stamp[:10].replace(" ", "-"), station=line[22:26],
                               disk=int(line[53:58]), **dict.fromkeys(MEASURES, 0.0))
                    rows.append(row)
                if kind != "g":
                    continue
                assert line[2:21] == stamp
                area, lat = int(line[53:58]), float(line[59:65])
                assert area >= 0
                if lat == 999999:
                    assert area == 0
                    continue  # Intermittent group with no position.
                assert -90 <= lat <= 90
                north = 0.5 if lat == 0 else float(lat > 0)
                row["area_n"] += north * area
                row["area_s"] += (1 - north) * area
                row["groups_n"] += north
                row["groups_s"] += 1 - north
    frame = pd.DataFrame(rows)
    frame["date"] = pd.to_datetime(frame["date"])
    return frame.loc[frame.date.isin(DATES)].copy()


def daily(frame, include_mismatch=False):
    matched = frame.disk == frame.area_n + frame.area_s
    mask = frame.station.ne("NNNN")
    if not include_mismatch:
        mask &= matched
    groups = frame[mask].groupby("date")
    assert groups.station.nunique().eq(1).all()
    result = groups[MEASURES].mean().reindex(DATES)
    result["station"] = groups.station.first()
    result["exposures"] = groups.size().reindex(DATES, fill_value=0)
    result["status"] = np.where(result.exposures > 0, "valid", "no_record")
    result.loc[frame.loc[frame.station.eq("NNNN"), "date"], "status"] = "unknown_station"
    if not include_mismatch:
        result.loc[frame.loc[~matched, "date"], "status"] = "disk_mismatch"
    return result


def run(fetch):
    frame = exposures(inputs(fetch))
    all_days = daily(frame)
    all_days.to_csv(HERE / "dpd23_daily.csv")
    monthly_rows, summaries = [], []
    samples = {
        "all": all_days,
        "DEBR_GYUL": all_days.where(all_days.station.isin(["DEBR", "GYUL"])),
        "DEBR_GYUL_SOHO": all_days.where(all_days.station.isin(["DEBR", "GYUL", "SOHO"])),
        "include_disk_mismatch": daily(frame, include_mismatch=True),
    }
    for label, days in samples.items():
        grouped = days[MEASURES].resample("MS")
        months = grouped.mean()
        months["days_used"] = days.area_n.resample("MS").count()
        months["calendar_days"] = months.index.days_in_month
        months["sample"] = label
        monthly_rows.append(months)
        for measure in ("area", "groups"):
            block = months[[measure + "_n", measure + "_s"]].to_numpy()
            empty = np.isnan(block[:, 0])
            if empty.any():
                # Only interpolate internal gaps and explicitly mark model-dependent results.
                block = pd.DataFrame(block).interpolate(limit_area="inside").to_numpy()
            if not np.isfinite(block).all():
                continue
            for weighting in ("equal_month", "calendar_days"):
                masses = block if weighting == "equal_month" else block * months.calendar_days.to_numpy()[:, None]
                n, s = map(quartiles, masses.T)
                lag = n - s
                summaries.append(dict(sample=label, measure=measure, weighting=weighting,
                                      days=int(months.days_used.sum()), interpolated_months=int(empty.sum()),
                                      lag25=lag[0], lag50=lag[1], lag75=lag[2],
                                      width_n=np.ptp(n), width_s=np.ptp(s), width_diff=lag[2]-lag[0]))
    pd.concat(monthly_rows).to_csv(HERE / "dpd23_monthly.csv")
    plot_cumulative(monthly_rows[0])
    summary = pd.DataFrame(summaries)
    summary.to_csv(HERE / "dpd23_results.csv", index=False)
    print(summary.round(3).to_string(index=False))
    print(all_days.status.value_counts().to_string())


def plot_cumulative(months):
    fig, ax = plt.subplots(figsize=(8, 4))
    for column, label, color in [("area_n", "North", "#075684"), ("area_s", "South", "#a34416")]:
        weights = months[column].to_numpy()
        profile = np.r_[0.0, weights.cumsum()] / weights.sum()
        ax.plot(range(len(profile)), profile, color=color, label=label)
        ax.scatter(quartiles(weights), [0.25, 0.5, 0.75], s=28, color=color, zorder=3)
    ticks = [i for i, day in enumerate(months.index) if day.month == 1 and day.year % 2 == 0]
    ax.set(xticks=ticks, xticklabels=[months.index[i].year for i in ticks],
           yticks=[0, .25, .5, .75, 1], yticklabels=["0%", "25%", "50%", "75%", "100%"],
           ylabel="Cumulative share of hemisphere’s spot area", xlabel="Calendar year",
           xlim=(0, len(months)), title="Solar cycle 23  ·  Debrecen Photoheliographic Data")
    ax.grid(axis="y", alpha=0.25)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(HERE / "dpd23_cumulative.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    run(parser.parse_args().fetch)
