"""Trace three sunspot-area series across the maximum of solar cycle 19."""
import argparse
import csv
from datetime import datetime, timedelta
from math import pi

import numpy as np
import pandas as pd

from cycle19_stations import daily_pair, plate_metadata
from historical_area import HERE, read_input


def washington(fetch):
    rows = []
    with (HERE / "usno19_inputs.csv").open() as manifest:
        for file in csv.DictReader(manifest):
            name = file["name"]
            raw = read_input("usno/" + name, file["url"], fetch, file["sha256"])
            assert len(raw) == int(file["bytes"])
            if not name.endswith(".FIN"):
                continue
            for line in raw.decode("ascii").splitlines():
                assert len(line) == 78 and line[:4] == name[:4]
                if line[74:] != "USNO":
                    assert line[74:] == "MWIL" and name.startswith("1957")
                    continue
                date = datetime.strptime(line[:8], "%Y%m%d")
                if date.year == 1957:
                    assert not line[44:49].strip() and not line[56:61].strip()
                    fraction = float(line[9:13])
                    assert 0 <= fraction < 1
                    time = date + timedelta(days=fraction)
                    area = int(line[50:55])
                    alternate = area  # No second area unit in this file.
                else:
                    time = datetime.strptime(line[:8] + line[9:15], "%Y%m%d%H%M%S")
                    time += timedelta(hours=5)  # Archive specifies Eastern Standard Time.
                    assert time.date() == date.date()
                    field = line[52:56].strip()
                    area = int(field) if field else np.nan
                    alternate = float(line[44:50]) * (pi / 64800) * 1e6
                rows.append((time, area, alternate, line))
    frame = pd.DataFrame(rows, columns=["time", "area", "alternate", "line"])
    assert (frame.area.dropna() >= 0).all() and (frame.alternate >= 0).all()
    groups = frame.groupby("time")
    complete = groups.area.count() == groups.size()
    plates = groups[["area", "alternate"]].sum().loc[complete]
    plates["dedup"] = frame.drop_duplicates("line").groupby("time").area.sum()
    print("Excluded plates with missing area:", complete.index[~complete].tolist())
    print("Extra identical lines by year:", frame.line.duplicated().groupby(frame.time.dt.year).sum().to_dict())
    return plates.groupby(plates.index.normalize()).mean()


RATIOS = [("kodai", "rgo"), ("usno", "rgo"), ("kodai", "usno")]


def ratios(means):
    sums = means[["kodai", "rgo", "usno"]].sum()
    assert sums.gt(0).all()
    return {a + "_over_" + b: sums[a] / sums[b] for a, b in RATIOS}


def summarize(monthly, sample, years, annual, changes):
    available = monthly[monthly.days > 0]
    grouped = {y: available[available.index.year == y] for y in years}
    months = sorted(set.intersection(*(set(df.index.month) for df in grouped.values())))
    assert len(months) >= 2
    period = f"{years[0]}-{years[-1]}"
    frames = {y: df[df.index.month.isin(months)] for y, df in grouped.items()}
    for year, df in frames.items():
        annual.append(dict(sample=sample, period=period, year=year, months=len(df),
                           days=df.days.sum(), min_days=df.days.min(), **ratios(df)))
    for omitted in [0, *months]:
        endpoints = [ratios(frames[y].loc[frames[y].index.month != omitted]) for y in (years[0], years[-1])]
        first, last = endpoints
        changes.append(dict(sample=sample, period=period, omitted_month=omitted,
                            **{key: last[key] / first[key] for key in first}))


def run(fetch):
    us = washington(fetch)
    pair = daily_pair(fetch).loc["1957":"1959"]
    days = pd.DataFrame({s: pair[s + "_north"] + pair[s + "_south"] for s in ("kodai", "rgo")})
    days = days.join(us, how="inner")
    codes, historical_total = plate_metadata(fetch)
    days = days[codes.reindex(days.index).isin(["G", "H", "C"])]
    agrees = days.rgo == historical_total.reindex(days.index)
    samples = {"primary": (days, "area"), "matched_rgo_total": (days.loc[agrees], "area"),
               "usno_square_deg_from_1958": (days, "alternate"), "usno_dedup": (days, "dedup")}
    monthly_rows, annual, changes = [], [], []
    for sample, (subset, column) in samples.items():
        values = subset[["kodai", "rgo", column]].rename(columns={column: "usno"})
        assert values.notna().all().all() and values.index.is_unique
        grouped = values.resample("MS")
        monthly = grouped.mean().assign(days=grouped.size())
        monthly_rows.append(monthly.assign(sample=sample))
        summarize(monthly, sample, [1957, 1958, 1959], annual, changes)
        summarize(monthly, sample, [1958, 1959], annual, changes)
    pd.concat(monthly_rows).to_csv(HERE / "usno19_months.csv", index_label="month")
    pd.DataFrame(annual).to_csv(HERE / "usno19_years.csv", index=False)
    pd.DataFrame(changes).to_csv(HERE / "usno19_changes.csv", index=False)
    print(pd.DataFrame(annual).round(4).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    run(parser.parse_args().fetch)
