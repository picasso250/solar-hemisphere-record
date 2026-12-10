"""Compare matched sunspot areas at common plate-quality and exposure-lag weights."""
import argparse

import numpy as np
import pandas as pd

from kodai_rgo import HERE, table
from region19 import files


def observations(fetch):
    rows = pd.read_csv(HERE / "reclock19_regions.csv", parse_dates=["date"])
    matched = rows.query(
        "1958 <= year <= 1959 and hours == 5.5 and kodai > 0 and us > 0 and "
        "us_single and us_big >= 0.5 * us and separation <= 2"
    )[["year", "date", "gid", "big8", "us_big"]].copy()
    assert not matched.duplicated(["date", "gid"]).any()
    assert matched.groupby("year").size().tolist() == [63, 21]

    plates = set()
    for name, raw in files("usno19_inputs.csv", "usno", fetch):
        if name not in ("1958USNO.FIN", "1959USNO.FIN"):
            continue
        for line in raw.decode("ascii").splitlines():
            if line[74:] == "USNO":
                plates.add((line[:15], line[16:25].strip()))
    us = pd.DataFrame(sorted(plates), columns=["est", "label"])
    us["us_ut"] = pd.to_datetime(us.est, format="%Y%m%d %H%M%S") + pd.Timedelta(hours=5)
    us["date"] = us.us_ut.dt.normalize()
    us = us.loc[us.date.isin(matched.date)]
    start, stop = pd.Timestamp("1958-01-01"), pd.Timestamp("1960-01-01")
    clocks = pd.concat([table(name, fetch, start, stop).time for name in ("wlarea", "spotless")])
    ko = clocks.drop_duplicates().to_frame("stamp")
    ko["date"] = ko.stamp.dt.normalize()
    ko = ko.loc[ko.date.isin(matched.date)].copy()
    rounded = ko.stamp.dt.round("min")
    assert (rounded - ko.stamp).abs().max() <= pd.Timedelta(seconds=1)
    ko["ko_ut"] = rounded - pd.Timedelta(hours=5.5)
    matched = matched.merge(us[["date", "us_ut", "label"]], how="left", validate="many_to_one")
    matched = matched.merge(ko[["date", "ko_ut"]], how="left", validate="many_to_one")
    assert not matched.isna().any().any()
    quality = {"POOR": "poor_fair", "FAIR": "poor_fair", "GOOD": "good_plus",
               "VERY GOOD": "good_plus", "EXCELLENT": "good_plus"}
    matched["quality"] = matched.label.map(quality)
    assert matched.quality.notna().all()
    matched["lag_hours"] = (matched.us_ut - matched.ko_ut).dt.total_seconds() / 3600
    assert matched.lag_hours.between(0, 24, inclusive="neither").all()
    matched["lag"] = np.where(matched.lag_hours < 12, "lt12", "ge12")
    matched["joint"] = matched.quality + "_" + matched.lag
    return matched


def standardize(rows, scheme):
    cells = rows.groupby(["year", scheme]).agg(
        group_days=("gid", "size"), dates=("date", "nunique"), groups=("gid", "nunique"),
        indian=("big8", "sum"), washington=("us_big", "sum")
    ).rename_axis(["year", "cell"]).reset_index()
    cells["ratio"] = cells.indian / cells.washington
    cells["share"] = cells.washington / cells.groupby("year").washington.transform("sum")
    shares = cells.pivot(index="cell", columns="year", values="share")
    ratios = cells.pivot(index="cell", columns="year", values="ratio")
    assert not shares.isna().any().any() and (shares > 0).all().all()
    reference = shares.mean(axis=1)
    cells["weight"] = cells.cell.map(reference)
    crude = (ratios * shares).sum()
    adjusted = ratios.T @ reference
    within = adjusted[1959] - adjusted[1958]
    composition = (shares[1959] - shares[1958]) @ ratios.mean(axis=1)
    np.testing.assert_allclose(crude[1959] - crude[1958], within + composition)
    summary = dict(scheme=scheme, crude_1958=crude[1958], crude_1959=crude[1959],
                   common_1958=adjusted[1958], common_1959=adjusted[1959],
                   crude_change=crude[1959]-crude[1958], within=within, composition=composition)
    return cells.assign(scheme=scheme), summary, reference, adjusted


def omissions(rows, reference, adjusted):
    records = []
    for year, block in rows.groupby("year"):
        for unit in ("date", "gid"):
            for key in sorted(block[unit].unique()):
                keep = block.loc[block[unit] != key]
                sums = keep.groupby("joint")[["big8", "us_big"]].sum().reindex(reference.index)
                ratio = (sums.big8 / sums.us_big) @ reference
                difference = ratio - adjusted[1958] if year == 1959 else adjusted[1959] - ratio
                records.append(dict(year=year, unit=unit, omitted=str(key).split(" ")[0],
                                    remaining=len(keep), empty_cells=sums.big8.isna().sum(),
                                    common_ratio=ratio, change_1959_minus_1958=difference))
    return pd.DataFrame(records)


def run(fetch):
    rows = observations(fetch)
    cells, contrasts = [], []
    for scheme in ("quality", "lag", "joint"):
        counts, summary, reference, adjusted = standardize(rows, scheme)
        cells.append(counts)
        contrasts.append(summary)
        if scheme == "joint":
            sensitivity = omissions(rows, reference, adjusted)
    for name, frame in [("observations", rows), ("cells", pd.concat(cells)),
                        ("contrasts", pd.DataFrame(contrasts)), ("omissions", sensitivity)]:
        frame.to_csv(HERE / f"quality19_{name}.csv", index=False, lineterminator="\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    run(parser.parse_args().fetch)
