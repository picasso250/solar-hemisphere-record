"""Trace the cycle 19 cross-catalogue timing discrepancy on paired dates."""
import argparse
import csv
from collections import defaultdict
from io import BytesIO

import numpy as np
import pandas as pd

from historical_area import AREA_HASH, AREA_URL, HERE, SIDES, area_subset, read_input
from hemisphere_timing import plt
from kodai_rgo import kodai, measure

# SILSO minimum months, identical to the locked cycle 19 window in round 008.
START, STOP = pd.Timestamp("1954-04-01"), pd.Timestamp("1964-10-01")
DAYS = pd.date_range(START, STOP, inclusive="left")
MONTHS = pd.date_range(START, STOP, freq="MS", inclusive="left")
SOURCES = ["kodai", "rgo"]


def plate_metadata(fetch):
    by_date = defaultdict(set)
    totals = defaultdict(set)
    with (HERE / "gpr19_inputs.csv").open() as manifest:
        for row in csv.DictReader(manifest):
            year = int(row["year"])
            raw = read_input("gpr_stations/" + row["name"], row["url"], fetch, row["sha256"])
            assert len(raw) == int(row["bytes"])
            for line in raw.decode("ascii").splitlines():
                if not line.strip():
                    continue
                assert int(line[:4]) == year
                if year < 1956:
                    offset = int(float(line[9:16]))
                    date = pd.Timestamp(year, 1, 1) + pd.Timedelta(days=offset)
                    assert date.month == int(line[4:6])
                    code = line[7]
                    if line[64:65] == "(":
                        totals[date].add(int(line[65:71]))
                else:
                    date = pd.Timestamp(year, int(line[4:6]), int(line[6:8]))
                    code = line[9]
                    totals[date].add(int(line[51:56]))
                by_date[date].add(code)
    codes = pd.Series({d: next(iter(s)) if len(s) == 1 else "conflict"
                       for d, s in by_date.items()}).reindex(DAYS).fillna("absent")
    area = pd.Series({d: next(iter(s)) for d, s in totals.items() if len(s) == 1})
    return codes, area


def daily_pair(fetch):
    raw = read_input("hathaway/daily_area.txt", AREA_URL, fetch, AREA_HASH, area_subset)
    rgo = pd.read_csv(BytesIO(raw), sep=r"\s+", names=["year","month","day","total",*SIDES])
    rgo.index = pd.to_datetime(rgo[["year", "month", "day"]])
    rgo = rgo.loc[DAYS]
    assert rgo.index.equals(DAYS) and rgo[SIDES].ge(0).all().all()
    np.testing.assert_allclose(rgo.north + rgo.south, rgo.total)
    spots = kodai(fetch, START, STOP).filter(like="kodai_")
    return spots.join(rgo[SIDES].add_prefix("rgo_"), how="inner").sort_index()


def analyze(fetch):
    days = daily_pair(fetch)
    codes, archive_total = plate_metadata(fetch)
    station = codes.loc[days.index]
    total_difference = (archive_total.reindex(days.index) - days.rgo_north - days.rgo_south).abs()
    masks = {"common": station.notna(), "drop_K_only": station.ne("K"),
             "confirmed_GHC": station.isin(["G", "H", "C"]),
             "GHC_equal_total": station.isin(["G", "H", "C"]) & total_difference.eq(0)}
    counts = pd.crosstab(days.index.to_period("M"), station)
    counts.index = counts.index.to_timestamp()
    counts.add_prefix("code_").to_csv(HERE / "cycle19_plate_counts.csv", index_label="month")
    monthly, annual, results = [], [], []
    fig, ax = plt.subplots(figsize=(8, 3.6))
    for sample, mask in masks.items():
        selected = days.loc[mask]
        n = selected.resample("MS").size().reindex(MONTHS, fill_value=0)
        m = selected.resample("MS").mean().reindex(MONTHS)
        eligible = n.min() > 0 and (n >= 10).mean() >= .90
        block = m.assign(days=n, sample=sample)
        if eligible:
            cumulative = m.cumsum() / m.sum()
            for side in SIDES:
                gap = 100 * (cumulative["kodai_" + side] - cumulative["rgo_" + side])
                block[side + "_cdf_gap_pp"] = gap
                if sample == "common":
                    print(side, "first |gap| >= 5, peak", gap[gap.abs() >= 5].head(1),
                          gap.loc[[gap.abs().idxmax()]])
                    ax.plot(gap.index + pd.offsets.MonthEnd(0), gap, label=side.title())
        monthly.append(block)
        sums = m.groupby(m.index.year).sum(min_count=1)
        for side in SIDES:
            sums[side + "_ratio"] = sums["kodai_" + side] / sums["rgo_" + side]
        annual.append(sums.assign(sample=sample))
        for source in SOURCES:
            values = m[[source + "_" + side for side in SIDES]].set_axis(SIDES, axis=1)
            metrics = measure(values) if eligible else {}
            if eligible:
                for side in SIDES:
                    edges = np.r_[0., values[side].cumsum()]
                    for q in (50, 75):
                        crossing = np.interp(q * edges[-1] / 100, edges, np.arange(len(edges)))
                        np.testing.assert_allclose(crossing, metrics[side + str(q)], rtol=0, atol=1e-10)
            results.append(dict(sample=sample, source=source, days=int(n.sum()),
                                months=len(n), empty=int(n.eq(0).sum()), min_days=int(n.min()),
                                under10=int(n.lt(10).sum()), eligible=eligible, **metrics))
    ax.axhline(0, color="0.35", lw=.7)
    ax.set(ylabel="Cumulative area difference\n(Kodaikanal minus RGO, pp)",
           xlabel="Month end", title="Solar cycle 19 on common observing dates")
    ax.legend(frameon=False)
    ax.spines[["top","right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(HERE / "cycle19_cdf.png", dpi=160)
    plt.close(fig)
    pd.concat(monthly).to_csv(HERE / "cycle19_months.csv", index_label="month")
    pd.concat(annual).to_csv(HERE / "cycle19_years.csv", index_label="year")
    out = pd.DataFrame(results)
    out.to_csv(HERE / "cycle19_timings.csv", index=False)
    print(station.value_counts().to_string())
    print(out.round(4).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    analyze(parser.parse_args().fetch)
