"""Compare the two fixed clock predictions on Greenwich K-station dates."""
import argparse
from collections import defaultdict

import pandas as pd

from kodai_rgo import HERE, table
from region19 import files


def station_days(fetch):
    codes = defaultdict(set)
    fractions = defaultdict(set)
    for name, raw in files("gpr19_inputs.csv", "gpr_stations", fetch):
        for line in raw.decode("ascii").splitlines():
            if not line.strip():
                continue
            year = int(line[:4])
            if year < 1956:
                day, fraction = line[9:16].strip().split(".")
                date = pd.Timestamp(year, 1, 1) + pd.Timedelta(days=int(day))
                assert date.month == int(line[4:6]) and len(fraction) == 3
                fractions[date].add(int(fraction))
                code = line[7]
            else:
                date = pd.to_datetime(line[:8], format="%Y%m%d")
                code = line[9]
            codes[date].add(code)
    assert all(len(group) == 1 for group in codes.values() if "K" in group)
    return sorted(d for d in codes if codes[d] == {"K"}), fractions


def printed_comparison(pairs, exposures):
    readings = pd.read_csv(HERE / "clock14_print_readings.csv", parse_dates=["date"])
    assert readings.date.is_unique and set(readings.date) == set(pairs.date)
    print_rows = pairs.merge(readings, on="date", validate="many_to_one")
    print_rows["printed_UT"] = print_rows.date + pd.to_timedelta(print_rows.UT_milliday*86400, unit="ms")
    print_rows["print_delta_min"] = (print_rows.koso_time - print_rows.printed_UT).dt.total_seconds()/60
    print_rows["print_IST_residual_sec"] = (print_rows.koso_time - print_rows.printed_UT).dt.total_seconds()-19800
    print_rows.to_csv(HERE / "clock14_comparison.csv", index=False, lineterminator="\n")
    distinct = print_rows.drop_duplicates("date")
    counts = []
    for sample, group in [*distinct.groupby(distinct.date.dt.year), *distinct.groupby("set")]:
        unique = group[group.n_koso == 1]
        for shift in (-1, 0, 1):
            values = []
            for row in unique.itertuples():
                offset = pd.Timedelta(days=shift)
                clocks = exposures[row.date + offset]
                if len(clocks) == 1:
                    values.append((next(iter(clocks))-offset-row.printed_UT).total_seconds()/60)
            residual = pd.Series(values, dtype=float)
            counts.append(dict(sample=sample, shift_days=shift, tested=len(values),
                               **{f"{tag}_within_{tol}min": ((residual-delay).abs() <= tol).sum()
                                  for delay, tag in [(0, "UT"), (330, "IST")] for tol in (1, 2, 5)}))
    output = pd.DataFrame(counts)
    output.to_csv(HERE / "clock14_print_counts.csv", index=False, lineterminator="\n")
    print(output.tail(6).to_string(index=False))


def run(fetch):
    dates, faculae = station_days(fetch)
    fractions = defaultdict(set)
    for name, raw in files("clock14_inputs.csv", "hathaway", fetch):
        for line in raw.decode("ascii").splitlines():
            date = pd.Timestamp(int(line[:4]), int(line[4:6]), int(line[6:8]))
            assert line[8] == "." and line[9:12].isdigit()
            fractions[date].add(int(line[9:12]))
    exposures = defaultdict(set)
    for product in ("spotless", "wlarea"):
        for t in table(product, fetch, pd.Timestamp(1954,1,1), pd.Timestamp(1965,1,1)).time.drop_duplicates():
            exposures[t.normalize()].add(t)
    records = []
    for d in dates:
        ko, rgo = sorted(exposures[d]), sorted(fractions[d])
        assert len(faculae[d]) <= 1
        for t in ko or [None]:
            for f in rgo or [None]:
                ut = None if f is None else d + pd.Timedelta(milliseconds=f*86400)
                delta = (t-ut).total_seconds()/60 if t is not None and ut is not None else None
                records.append(dict(date=d, set="original" if 1957 <= d.year <= 1959 else "holdout",
                                    n_koso=len(ko), n_hathaway=len(rgo), koso_time=t,
                                    hathaway_UT=ut, delta_min=delta,
                                    faculae_milliday=next(iter(faculae[d]), None)))
    pairs = pd.DataFrame(records)
    pairs.to_csv(HERE / "clock14_dates.csv", index=False, lineterminator="\n")
    rows = []
    for label, block in [*pairs.groupby(pairs.date.dt.year), *pairs.groupby("set")]:
        dates = block.drop_duplicates("date")
        one = block.loc[(block.n_koso == 1) & (block.n_hathaway == 1)]
        row = dict(sample=label, K_dates=len(dates), unique_pairs=len(one),
                   missing_koso=(dates.n_koso == 0).sum(), missing_hathaway=(dates.n_hathaway == 0).sum(),
                   ambiguous=((dates.n_koso > 1) | (dates.n_hathaway > 1)).sum())
        for tol in (1, 2, 5):
            for offset, name in [(0, "UT"), (330, "IST")]:
                row[f"{name}_within_{tol}min"] = ((one.delta_min - offset).abs() <= tol).sum()
        rows.append(row)
    years = pd.DataFrame(rows)
    years.to_csv(HERE / "clock14_counts.csv", index=False, lineterminator="\n")
    print(years.to_string(index=False))
    printed_comparison(pairs, exposures)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    run(parser.parse_args().fetch)
