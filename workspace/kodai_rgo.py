"""Compare corrected hemispheric area timings on common observation dates."""
import argparse
import io
from urllib.parse import urlencode

import numpy as np
import pandas as pd

from historical_area import (AREA_HASH, AREA_URL, BASE, HERE, MINIMA_HASH, SIDES,
                             area_subset, minima_subset, quartiles, read_input)

CAT = "J/A+A/601/A106/"
ENDPOINT = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
TABLES = {
    "spotless": (4593, "eb2fceef4163090056154c41e693e01b7686446dca6e9f6bc23780f29b732b68"),
    "wlarea": (127770, "d765c8d271f80216ffeae21ae984461ec9e090325b6841d7e137214ca9200188"),
}


def data_lines(raw):
    return b"\n".join(line for line in raw.splitlines()
                      if line.partition(b"\t")[0].strip().isdigit()) + b"\n"


def table(name, fetch, start, stop):
    count, digest = TABLES[name]
    query = urlencode({"-source": CAT + name, "-out": "recno,Obs,Lon,Lat,Area",
                       "-sort": "recno", "-out.max": "unlimited"})
    raw = read_input(f"kodaikanal/{name}.tsv", ENDPOINT + "?" + query, fetch, digest, data_lines)
    df = pd.read_csv(io.BytesIO(raw), sep="\t", names=["id","time","lon","lat","area"],
                     skipinitialspace=True)
    np.testing.assert_array_equal(df.id, np.arange(1, count + 1))
    # Parse timestamps only in the time range under study.
    df = df.loc[df.time.ge(str(start.date())) & df.time.lt(str(stop.date()))].copy()
    df.time = pd.to_datetime(df.time, format="%Y-%m-%dT%H:%M:%S")
    return df.drop(columns="id")


def kodai(fetch, start, stop):
    spots = table("wlarea", fetch, start, stop)
    clear = table("spotless", fetch, start, stop)
    assert spots.lat.between(-90, 90).all() and spots.area.gt(0).all()
    assert spots.lon.between(-180, 180).all()
    assert clear[["lon","lat","area"]].isna().all().all()
    assert set(clear.time).isdisjoint(spots.time)
    zero = pd.DataFrame(0., columns=SIDES, index=clear.time.drop_duplicates())
    days = []
    for prefix, rows in [("kodai", spots), ("unique", spots.drop_duplicates())]:
        north = rows.area * np.where(rows.lat.eq(0), .5, rows.lat.gt(0))
        images = rows.assign(north=north, south=rows.area - north).groupby("time")[SIDES].sum()
        images = pd.concat([images, zero])
        assert images.index.is_unique
        dates = images.index.normalize()
        days.append(images.groupby(dates).mean().add_prefix(prefix + "_"))
    print("Spot rows, extra identical rows, spotless rows, extra identical markers, equatorial spots:",
          len(spots), spots.duplicated().sum(), len(clear), clear.duplicated().sum(), spots.lat.eq(0).sum())
    print("Dates with multiple times:", (dates.value_counts() > 1).sum())
    return pd.concat(days, axis=1)


def measure(months):
    result = {}
    for side in SIDES:
        weights = months[side].to_numpy()
        assert np.isfinite(weights).all() and weights.min() >= 0 and weights.sum() > 0
        t50, t75 = quartiles(weights)[1:]
        for t, q in [(t50, .5), (t75, .75)]:
            i = int(t)
            mass = weights[:i].sum() + (t-i)*weights[i]
            np.testing.assert_allclose(mass / weights.sum(), q, atol=1e-12, rtol=0)
        result.update({side+"50": t50, side+"75": t75, side+"_width": t75-t50})
    result["contrast"] = result["north_width"] - result["south_width"]
    return result


def run(fetch):
    bounds = read_input("TableCyclesMiMa.csv", BASE+"Cycles/TableCyclesMiMa.csv", fetch,
                        MINIMA_HASH, minima_subset)
    starts = {int(c): pd.Timestamp(int(y), int(m), 1) for c,y,m in
              (line.split(";") for line in bounds.decode().splitlines())}
    start, stop = starts[16], starts[21]
    raw = read_input("hathaway/daily_area.txt", AREA_URL, fetch, AREA_HASH, area_subset)
    rgo = pd.read_csv(io.BytesIO(raw), sep=r"\s+", names=["year","month","day","total",*SIDES])
    rgo.index = pd.to_datetime(rgo[["year","month","day"]])
    rgo = rgo.loc[(rgo.index >= start) & (rgo.index < stop)]
    assert rgo.index.equals(pd.date_range(start, stop, inclusive="left"))
    missing = rgo[["total", *SIDES]].eq(-1).all(axis=1)
    assert (missing | rgo[["total", *SIDES]].ge(0).all(axis=1)).all()
    rgo = rgo.mask(missing, axis=0)
    np.testing.assert_allclose(rgo.north + rgo.south, rgo.total)
    days = kodai(fetch, start, stop).reindex(rgo.index)
    common = days.kodai_north.notna() & rgo.north.notna()
    sources = {"kodai": days.filter(like="kodai_").set_axis(SIDES, axis=1).where(common, axis=0),
               "kodai_unique": days.filter(like="unique_").set_axis(SIDES, axis=1).where(common, axis=0),
               "rgo_common": rgo[SIDES].where(common, axis=0), "rgo_all": rgo[SIDES]}
    counts = common.resample("MS").sum()
    out = []
    for cycle in range(16,21):
        within = (counts.index >= starts[cycle]) & (counts.index < starts[cycle+1])
        n = counts[within]
        eligible = n.min() > 0 and (n >= 10).mean() >= .9
        for name, daily in sources.items():
            months = daily.resample("MS").mean().loc[within]
            values = measure(months) if eligible or name == "rgo_all" else {}
            out.append(dict(cycle=cycle, method=name, months=len(n), common_days=n.sum(),
                            empty_months=n.eq(0).sum(), months_under10=n.lt(10).sum(),
                            min_days=n.min(), eligible=eligible, strict=n.min() >= 10, **values))
    audit = counts.to_frame("common_days")
    audit.index.name = "month"
    audit["rgo_days"] = rgo.north.resample("MS").count()
    audit["kodai_days"] = days.kodai_north.resample("MS").count()
    audit.to_csv(HERE / "kodai_coverage.csv")
    results = pd.DataFrame(out)
    results.to_csv(HERE / "kodai_cycles.csv", index=False)
    print(results.drop(columns=["north50","north75","south50","south75"]).round(3).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    run(parser.parse_args().fetch)
