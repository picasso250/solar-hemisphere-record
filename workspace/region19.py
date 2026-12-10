"""Compare sunspot areas in isolated apertures centred on RGO group positions."""
import argparse
import csv
from datetime import datetime, timedelta

import numpy as np
import pandas as pd

from cycle19_stations import plate_metadata
from hemisphere_timing import plt
from historical_area import HERE, read_input
from kodai_rgo import table

VARIANTS = {
    "primary": (8, 100, 13.2),
    "radius5": (5, 100, 13.2),
    "radius10": (10, 100, 13.2),
    "large300": (8, 300, 13.2),
    "no_rotation": (8, 100, 0),
}


def files(manifest, cache, fetch):
    with (HERE / manifest).open() as f:
        for entry in csv.DictReader(f):
            name = entry["name"]
            raw = read_input(cache + "/" + name, entry["url"], fetch, entry["sha256"])
            assert len(raw) == int(entry["bytes"])
            yield name, raw


def inputs(fetch):
    rgo, usno = [], []
    for name, raw in files("region19_inputs.csv", "hathaway", fetch):
        if name == "format.txt":
            continue
        for line in raw.decode("ascii").splitlines():
            day = datetime(int(line[:4]), int(line[4:6]), int(line[6:8]))
            time = day + timedelta(days=float(line[8:12]))
            rgo.append((time, float(line[69:74]), float(line[63:68]), int(line[40:44]),
                        int(line[12:20])))
    for name, raw in files("usno19_inputs.csv", "usno", fetch):
        if not name.endswith(".FIN"):
            continue
        for line in raw.decode("ascii").splitlines():
            if line[74:] != "USNO":
                continue
            if name.startswith("1957"):
                time = datetime.strptime(line[:8], "%Y%m%d") + timedelta(days=float(line[9:13]))
                lon, lat, area = line[20:25], line[32:37], line[50:55]
            else:
                time = datetime.strptime(line[:8] + line[9:15], "%Y%m%d%H%M%S") + timedelta(hours=5)
                lon, lat, area = line[33:36], line[39:42], line[52:56]
            count = line[64:67] if name.startswith("1957") else line[58:61]
            usno.append((time, float(lon.replace(" ", "")), float(lat.replace(" ", "")),
                         int(area) if area.strip() else np.nan, int(count) if count.strip() else np.nan))
    cols = ["time", "lon", "lat", "area"]
    usno = pd.DataFrame(usno, columns=[*cols, "spot_count"])
    bad = usno.loc[usno.area.isna(), "time"]
    usno = usno.loc[~usno.time.isin(bad)]
    rgo = pd.DataFrame(rgo, columns=[*cols, "gid"])
    start, stop = pd.Timestamp("1957-01-01"), pd.Timestamp("1960-01-01")
    spots = table("wlarea", fetch, start, stop)
    clear = table("spotless", fetch, start, stop)
    assert not clear.time.isin(spots.time).any()
    # Zero placeholders preserve observed spotless dates without creating detections.
    markers = clear[["time"]].drop_duplicates().assign(lon=0., lat=0., area=0.)
    kodai = pd.concat([spots, markers], ignore_index=True)
    codes, _ = plate_metadata(fetch)
    dates = codes[codes.isin(["G", "H", "C"]) & (codes.index.month <= 8)].index
    frames = []
    for frame in (rgo, kodai, usno):
        assert frame.lon.between(-180, 180).all() and frame.lat.between(-90, 90).all()
        assert frame.area.ge(0).all()
        by_date = dict(tuple(frame.groupby(frame.time.dt.normalize())))
        dates = dates.intersection(pd.DatetimeIndex(by_date))
        frames.append(by_date)
    return dates.sort_values(), frames


def distances(lon, lat, ref_lon, ref_lat):
    """Great-circle separations, with catalogue rows along the first axis."""
    a, b = np.radians(lat)[:, None], np.radians(ref_lat)
    dlon = np.radians(lon[:, None] - ref_lon)
    cosine = np.sin(a)*np.sin(b) + np.cos(a)*np.cos(b)*np.cos(dlon)
    return np.degrees(np.arccos(np.clip(cosine, -1, 1)))


def exposures(frame, ref_time):
    return [((t - ref_time).total_seconds()/86400, e.lon.to_numpy(), e.lat.to_numpy(),
             e.area.to_numpy()) for t, e in frame.groupby("time")]


def analyze(fetch):
    dates, (rg, ko, us) = inputs(fetch)
    audit, out, coverage = [], [], []
    for d in dates:
        r = rg[d]
        assert r.time.nunique() == 1 and r.gid.is_unique
        t = r.time.iloc[0]
        lon, lat = r.lon.to_numpy(), r.lat.to_numpy()
        sep = distances(lon, lat, lon, lat)
        np.fill_diagonal(sep, np.inf)
        isolation = sep.min(axis=1)
        plates = {key: exposures(frame[d], t) for key, frame in [("kodai", ko), ("usno", us)]}
        coverage.append(dict(date=d, rgo=r.area.sum(), **{
            key: np.mean([area.sum() for _, _, _, area in rows]) for key, rows in plates.items()}))
        for key, rows in plates.items():
            for dt, x, y, area in rows:
                for sx, sy in [(1, 1), (-1, 1), (1, -1), (-1, -1)]:
                    delta = distances(sx*x, sy*y, lon + 13.2*dt, lat)[area > 0]
                    nearest = delta.min(axis=1)
                    audit.append((d.year, key, sx, sy, len(nearest), (nearest <= 5).sum(), 24*dt))
        for sample, (radius, threshold, rate) in VARIANTS.items():
            use = (np.abs(lon) <= 50) & (r.area.to_numpy() >= threshold) & (isolation > 2*radius)
            if not use.any():
                continue
            block = r.loc[use, ["gid", "lon", "area"]].rename(columns={"area": "rgo"}).copy()
            for key, rows in plates.items():
                values = []
                for dt, x, y, area in rows:
                    within = distances(x, y, lon[use] + rate*dt, lat[use]) <= radius
                    assert within.sum(axis=1).max() <= 1
                    values.append(area @ within)
                block[key] = np.mean(values, axis=0)
            out.append(block.assign(date=d, sample=sample))
    check = pd.DataFrame(coverage).set_index("date").groupby(pd.Grouper(freq="MS"))
    expected = pd.read_csv(HERE / "usno19_months.csv", parse_dates=["month"]).query("sample=='primary'")
    expected = expected.loc[expected.month.dt.month <= 8].set_index("month")
    np.testing.assert_array_equal(check.size().loc[expected.index], expected.days)
    cols = ["kodai", "rgo", "usno"]
    np.testing.assert_allclose(check[cols].mean().loc[expected.index], expected[cols], atol=1e-7)

    audit = pd.DataFrame(audit, columns=["year","station","lon_sign","lat_sign","entries","near5","dt_h"])
    geom = audit.groupby(["year","station","lon_sign","lat_sign"]).agg(
        entries=("entries","sum"), near5=("near5","sum"), exposures=("dt_h","size"),
        dt_min_h=("dt_h","min"), dt_median_h=("dt_h","median"), dt_max_h=("dt_h","max"))
    geom["fraction"] = geom.near5 / geom.entries
    geom.to_csv(HERE / "region19_geometry.csv")
    for _, g in geom.reset_index().groupby(["year","station"]):
        assert g.loc[(g.lon_sign == 1) & (g.lat_sign == 1), "fraction"].iloc[0] == g.fraction.max()
    records = pd.concat(out, ignore_index=True)
    records.to_csv(HERE / "region19_regions.csv", index=False)
    records["year"] = records.date.dt.year
    records["month"] = records.date.dt.month
    monthly, annual = [], []
    for (sample, year), data in records.groupby(["sample","year"]):
        for month, m in data.groupby("month"):
            monthly.append(dict(sample=sample, year=year, month=month, **summary(m)))
        annual.append(dict(sample=sample, year=year, **summary(data)))
    pd.DataFrame(monthly).to_csv(HERE / "region19_months.csv", index=False)
    result = pd.DataFrame(annual)
    result.to_csv(HERE / "region19_years.csv", index=False)
    # Follow-up after the primary result: one observation per RGO group and year,
    # chosen using RGO position, without requiring a detection at either other site.
    primary = records.loc[records["sample"] == "primary"].copy()
    ranked = primary.assign(abs_lon=primary.lon.abs()).sort_values(["abs_lon", "date"])
    once = ranked.drop_duplicates(["year", "gid"])
    checks = [dict(year=y, check="one_day_per_group", **summary(m))
              for y, m in once.groupby("year")]
    bins = pd.cut(primary.rgo, [100, 300, 600, np.inf], right=False)
    for (y, size), m in primary.groupby(["year", bins], observed=True):
        checks.append(dict(year=y, check=str(size), **summary(m)))
    pd.DataFrame(checks).to_csv(HERE / "region19_checks.csv", index=False)
    fig, ax = plt.subplots(figsize=(7.2, 3.8), constrained_layout=True)
    months = pd.DataFrame(monthly).query("sample == 'primary'")
    for y, m in months.groupby("year"):
        ax.plot(m.month, m.both_k_over_u, "o-", label=str(y))
    ax.axhline(1, linestyle=":", color="0.4", lw=1)
    ax.set(xticks=range(1,9), xticklabels="Jan Feb Mar Apr May Jun Jul Aug".split(),
           ylabel="Kodaikanal / Washington area",
           title="Isolated RGO regions detected at both stations")
    ax.spines[["top","right"]].set_visible(False)
    ax.legend(frameon=False, ncol=3)
    fig.savefig(HERE / "region19_paired.png", dpi=160)
    plt.close(fig)
    print(result.round(3).to_string(index=False))


def summary(data):
    k, u = data.kodai > 0, data.usno > 0
    both = data.loc[k & u]
    ratios = both.kodai / both.usno
    return dict(days=data.date.nunique(), group_days=len(data), groups=data.gid.nunique(),
                both=len(both), only_k=int((k & ~u).sum()), only_u=int((~k & u).sum()),
                neither=int((~k & ~u).sum()), k_over_u=data.kodai.sum()/data.usno.sum(),
                both_k_over_u=both.kodai.sum()/both.usno.sum(),
                both_k_over_r=both.kodai.sum()/both.rgo.sum(),
                both_u_over_r=both.usno.sum()/both.rgo.sum(),
                both_median=ratios.median(), both_q25=ratios.quantile(.25), both_q75=ratios.quantile(.75))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    analyze(parser.parse_args().fetch)
