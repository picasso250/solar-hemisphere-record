"""Measure the distribution of corrected area inside round 012 sunspot apertures."""
import argparse
from itertools import product
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from mask19 import DATA, HERE, MEMBERS, member
from hemisphere_timing import plt
from cycle19_stations import plate_metadata
from kodai_rgo import table
from region19 import distances, files, inputs


def tilt(t):
    """Approximate B0 in radians, using the solar longitude and ascending node."""
    n = t.to_julian_date() - 2451545.
    g = np.radians(357.528 + .9856003*n)
    longitude = 280.460 + .9856474*n + 1.915*np.sin(g) + .020*np.sin(2*g)
    node = 73.6667 + 1.3958333*(t.to_julian_date() - 2396758.)/36525
    return np.arcsin(np.sin(np.radians(7.25))*np.sin(np.radians(longitude-node)))


def project(lon, lat, b):
    l, f = np.radians(lon), np.radians(lat)
    return np.cos(f)*np.sin(l), np.sin(f)*np.cos(b)-np.cos(f)*np.cos(l)*np.sin(b)


def orient(x, y, swap, sx, sy):
    if swap:
        x, y = y, x
    return sx*x, sy*y


def dataset(file, stamp):
    key = stamp.strftime("%m/%dT%H%M/diskmask")
    if key in file:
        ds = file[key]
        assert pd.Timestamp(ds.attrs["DATE-OBS"]) == stamp
        assert ds.shape == (1024, 1024) and ds.attrs["CRPIX1"] == ds.attrs["CRPIX2"] == 512.
        return ds


def orientation(file, ko, days):
    hits = {k: 0 for k in product((False, True), (1,-1), (1,-1))}
    total = 0
    for d in days:
        for t, spots in ko[d].groupby("time"):
            stamp = t.round("min")
            ds = dataset(file, stamp)
            if ds is None:
                continue
            spots = spots.loc[(spots.area > 0) & (spots.lon.abs() <= 60)]
            x, y = project(spots.lon.to_numpy(), spots.lat.to_numpy(), tilt(stamp))
            radius, disk = float(ds.attrs["RADIUS"]), ds[()] > 0
            total += len(x)
            for key in hits:
                xp, yp = orient(x, y, *key)
                col = np.rint(511.5 + radius*xp).astype(int)
                row = np.rint(511.5 + radius*yp).astype(int)
                close = np.zeros(len(row), dtype=bool)
                for dy, dx in product(range(-3,4), repeat=2):
                    if dx*dx + dy*dy <= 9:
                        close |= disk[row+dy, col+dx]
                hits[key] += close.sum()
    return [dict(swap=k[0], sx=k[1], sy=k[2], hits=v, tested=total) for k,v in hits.items()]


def surface_pixels(ds, key, stamp):
    row, col = np.nonzero(ds[()] > 0)
    radius = float(ds.attrs["RADIUS"])
    sx, sy = key[1:]
    x, y = sx*(col-511.5)/radius, sy*(row-511.5)/radius
    if key[0]:
        x, y = y, x
    r2 = x*x + y*y
    valid = r2 < 1
    x, y, mu = x[valid], y[valid], np.sqrt(1-r2[valid])
    b = tilt(stamp)
    lat = np.arcsin(np.clip(y*np.cos(b)+mu*np.sin(b), -1, 1))
    lon = np.arctan2(x, mu*np.cos(b)-y*np.sin(b))
    weight = 1e6/(2*np.pi*radius**2*mu)
    return row[valid], col[valid], weight, np.degrees(lon), np.degrees(lat)


def components(row, col, weight, diagonal):
    # Padding each row prevents flat-index wraparound at the image boundary.
    pixels = {p:i for i,p in enumerate((row*1026 + col).tolist())}
    offsets = [-1026, 1026, -1, 1]
    if diagonal:
        offsets += [-1027, -1025, 1025, 1027]
    sizes, largest = [], []
    max_area = 0.
    while pixels:
        seed, index = pixels.popitem()
        indices = [index]
        stack = [seed]
        while stack:
            point = stack.pop()
            for delta in offsets:
                other = point + delta
                index = pixels.pop(other, None)
                if index is not None:
                    indices.append(index)
                    stack.append(other)
        area = weight[indices].sum()
        sizes.append(area)
        if area > max_area:
            largest, max_area = indices, area
    np.testing.assert_allclose(sum(sizes), weight.sum())
    return max_area, sum(a for a in sizes if a < 20), largest


def mask_metrics(plates, centre):
    measurements = []
    position = {}
    for stamp, (row, col, weight, lon, lat) in plates:
        dt = (stamp-centre.time).total_seconds()/86400
        sep = distances(lon, lat, centre.lon + 13.2*dt, centre.lat).ravel()
        inside = sep <= 8
        rr, cc, ww = row[inside], col[inside], weight[inside]
        big, small, indices = components(rr, cc, ww, True)
        measurements.append([ww.sum(), big, small, *components(rr, cc, ww, False)[:2]])
        if len(plates) == 1 and indices:
            l, f = np.radians(lon[inside][indices]), np.radians(lat[inside][indices])
            x, y, z = np.array([np.cos(f)*np.cos(l), np.cos(f)*np.sin(l), np.sin(f)]) @ ww[indices]
            position = dict(mask_ref_lon=np.degrees(np.arctan2(y,x))-13.2*dt,
                            mask_lat=np.degrees(np.arctan2(z,np.hypot(x,y))),
                            outer_radius=sep[inside][indices].max())
    return dict(**position, **dict(zip(["mask","big8","small8","big4","small4"], np.mean(measurements, axis=0))))


def washington(plates, centre):
    rows, counts = [], []
    position = {}
    for t, spots in plates.groupby("time"):
        dt = (t-centre.time).total_seconds()/86400
        sep = distances(spots.lon.to_numpy(), spots.lat.to_numpy(), centre.lon+13.2*dt, centre.lat)
        selected = spots.loc[(sep.ravel() <= 8) & (spots.area > 0)]
        if len(selected):
            big = selected.loc[selected.area.idxmax()]
            if plates.time.nunique() == 1 and selected.area.eq(big.area).sum() == 1:
                position = dict(us_ref_lon=big.lon-13.2*dt, us_lat=big.lat)
            counts.append(big.spot_count)
            rows.append([selected.area.sum(), big.area, len(selected), selected.spot_count.sum(skipna=False)])
        else:
            rows.append([0., 0., 0., 0.])
    values = dict(zip(["us","us_big","us_entries","us_count"], np.mean(rows, axis=0)))
    return dict(**values, **position, us_single=bool(counts) and all(n == 1 for n in counts))


def summarize(df):
    m, u, lead = df["mask"].sum(), df.us.sum(), df.us_big.sum()
    if df.empty:
        return dict(group_days=0, groups=0, days=0, zero_mask=0)
    return dict(group_days=len(df), groups=df.gid.nunique(), days=df.date.nunique(),
                zero_mask=df["mask"].eq(0).sum(), mask_over_us=m/u,
                mask_over_catalogue=m/df.kodai.sum(), us_big_fraction=lead/u,
                largest_over_us_largest=df.big8.sum()/lead, largest_fraction=df.big8.sum()/m,
                small_fraction=df.small8.sum()/m, largest4_over_us_largest=df.big4.sum()/lead,
                small4_fraction=df.small4.sum()/m, us_count_median=df.us_count.median())


def station_times(fetch):
    """Compare archive clocks on all same-day, single-exposure KoSO overlaps coded K."""
    codes, _ = plate_metadata(fetch)
    stamps = set()
    for name, raw in files("region19_inputs.csv", "hathaway", fetch):
        if name.startswith("g"):
            for line in raw.decode("ascii").splitlines():
                d = pd.Timestamp(int(line[:4]), int(line[4:6]), int(line[6:8]))
                if codes[d] == "K":
                    stamps.add((d, d + pd.Timedelta(milliseconds=int(line[9:12])*86400)))
    rgo = pd.DataFrame(sorted(stamps), columns=["date","rgo_time"])
    start, stop = pd.Timestamp("1957-01-01"), pd.Timestamp("1960-01-01")
    k = pd.concat([table(n, fetch, start, stop).time for n in ("wlarea","spotless")]).drop_duplicates()
    joined = rgo.merge(pd.DataFrame(dict(date=k.dt.normalize(), mask_catalogue_time=k)), on="date", how="left")
    joined["same_day_pairs"] = joined.groupby("date").mask_catalogue_time.transform("count")
    joined["delta_hours"] = (joined.mask_catalogue_time - joined.rgo_time).dt.total_seconds()/3600
    joined.to_csv(HERE / "morph19_clocks.csv", index=False)


def clock_apertures(base, rg, ko):
    """Reselect KoSO catalogue entries at both proposed clock settings, on fixed observing dates."""
    records = []
    for d, groups in base.groupby("date"):
        centres = rg[d].set_index("gid").loc[groups.gid]
        t0 = centres.time.iloc[0]
        for hours in (0., 5.5):
            areas = []
            for t, spots in ko[d].groupby("time"):
                shifted = t - pd.Timedelta(hours=hours)
                dt = (shifted-t0).total_seconds()/86400
                sep = distances(spots.lon.to_numpy(), spots.lat.to_numpy(),
                                centres.lon.to_numpy()+13.2*dt, centres.lat.to_numpy())
                areas.append(spots.area.to_numpy() @ (sep <= 8))
            k = np.mean(areas, axis=0)
            if hours == 0:
                np.testing.assert_allclose(k, groups.kodai)
            records.append(groups.assign(adjusted=k, subtract_hours=hours))
    results = []
    for (year,hours), g in pd.concat(records).groupby(["year","subtract_hours"]):
        paired = g.loc[(g.adjusted > 0) & (g.usno > 0)]
        results.append(dict(year=year, subtract_hours=hours, selected=len(g), both=len(paired),
                            both_k_over_u=paired.adjusted.sum()/paired.usno.sum(),
                            all_k_over_u=g.adjusted.sum()/g.usno.sum()))
    pd.DataFrame(results).to_csv(HERE / "morph19_clock_areas.csv", index=False)


def figure(years, data):
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.8), constrained_layout=True)
    for sample, label in [("distributed","Largest entry < 50%"), ("dominant","Largest entry ≥ 50%")]:
        sub = years.loc[years["sample"] == sample]
        axes[0].plot(sub.year, sub.mask_over_us, "o-", label=label)
    axes[0].axhline(1, color=".5", ls=":", lw=1)
    axes[0].set(xticks=[1957,1958,1959], ylabel="KoSO mask / Washington area",
                title="Whole group aperture", xlabel="January–August of each year")
    eligible = data.loc[data.dominant & data.us_single].dropna(subset=["separation_deg"])
    for column, label in [("separation_deg","As recorded"), ("separation_ist","KoSO time minus 5.5 h")]:
        sep = np.sort(eligible[column])
        axes[1].step(np.r_[0,sep], np.arange(len(sep)+1)/len(sep), where="post", label=label)
    axes[1].axvline(2, color=".5", ls=":", lw=1)
    axes[1].set(xlim=(0, np.ceil(eligible[["separation_deg","separation_ist"]].max().max())),
                xlabel="Angular separation (degrees)", ylabel="Fraction of selected group-days",
                title=f"Largest-feature positions (n = {len(eligible)})")
    for ax in axes:
        ax.legend(frameon=False, fontsize=9)
        ax.spines[["top","right"]].set_visible(False)
    fig.savefig(HERE / "morph19_comparison.png", dpi=160)
    plt.close(fig)


def run(root, fetch):
    dates, (rg, ko, us) = inputs(fetch)
    base = pd.read_csv(HERE / "region19_regions.csv", parse_dates=["date"]).query("sample == 'primary'").copy()
    base["year"] = base.date.dt.year
    group_keys = ["date", "gid"]
    assert not base.duplicated(group_keys).any()
    once = base.assign(abs_lon=base.lon.abs()).sort_values(["abs_lon","date"]).drop_duplicates(["gid","year"])
    base["once"] = base.set_index(group_keys).index.isin(once.set_index(group_keys).index)
    both = base.query("kodai > 0 and usno > 0")
    assert len(base) == 528 and len(both) == 504
    audit, records = [], []
    paths = {year: member(root, year, fetch) for year in MEMBERS}
    for year, path in paths.items():
        with h5py.File(path) as file:
            audit.extend(dict(year=year, **r) for r in orientation(file, ko, dates[dates.year == year]))
    audit = pd.DataFrame(audit)
    axes = ["swap","sx","sy"]
    pooled = audit.groupby(axes).hits.sum().sort_values(ascending=False)
    assert pooled.iloc[0] > pooled.iloc[1]
    key = pooled.index[0]
    for year, a in audit.groupby("year"):
        assert a.set_index(axes).hits.idxmax() == key
    audit.to_csv(HERE / "morph19_orientation.csv", index=False)
    for year, subset in both.groupby("year"):
        with h5py.File(paths[year]) as file:
            for d, groups in subset.groupby("date"):
                plates = []
                times = ko[d].time.drop_duplicates()
                assert times.dt.round("min").is_unique
                for t in times:
                    stamp = t.round("min")
                    assert abs((stamp-t).total_seconds()) <= 1
                    ds = dataset(file, stamp)
                    if ds is not None:
                        plates.append((stamp, surface_pixels(ds, key, stamp)))
                for group in groups.itertuples():
                    centre = rg[d].set_index("gid").loc[group.gid]
                    result = washington(us[d], centre)
                    np.testing.assert_allclose(result["us"], group.usno)
                    if len(plates) == len(times):
                        result.update(mask_metrics(plates, centre))
                    records.append(dict(date=d, gid=group.gid, year=year, once=group.once,
                                        kodai=group.kodai, exposures=len(times), masks=len(plates), **result))
    data = pd.DataFrame(records)
    data["dominant"] = data.us_big >= .5*data.us
    data["separation_deg"] = [distances(np.array([m]), np.array([f]), u, g).item()
                              for m,f,u,g in zip(data.mask_ref_lon, data.mask_lat, data.us_ref_lon, data.us_lat)]
    # Post-hoc clock hypothesis, conditional on the already measured apertures.
    data["separation_ist"] = [distances(np.array([m + 5.5*13.2/24]), np.array([f]), u, g).item()
                              for m,f,u,g in zip(data.mask_ref_lon, data.mask_lat, data.us_ref_lon, data.us_lat)]
    data.to_csv(HERE / "morph19_regions.csv", index=False)
    rows = []
    for year, block in data.groupby("year"):
        valid = block.dropna(subset=["mask"])
        paired = valid.loc[valid.dominant & valid.us_single & valid.separation_deg.notna()]
        for name, group in [("all",valid), ("one_day",valid[valid.once]),
                            ("distributed",valid[~valid.dominant]), ("dominant",valid[valid.dominant]),
                            ("dominant_single",valid[valid.dominant & valid.us_single]),
                            ("dominant_other",valid[valid.dominant & ~valid.us_single]),
                            ("position_eligible",paired),
                            *[(f"position_{r}deg",paired[paired.separation_deg <= r]) for r in (1,2,3)],
                            ("clock_shift_2deg",paired[paired.separation_ist <= 2]),
                            ("position_2deg_interior",paired[(paired.separation_deg <= 2) & (paired.outer_radius < 7.5)])]:
            rows.append(dict(year=year, sample=name, **summarize(group)))
    years = pd.DataFrame(rows)
    years.to_csv(HERE / "morph19_years.csv", index=False)
    station_times(fetch)
    clock_apertures(base, rg, ko)
    figure(years, data)
    print(years.round(3).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--mask-dir", type=Path, default=DATA / "koso-v2")
    args = parser.parse_args()
    run(args.mask_dir, args.fetch)
