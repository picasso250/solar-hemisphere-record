"""Measure matched KoSO mask and catalogue areas during 1957-1959."""
import argparse
import hashlib
import io
from pathlib import Path
import zlib

import h5py
import numpy as np
import pandas as pd
import requests

from historical_area import AREA_HASH, AREA_URL, DATA, HERE, area_subset, read_input
from kodai_rgo import table

URL = "https://zenodo.org/records/11584869/files/KoSO_WL_sunspot_mask.zip"
# Byte ranges of raw DEFLATE payloads in the versioned ZIP, after local headers.
MEMBERS = {
    1957: (240073998, 4342869, "0f005e93a2a0e8448f37ddfec36e3815bc223d7e157e46fc7b21aa3afdf675a9"),
    1958: (244416965, 4687527, "7fbc8a2aa2e0198b4465dcd9f798a6e7fb2a5113a412414cc9c590bd0c8ffc93"),
    1959: (249104590, 4321604, "4cd93e7a1250731ef87da0b7d2fb0aa0bd09ba1b68b16fdde4ae6f2e33c7691b"),
}


def member(root, year, fetch):
    start, size, expected = MEMBERS[year]
    path = root / f"KoSO_WL_mask_{year}.h5"
    if not path.exists():
        if not fetch:
            raise FileNotFoundError(path)
        end = start + size - 1
        with requests.get(URL + f"?member={year}", headers={"Range": f"bytes={start}-{end}"},
                          stream=True, timeout=90) as response:
            response.raise_for_status()
            if response.headers.get("Content-Range") != f"bytes {start}-{end}/495616867":
                raise ValueError("Server did not return the requested archive range")
            raw = zlib.decompress(response.content, -15)
        if hashlib.sha256(raw).hexdigest() != expected:
            raise ValueError(f"Downloaded archive member differs: {year}")
        root.mkdir(parents=True, exist_ok=True)
        path.write_bytes(raw)
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(f"Cached archive member differs: {year}")
    return path


def measure_masks(root, fetch):
    # Full-sphere map extent and origin from KoSOpy's WLMask.plot.
    edges = np.linspace(-np.pi / 2, np.pi / 2, 513)
    row_weights = 1e6 * np.diff(np.sin(edges)) / 1024
    np.testing.assert_allclose(1024 * row_weights.sum(), 2e6)
    rows = []
    for year in MEMBERS:
        with h5py.File(member(root, year, fetch)) as file:
            for month, group in file.items():
                for key, exposure in group.items():
                    disk = exposure["diskmask"]
                    cr = exposure["crmask"]
                    stamp = pd.Timestamp(cr.attrs["DATE"])
                    assert stamp == pd.Timestamp(disk.attrs["DATE-OBS"])
                    assert stamp.strftime("%Y/%m/%dT%H%M") == f"{year}/{month}/{key}"
                    grid = cr[()]
                    assert grid.shape == (512, 1024) and np.isin(grid, [0, 1, 2]).all()
                    counts = np.count_nonzero(grid == 2, axis=1)
                    carrington = counts @ row_weights
                    visible = np.count_nonzero(grid, axis=1) @ row_weights

                    # A second calculation in the image plane, counting all marked pixels.
                    # Withhold this sensitivity estimate if any pixel centre is outside the limb.
                    assert disk.shape == (1024, 1024)
                    radius = float(disk.attrs["RADIUS"])
                    y, x = np.nonzero(disk[()] > 0)
                    assert disk.attrs["CRPIX1"] == disk.attrs["CRPIX2"] == 512.
                    rho2 = ((x - 511.5)**2 + (y - 511.5)**2) / radius**2
                    outside = np.count_nonzero(rho2 >= 1)
                    disk_area = (1e6 / (2*np.pi*radius**2) / np.sqrt(1-rho2)).sum() if not outside else np.nan
                    rows.append((stamp, carrington, visible, disk_area, outside))
    masks = pd.DataFrame(rows, columns=["time", "mask", "visible", "disk", "outside"]).set_index("time")
    assert masks.index.is_unique
    return masks.sort_index()


def analyze(root, fetch):
    masks = measure_masks(root, fetch)
    start, stop = pd.Timestamp("1957-01-01"), pd.Timestamp("1960-01-01")
    spots = table("wlarea", fetch, start, stop)
    clear = table("spotless", fetch, start, stop)
    assert spots.area.gt(0).all() and clear.area.isna().all()
    cat = pd.concat([spots.groupby("time").area.sum(), pd.Series(0., index=clear.time.unique())])
    assert cat.index.is_unique
    images = masks.join(cat.rename("catalogue"), how="outer").sort_index()
    images.to_csv(HERE / "mask19_images.csv", index_label="time")
    raw = read_input("hathaway/daily_area.txt", AREA_URL, fetch, AREA_HASH, area_subset)
    rgo = pd.read_csv(io.BytesIO(raw), sep=r"\s+", names=["year","month","day","rgo","north","south"])
    rgo.index = pd.to_datetime(rgo[["year","month","day"]])
    rgo = rgo.loc[start:stop-pd.Timedelta(days=1)]
    assert rgo.index.equals(pd.date_range(start, stop, inclusive="left")) and rgo.rgo.ge(0).all()
    np.testing.assert_allclose(rgo.rgo, rgo.north + rgo.south)

    paired = images.dropna(subset=["mask", "catalogue"])
    coverage = pd.DataFrame({"catalogue_images": cat.groupby(cat.index.year).size(),
                             "mask_images": masks.groupby(masks.index.year).size(),
                             "exact_pairs": paired.groupby(paired.index.year).size()})
    # Post-hoc sensitivity to catalogue timestamps ending in :59.
    rounded = cat.rename("catalogue").copy()
    minutes = rounded.index.round("min")
    assert minutes.is_unique and (np.abs((minutes - rounded.index).total_seconds()) <= 1).all()
    rounded.index = minutes
    within_second = masks.join(rounded, how="inner")
    positive = within_second.loc[within_second.catalogue > 0].copy()
    positive["ratio"] = positive["mask"] / positive.catalogue
    # Descriptive follow-up cases, retained in all main estimates.
    flags = positive.loc[~positive.ratio.between(0.9, 1.1), ["mask", "disk", "catalogue", "ratio"]].copy()
    by_time = spots.assign(time=spots.time.dt.round("min"))
    flags["spot_rows"] = by_time.groupby("time").size().reindex(flags.index)
    duplicates = by_time.loc[by_time.duplicated()].groupby("time").size()
    flags["extra_identical_rows"] = duplicates.reindex(flags.index, fill_value=0)
    flags.to_csv(HERE / "mask19_cases.csv", index_label="mask_time")
    monthly, annual = [], []
    for sample, frame, cols in [("matched", paired, ["mask", "catalogue"]),
                                ("one_second", within_second, ["mask", "catalogue"]),
                                ("disk_check", within_second.dropna(subset=["disk"]), ["mask", "catalogue", "disk"])]:
        days = frame[cols].groupby(frame.index.normalize()).mean().join(rgo.rgo)
        assert days.rgo.notna().all()
        means = days.resample("MS").mean()
        assert len(means) == 36 and means.notna().all().all()
        n = days.resample("MS").size()
        monthly.append(means.assign(sample=sample, days=n))
        years = means.groupby(means.index.year).sum()
        for col in cols:
            years[col + "_rgo"] = years[col] / years.rgo
        years["mask_catalogue"] = years["mask"] / years.catalogue
        years["used_images"] = frame.groupby(frame.index.year).size()
        rel = frame["mask"].div(frame.catalogue.where(frame.catalogue > 0))
        years["image_ratio_median"] = rel.groupby(frame.index.year).median()
        years["image_ratio_q05"] = rel.groupby(frame.index.year).quantile(.05)
        years["image_ratio_q95"] = rel.groupby(frame.index.year).quantile(.95)
        years["days"] = n.groupby(n.index.year).sum()
        years["min_month_days"] = n.groupby(n.index.year).min()
        annual.append(years.join(coverage).assign(sample=sample))
    pd.concat(monthly).to_csv(HERE / "mask19_months.csv", index_label="month")
    years = pd.concat(annual)
    years.to_csv(HERE / "mask19_years.csv", index_label="year")
    print(years.round(4).to_string())
    print("Visible hemisphere in millionths, min-max:", masks.visible.min(), masks.visible.max())
    print("Images with off-limb pixel centres:", masks.outside.gt(0).sum())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mask-dir", type=Path, default=DATA / "koso-v2")
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    analyze(args.mask_dir, args.fetch)
