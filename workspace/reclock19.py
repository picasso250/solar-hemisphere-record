"""Re-measure isolated cycle-19 mask apertures with both Indian clock conventions."""
import argparse
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from mask19 import DATA, HERE, member
from morph19 import dataset, mask_metrics, surface_pixels, washington
from region19 import distances, inputs


def prepare_exposures(file, catalogue, hours):
    delay = pd.Timedelta(hours=hours)
    masks, spots = [], []
    for time, entries in catalogue.groupby("time"):
        stamp = time.round("min")
        assert abs((stamp - time).total_seconds()) <= 1
        image = dataset(file, stamp)
        if image is not None:
            ut = stamp - delay
            masks.append((ut, surface_pixels(image, (False, 1, 1), ut)))
        spots.append((time - delay, entries))
    assert catalogue.time.drop_duplicates().dt.round("min").is_unique
    return masks, spots


def catalogue_area(exposures, centre):
    areas = []
    for time, spots in exposures:
        elapsed = (time - centre.time).total_seconds() / 86400
        separation = distances(spots.lon.to_numpy(), spots.lat.to_numpy(),
                               centre.lon + 13.2 * elapsed, centre.lat).ravel()
        areas.append(spots.area[separation <= 8].sum())
    return np.mean(areas)


def measure(root, fetch):
    dates, (rg, ko, us) = inputs(fetch)
    base = pd.read_csv(HERE / "region19_regions.csv", parse_dates=["date"]).query("sample == 'primary'").copy()
    assert len(base) == 528 and not base.duplicated(["date", "gid"]).any() and base.date.isin(dates).all()
    base["year"] = base.date.dt.year
    ranked = base.assign(abs_lon=base.lon.abs()).sort_values(["abs_lon", "date"])
    base["once"] = base.index.isin(ranked.drop_duplicates(["year", "gid"]).index)
    records = []
    for year, year_rows in base.groupby("year"):
        with h5py.File(member(root, year, fetch)) as file:
            for day, groups in year_rows.groupby("date"):
                centres = rg[day].set_index("gid")
                clocks = {h: prepare_exposures(file, ko[day], h) for h in (0, 5.5)}
                for group in groups.itertuples():
                    centre = centres.loc[group.gid]
                    usa = washington(us[day], centre)
                    np.testing.assert_allclose(usa["us"], group.usno)
                    for hours, (masks, spots) in clocks.items():
                        indian = catalogue_area(spots, centre)
                        if hours == 0:
                            np.testing.assert_allclose(indian, group.kodai)
                        result = mask_metrics(masks, centre) if len(masks) == len(spots) else {}
                        records.append(dict(year=year, date=day, gid=group.gid, once=group.once,
                                            hours=hours, kodai=indian, exposures=len(spots),
                                            masks=len(masks), **usa, **result))
    df = pd.DataFrame(records)
    df["separation"] = [distances(np.array([m]), np.array([f]), u, g).item()
                        for m, f, u, g in zip(df.mask_ref_lon, df.mask_lat, df.us_ref_lon, df.us_lat)]
    return df


def feature_stats(block):
    k, u = block.big8.sum(), block.us_big.sum()
    totals = block.groupby("gid")[["big8", "us_big"]].sum()
    omitted = ((k - totals.big8) / (u - totals.us_big)) if len(totals) > 1 else pd.Series(dtype=float)
    return dict(group_days=len(block), groups=len(totals), days=block.date.nunique(),
                indian_largest=k, washington_largest=u, pooled=k/u if u else np.nan,
                median_ratio=(block.big8 / block.us_big).median(),
                delete_group_min=omitted.min(), delete_group_max=omitted.max())


def summarize(df):
    coverage, features, weighting = [], [], []
    for (year, hours), block in df.groupby(["year", "hours"]):
        complete = block.dropna(subset=["mask"])
        both = complete.query("kodai > 0 and us > 0")
        for name, rows in [("all", complete), ("dual_catalogue", both)]:
            coverage.append(dict(year=year, hours=hours, sample=name, original=len(block),
                                 missing_masks=len(block)-len(complete), group_days=len(rows),
                                 zero_us=rows.us.eq(0).sum(), zero_catalogue=rows.kodai.eq(0).sum(),
                                 zero_mask=rows["mask"].eq(0).sum(), mask_area=rows["mask"].sum(),
                                 us_area=rows.us.sum(), mask_over_us=rows["mask"].sum()/rows.us.sum()))
        eligible = both.loc[both.us_single & (both.us_big >= .5*both.us) & both.separation.notna()]
        close = eligible.loc[eligible.separation <= 2]
        for name, rows in [("eligible", eligible),
                           *[(f"within_{r}", eligible.loc[eligible.separation <= r]) for r in (1, 2, 3)],
                           ("interior_2", close.loc[close.outer_radius < 7.5]),
                           ("once_2", close.loc[close.once])]:
            features.append(dict(year=year, hours=hours, sample=name, **feature_stats(rows)))
        means = close.groupby("gid")[["big8", "us_big"]].mean()
        dropped = close.loc[~close.once]
        weighting.append(dict(year=year, hours=hours, matched_days=len(close), matched_groups=len(means),
                              group_mean_ratio=means.big8.sum()/means.us_big.sum(),
                              discarded_days=len(dropped), discarded_groups=dropped.gid.nunique(),
                              groups_lost=len(means)-close.loc[close.once, "gid"].nunique(),
                              discarded_ratio=dropped.big8.sum()/dropped.us_big.sum() if len(dropped) else np.nan))
    return pd.DataFrame(coverage), pd.DataFrame(features), pd.DataFrame(weighting)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--mask-dir", type=Path, default=DATA / "koso-v2")
    args = parser.parse_args()
    detail = measure(args.mask_dir, args.fetch)
    area, features, weighting = summarize(detail)
    for name, frame in [("regions", detail), ("areas", area), ("features", features), ("weighting", weighting)]:
        frame.to_csv(HERE / f"reclock19_{name}.csv", index=False, lineterminator="\n")
