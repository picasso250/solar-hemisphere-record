"""Leave one NOAA group out of the cycle 24 hemispheric cumulative area."""
import argparse
import csv
import hashlib

import numpy as np
import pandas as pd
import requests

from area_cycle24 import DATA, DAYS, HERE, SIDES, read_dates
from hemisphere_timing import quartiles

MONTHS = DAYS.to_period("M").unique()
LENGTHS = MONTHS.days_in_month.to_numpy()[:, None]


def records(fetch):
    rows = []
    with (HERE / "noaa24_inputs.csv").open() as manifest:
        for entry in csv.DictReader(manifest):
            path = DATA / "hathaway" / entry["name"]
            if path.exists():
                raw = path.read_bytes()
            elif fetch:
                response = requests.get(entry["url"], timeout=90)
                response.raise_for_status()
                raw = response.content
            else:
                raise FileNotFoundError(path)
            if hashlib.sha256(raw).hexdigest() != entry["sha256"]:
                raise ValueError(f"Archive revision differs: {path}")
            if not path.exists():
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(raw)
            if path.name == "format.txt":
                continue
            for line in raw.decode("ascii").splitlines():
                if not line.strip():
                    continue
                date = pd.Timestamp(int(line[:4]), int(line[4:6]), int(line[6:8]))
                if DAYS[0] <= date <= DAYS[-1]:
                    gid = line[12:20].strip() + line[20].strip()
                    lat, area = float(line[63:68]), int(line[40:44])
                    assert gid.isalnum() and int(line[12:20]) > 0
                    assert -90 <= lat <= 90 and area >= 0
                    rows.append((date, gid, lat, area))
    return pd.DataFrame(rows, columns=["date", "gid", "lat", "area"])


def metrics(monthly):
    assert np.all(monthly >= 0) and np.all(monthly.sum(axis=0) > 0)
    n, s = map(quartiles, monthly.T)
    nw, sw = n[2]-n[1], s[2]-s[1]
    return dict(n50=n[1], n75=n[2], s50=s[1], s75=s[2],
                width_n=nw, width_s=sw, contrast=nw-sw)


def analyze(group, reference, convention):
    group = group.copy()
    eq = 1.0 if convention == "north" else 0.5
    group["north"] = group.area * np.where(group.lat.eq(0), eq, group.lat.gt(0))
    group["south"] = group.area - group.north
    day = group.groupby("date")[SIDES].sum().reindex(DAYS, fill_value=0)
    if convention == "north":
        np.testing.assert_allclose(day * 1.4, reference[SIDES], rtol=0, atol=1e-9)
    ids, idx = np.unique(group.gid, return_inverse=True)
    month_idx = MONTHS.get_indexer(group.date.dt.to_period("M"))
    assert (month_idx >= 0).all()
    cube = np.zeros((len(ids), len(MONTHS), 2))
    np.add.at(cube, (idx, month_idx), group[SIDES].to_numpy())
    totals = cube.sum(axis=0)
    base = metrics(totals / LENGTHS)
    shares = (cube / LENGTHS).sum(axis=1) / (totals / LENGTHS).sum(axis=0)
    results = []
    for gid, part, share in zip(ids, cube, shares):
        m = metrics((totals - part) / LENGTHS)
        results.append(dict(gid=gid, share_n=share[0], share_s=share[1], **m,
                            delta_contrast=m["contrast"]-base["contrast"]))
    all_ids = pd.DataFrame(results).set_index("gid")
    order = np.argsort(-shares[:, 1], kind="stable")
    joint = []
    for k in (0, 1, 3, 5, 10):
        take = order[:k]
        m = metrics((totals - cube[take].sum(axis=0)) / LENGTHS)
        joint.append(dict(k=k, ids=" ".join(ids[take]), share_s=shares[take, 1].sum(), **m))

    # Check the extrema and all nested removals by filtering original rows.
    checks = [([all_ids[col].idxmin()], all_ids.loc[all_ids[col].idxmin()]) for col in ("contrast", "width_s")]
    checks += [([all_ids[col].idxmax()], all_ids.loc[all_ids[col].idxmax()]) for col in ("contrast", "width_s")]
    checks += [(row["ids"].split(), row) for row in joint]
    for remove, expected in checks:
        keep = group.loc[~group.gid.isin(remove)]
        months = keep.groupby("date")[SIDES].sum().reindex(DAYS, fill_value=0).resample("MS").mean()
        for i, prefix in enumerate(("n", "s")):
            v = months.iloc[:, i].to_numpy()
            edges = np.r_[0, v.cumsum()]
            for q in (50, 75):
                t = np.interp(q * edges[-1] / 100, edges, np.arange(len(edges)))
                np.testing.assert_allclose(t, expected[f"{prefix}{q}"], rtol=0, atol=1e-10)
    return all_ids, pd.DataFrame(joint)


def recurrence(group):
    """Post-hoc four-rotation set from Sarkar et al., Fig. 1."""
    group = group.assign(north=group.area.where(group.lat >= 0, 0),
                         south=group.area.where(group.lat < 0, 0))
    cases = {"full": [], "october": ["12192"], "november": ["12209"],
             "four_rotations": ["12172", "12192", "12209", "12237"]}
    output = []
    for case, ids in cases.items():
        assert set(ids).issubset(group.gid)
        daily = group[~group.gid.isin(ids)].groupby("date")[SIDES].sum().reindex(DAYS, fill_value=0)
        monthly = daily.resample("MS").mean()
        if case == "full":
            full_mass = monthly.south.sum()
        share = 1 - monthly.south.sum() / full_mass
        # Hold each month's total contribution fixed while resolving its days.
        weighted_days = daily.div(DAYS.days_in_month.to_numpy(), axis=0)
        np.testing.assert_allclose(weighted_days.resample("MS").sum(), monthly)
        m = metrics(monthly.to_numpy())
        output.append(dict(case=case, ids=" ".join(ids), resolution="month", share_s=share, **m))
        for side, prefix in zip(SIDES, ("n", "s")):
            points = quartiles(weighted_days[side].to_numpy())
            for q, t in zip((50, 75), points[1:]):
                i = int(t)
                d = DAYS[i]
                m[f"{prefix}{q}"] = MONTHS.get_loc(d.to_period("M")) + (d.day-1+t-i) / d.days_in_month
        m["width_n"] = m["n75"] - m["n50"]
        m["width_s"] = m["s75"] - m["s50"]
        m["contrast"] = m["width_n"] - m["width_s"]
        output.append(dict(case=case, ids=" ".join(ids), resolution="day", share_s=share, **m))
    return pd.DataFrame(output)


def run(fetch):
    group = records(fetch)
    reference = read_dates("hathaway/daily_area.txt", "year month day total north south", fetch)
    assert reference.index.equals(DAYS) and reference[SIDES].ge(0).all().all()
    np.testing.assert_allclose(reference.north + reference.south, reference.total, atol=1e-9, rtol=0)
    meta = group.groupby("gid").agg(first=("date", "min"), last=("date", "max"),
                                    days=("date", "nunique"), rows=("date", "size"))
    combined, joint = [], []
    for convention in ("north", "split"):
        loo, nested = analyze(group, reference, convention)
        combined.append(meta.join(loo).assign(equator=convention))
        joint.append(nested.assign(equator=convention))
    pd.concat(combined).to_csv(HERE / "noaa24_leave_one.csv")
    pd.concat(joint).to_csv(HERE / "noaa24_joint.csv", index=False)
    rec = recurrence(group)
    rec.to_csv(HERE / "noaa24_recurrence.csv", index=False)
    print(rec.round(4).to_string(index=False))
    print(pd.concat(joint).round(4).to_string(index=False))
    print(combined[0][["width_s", "contrast", "delta_contrast"]].quantile([0,.01,.05,.5,.95,.99,1]))
    print("Records, zero area, equator, unique days:", len(group), group.area.eq(0).sum(),
          group.lat.eq(0).sum(), group.date.nunique())
    print("Repeated ID-days:", group[group.duplicated(["gid", "date"], keep=False)].to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    run(parser.parse_args().fetch)
