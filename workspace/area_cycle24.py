"""Cycle 24 corrected-area timing. Run offline, or --fetch to restore inputs."""
import argparse
import hashlib
import io

import numpy as np
import pandas as pd
import requests

from hemisphere_timing import DATA, HERE, plt
from silso_cycle24 import measure, series, summary

DAYS = pd.date_range("2008-12-01", "2019-11-30", name="date")
SIDES = ["north", "south"]
DRIVE = "https://drive.usercontent.google.com/download?export=download&confirm=t&id="
ARCHIVE = {
    "mandal/individual_group_areas_1874_Mandal.txt": (
        DRIVE + "1kzh_y71dBl8Ze_P7WwU_p8UH6dXNiT5D",
        "a343c66fbd9fa6d1eab7ba8240b29d7ba9c8fbb4feb5a8ce55d88e4b0c3bec00"),
    "mandal/total_group_areas_1874_Mandal.txt": (
        DRIVE + "1MRi0qn-dVybuzN4RzMJRvvTL308QpOBo",
        "ffa0be3c424b606d9c37f0575873956a6ade77dea1370fd572d0119c2294821a"),
    "hathaway/daily_area.txt": (
        "https://solarcyclescience.com/AR_Database/daily_area.txt",
        "5380635d92136beabee2227923b23586ec88236736c995e5127115e028b959da"),
}


def read_dates(name, columns, fetch):
    path = DATA / name
    url, expected = ARCHIVE[name]
    if path.exists():
        raw = path.read_bytes()
    elif fetch:
        response = requests.get(url, timeout=120)
        response.raise_for_status()
        raw = response.content
    else:
        raise FileNotFoundError(path)
    rows = b"\n".join(line for line in raw.splitlines()
                      if line.strip()[:4].isdigit() and 2008 <= int(line.split()[0]) <= 2019) + b"\n"
    locked = rows if name.startswith("hathaway/") else raw
    if hashlib.sha256(locked).hexdigest() != expected:
        raise ValueError(f"Archive revision differs: {name}")
    if not path.exists():
        path.parent.mkdir(exist_ok=True, parents=True)
        path.write_bytes(raw)
    frame = pd.read_csv(io.BytesIO(rows), sep=r"\s+", names=columns.split())
    frame.index = pd.DatetimeIndex(pd.to_datetime(frame[["year", "month", "day"]]), name="date")
    return frame.loc[frame.index.isin(DAYS)].sort_index()


def mandal_days(fetch):
    group_name, total_name, _ = ARCHIVE
    groups = read_dates(group_name, "year month day time projected area lat lon radial obs", fetch)
    totals = read_dates(total_name, "year month day projected pflag total obs psi psiflag", fetch)
    assert totals.index.is_unique and groups.index.unique().equals(totals.index)
    by_day = groups.groupby(level=0)
    assert by_day.obs.nunique().eq(1).all() and by_day.obs.first().equals(totals.obs)
    assert groups.area.ge(0).all() and totals.total.ge(0).all()
    known = groups.lat.between(-90, 90)
    groups["unlocated"] = (groups.area > 0) & ~known
    groups["spotless_marker"] = groups.lat.eq(999999) & groups.area.eq(0)
    for name, mask in [("north", known & groups.lat.gt(0)),
                       ("south", known & groups.lat.lt(0)), ("equator", groups.lat.eq(0))]:
        groups[name] = groups.area.where(mask, 0)
        groups[f"groups_{name}"] = mask & groups.area.gt(0)
    fields = [*SIDES, "equator", "groups_north", "groups_south", "groups_equator",
              "unlocated", "spotless_marker", "area"]
    days = totals[["total", "obs"]].join(groups[fields].groupby(level=0).sum()).reindex(DAYS)
    days["groups_minus_total"] = days.area - days.total
    days["mixed_marker"] = days.spotless_marker.gt(0) & days.area.gt(0)
    # Calibrated areas in these rows are multiples of 0.01 microhemispheres.
    assert np.allclose(groups.area * 100, np.round(groups.area * 100), rtol=0, atol=1e-7)
    days["status"] = np.select([days.total.isna(), days.unlocated.gt(0),
                                days.groups_minus_total.abs().gt(.005)],
                               ["absent", "missing_latitude", "area_mismatch"], default="valid")
    for key in [*SIDES, "groups_north", "groups_south"]:
        equator = "groups_equator" if key.startswith("groups_") else "equator"
        days[key] += days[equator] / 2
    return days


def compare(name, months):
    result = summary(24, name, measure(months))
    for side in SIDES:
        result[f"{side}_50_75"] = result[f"{side}75"] - result[f"{side}50"]
    result["diff_50_75"] = result["north_50_75"] - result["south_50_75"]
    return result


def run(fetch):
    days = mandal_days(fetch)
    valid = days.status.eq("valid")
    usable_lat = days.unlocated.eq(0)
    dominant = days.loc[valid, "obs"].mode().item()
    kin = valid & days.obs.eq(dominant)
    area = days[SIDES]
    noaa = read_dates("hathaway/daily_area.txt", "year month day total north south", fetch)
    assert noaa.index.equals(DAYS) and noaa[SIDES].ge(0).all().all()
    assert np.allclose(noaa.north + noaa.south, noaa.total)
    silso = series("SN_d_hem_V2.0.csv", True, fetch).reindex(DAYS)
    assert silso[SIDES].ge(0).all().all() and silso.definitive.eq(1).all()

    sets = {
        "mandal_area": area.where(valid, axis=0),
        "mandal_groups": days[["groups_north", "groups_south"]].set_axis(SIDES, axis=1).where(valid, axis=0),
        "mandal_equator_north": area.add(pd.concat([days.equator, -days.equator], axis=1)
                                          .set_axis(SIDES, axis=1) / 2).where(valid, axis=0),
        "mandal_equator_south": area.add(pd.concat([-days.equator, days.equator], axis=1)
                                          .set_axis(SIDES, axis=1) / 2).where(valid, axis=0),
        "mandal_include_mismatch": area.where(usable_lat, axis=0),
        "mandal_drop_mixed_marker": area.where(valid & ~days.mixed_marker, axis=0),
        "mandal_dominant": area.where(kin, axis=0),
        "silso_daily_full": silso[SIDES],
        "silso_daily_matched": silso[SIDES].where(valid, axis=0),
        "noaa_full": noaa[SIDES],
        "noaa_matched": noaa[SIDES].where(valid, axis=0),
    }
    months = pd.DataFrame({"calendar_days": valid.resample("MS").size(),
                           "valid_days": valid.resample("MS").sum(),
                           "dominant_days": kin.resample("MS").sum()})
    results = []
    for name, sample in sets.items():
        means = sample.resample("MS").mean()
        months = months.join(means.add_prefix(name + "_"))
        if means.isna().any().any():
            if name != "mandal_dominant":
                raise ValueError(f"Missing month in {name}")
            continue
        results.append(compare(name, means))
    res = pd.DataFrame(results).set_index("measure")
    days = days.join(noaa[SIDES].add_prefix("noaa_")).join(silso[SIDES].add_prefix("silso_"))
    days.to_csv(HERE / "area24_daily.csv")
    months.to_csv(HERE / "area24_monthly.csv")
    res.to_csv(HERE / "area24_results.csv")

    fig, ax = plt.subplots(figsize=(8, 3.3))
    for j, name in enumerate(["mandal_area", "noaa_full", "silso_daily_full"]):
        for side, offset, color in [("north", .15, "#156085"), ("south", -.15, "#b04624")]:
            points = [res.at[name, f"{side}{q}"] for q in [25, 50, 75]]
            y = 2 - j + offset
            ax.plot([points[0], points[-1]], [y, y], color=color, lw=3, solid_capstyle="butt",
                    label=side.capitalize() if j == 0 else None)
            ax.scatter(points[1], y, s=45, color=color)
    ax.set(yticks=[2, 1, 0], yticklabels=["Mandal area", "USAF/NOAA area", "SILSO count"],
           xlabel="Months since 1 December 2008", title="Cycle 24   |   25% to 75% of activity, with median marked")
    ax.set_ylim(-.55, 2.6)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.grid(axis="x", alpha=.25)
    ax.legend(frameon=False, ncol=2, fontsize=9, loc="upper right")
    fig.tight_layout()
    fig.savefig(HERE / "area24_timing.png", dpi=160)
    plt.close(fig)
    print(pd.crosstab(days.index.year, [days.status, days.obs.fillna(0)]))
    print(res[["north_50_75", "south_50_75", "diff_50_75", "width_diff"]].round(3))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    run(parser.parse_args().fetch)
