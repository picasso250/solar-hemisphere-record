"""Cycle 23 DPD group tracks and central-meridian event timing (UT)."""
import argparse
from collections import defaultdict
from datetime import datetime, timedelta
from itertools import groupby

import numpy as np
import pandas as pd

from dpd_cycle23 import DATES, HERE, inputs
from hemisphere_timing import quartiles

START = datetime(1996, 8, 1)
STOP = datetime(2008, 12, 1)
GAPS = (24, 48, 72)


def north(lat):
    return 0.5 if lat == 0 else float(lat > 0)


def observations(paths):
    """Return valid exposures, including valid spotless exposures and padding."""
    for path in paths:
        with path.open(encoding="ascii") as f:
            for key, lines in groupby((s for s in f if s[0] in "dg"), key=lambda s: s[2:21]):
                header = next(lines)
                assert header[0] == "d"
                station, disk = header[22:26], int(header[53:58])
                rows = []
                total = 0
                for s in lines:
                    assert s[0] == "g"
                    gid = s[22:28].strip()
                    area, lat, cmd = int(s[53:58]), float(s[59:65]), float(s[73:79])
                    total += area
                    if lat == 999999:
                        assert area == 0 and cmd == 999999
                        continue
                    assert gid.isalnum() and abs(lat) <= 90 and abs(cmd) <= 180
                    rows.append((gid, lat, cmd))
                if station != "NNNN" and total == disk:
                    assert len({r[0] for r in rows}) == len(rows)
                    yield datetime.strptime(key, "%Y %m %d %H %M %S"), rows


def describe_track(gid, part, rows):
    first, last = rows[0][0], rows[-1][0]
    cmds = [p[2] for p in rows]
    candidates = []
    for i, (t, lat, cmd) in enumerate(rows):
        if cmd == 0:
            candidates.append((t, lat, 0.0))
        elif i > 0 and rows[i-1][2] < 0 < cmd:
            t0, lat0, cmd0 = rows[i-1]
            fraction = -cmd0 / (cmd - cmd0)
            dt = t - t0
            candidates.append((t0 + dt * fraction, lat0 + fraction * (lat-lat0),
                               dt.total_seconds() / 3600))
    category = "east_only" if max(cmds) < 0 else "west_only" if min(cmds) > 0 else "ambiguous"
    rec = dict(group_id=gid, part=part, first=first, last=last, first_lat=rows[0][1],
               located_days=len({r[0].date() for r in rows}), observations=len(rows),
               min_cmd=min(cmds), max_cmd=max(cmds), category=category, matches48=0)
    for gap in GAPS:
        eligible = [p for p in candidates if p[2] <= gap]
        rec[f"t{gap}"], rec[f"lat{gap}"], rec[f"gap{gap}"] = eligible[0] if eligible else (pd.NaT, np.nan, np.nan)
        if gap == 48 and eligible:
            rec["category"] = "crossing"
            rec["matches48"] = len(eligible)
    return rec


def extract(fetch):
    tracks = defaultdict(list)
    counts = []
    for t, rows in observations(inputs(fetch)):
        n = sum(north(lat) for gid, lat, cmd in rows)
        counts.append((t, n, len(rows)-n))
        for gid, lat, cmd in rows:
            tracks[gid].append((t, lat, cmd))
    exposures = pd.DataFrame(counts, columns=["time", "groups_n", "groups_s"]).set_index("time")
    audit = exposures.resample("D").mean().reindex(DATES)
    audit["exposures"] = exposures.groups_n.resample("D").count().reindex(DATES)
    previous = pd.read_csv(HERE / "dpd23_daily.csv", index_col="date", parse_dates=["date"])
    pd.testing.assert_frame_equal(audit, previous[audit.columns], check_freq=False)
    descriptions = []
    for gid, records in tracks.items():
        records.sort()
        cuts = [i for i in range(1, len(records)) if records[i][0]-records[i-1][0] > timedelta(days=14)]
        for part, (a, b) in enumerate(zip([0]+cuts, cuts+[len(records)]), 1):
            descriptions.append(describe_track(gid, part, records[a:b]))
    return pd.DataFrame(descriptions), audit.groups_n.resample("MS").count()


def summarize(tracks, days):
    summaries, monthly = [], []
    def measure(label, frame, time, lat):
        events = frame.loc[(frame[time] >= START) & (frame[time] < STOP)]
        weight_n = events[lat].map(north)
        pairs = pd.DataFrame({"n": weight_n, "s": 1-weight_n})
        block = pairs.groupby(events[time].dt.to_period("M")).sum()
        block.index = block.index.to_timestamp()
        block = block.reindex(days.index, fill_value=0)
        assert block.sum().sum() == len(events)
        monthly.append(block.assign(sample=label, valid_days=days))
        for weight, masses in [("per_valid_day", block.div(days, axis=0)), ("events", block)]:
            if (block.sum() == 0).any():
                n = s = np.full(3, np.nan)
            else:
                n, s = map(quartiles, masses.to_numpy().T)
            lag = n-s
            summaries.append(dict(sample=label, weighting=weight, n=weight_n.sum(),
                                  s=len(events)-weight_n.sum(), lag25=lag[0], lag50=lag[1],
                                  lag75=lag[2], width_n=np.ptp(n), width_s=np.ptp(s),
                                  width_diff=np.ptp(n)-np.ptp(s)))
    for gap in GAPS:
        measure(f"cross_{gap}h", tracks, f"t{gap}", f"lat{gap}")
    measure("all_first", tracks, "first", "first_lat")
    measure("no_cross_first", tracks[tracks.category != "crossing"], "first", "first_lat")
    for category, subset in tracks.groupby("category"):
        measure(category+"_first", subset, "first", "first_lat")
    # Exploratory catalogue-selection check after the planned comparisons.
    numeric = tracks.group_id.str.isdecimal()
    for label, subset in [("numeric", tracks[numeric]), ("suffix", tracks[~numeric])]:
        measure(label+"_first", subset, "first", "first_lat")
        measure(label+"_cross48", subset, "t48", "lat48")
    return pd.DataFrame(summaries), pd.concat(monthly)


def run(fetch):
    tracks, days = extract(fetch)
    # Keep both boundary-straddling tracks and their out-of-window positions.
    tracks = tracks[(tracks["last"] >= START) & (tracks["first"] < STOP)].copy()
    result, monthly = summarize(tracks, days)
    tracks.sort_values(["first", "group_id"]).to_csv(HERE / "dpd23_tracks.csv", index=False)
    result.to_csv(HERE / "dpd23_passage_results.csv", index=False)
    monthly.to_csv(HERE / "dpd23_passage_monthly.csv")
    print(result[result.weighting == "per_valid_day"].round(3).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    run(parser.parse_args().fetch)
