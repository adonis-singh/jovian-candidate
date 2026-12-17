"""Look for other names on A's path, independent of the reported identifier."""

import csv
import gzip
import re
from datetime import date, timedelta

import numpy as np
from astropy.coordinates import SkyCoord
from predict import path, predict
from records import CACHE, DAILY, HERE, A, mpec_rows, save

START = date(1997, 1, 1)
END = date(2026, 12, 17)
MJD = date(1858, 11, 17)


def time_key(x):
    return x[15:32], x[77:80]


def epochs(lines):
    times = []
    for line in lines:
        y, m, d = line[15:32].split()
        times.append((date(int(y), int(m), 1) - MJD).days + float(d) - 1)
    return np.array(times)


def sky(lines):
    a, b, c = np.array([list(map(float, x[32:44].split())) for x in lines]).T
    u, v, w = np.array([list(map(float, x[45:56].split())) for x in lines]).T
    sign = np.array([-1 if x[44] == "-" else 1 for x in lines])
    return SkyCoord(
        (a + b / 60 + c / 3600) * 15, (u + v / 60 + w / 3600) * sign, unit="deg"
    )


def same_exposures(sat):
    coords = sky(A)
    out = []
    for row, point in zip(A, coords, strict=True):
        others = [s for s in sat if time_key(s) == time_key(row)]
        distances = point.separation(sky(others)).arcsec
        i = distances.argmin()
        out.append(
            [
                row[:12].strip(),
                *time_key(row),
                len(others),
                others[i][:12].strip(),
                round(distances[i], 3),
            ]
        )
    with (HERE / "same_times.csv").open("w") as fp:
        writer = csv.writer(fp, lineterminator="\n")
        writer.writerow(
            [
                "tag",
                "utc",
                "station",
                "other_positions",
                "nearest_packed_id",
                "separation_arcsec",
            ]
        )
        writer.writerows(out)


def screen(spline, rows):
    predicted = SkyCoord(*predict(spline, epochs(rows)).T, unit="deg")
    distance = sky(rows).separation(predicted).arcsec

    def record(i):
        return {"arcsec": round(float(distance[i]), 4), "mpc": rows[i]}

    order = np.argsort(distance)
    return {
        "evaluated": len(rows),
        "nearest": record(order[0]),
        "within_10_arcsec": [record(i) for i in order if distance[i] < 10],
        "nearest_outside_10": record(next(i for i in order if distance[i] >= 10)),
    }


def daily_positions(spline):
    # Fast reject for the large files. Verify daily motion against 6-hour samples.
    mjd = np.arange((START - MJD).days, (END - MJD).days + 1, 0.25)
    ra, dec = predict(spline, mjd).T
    continuous = np.unwrap(ra, period=360)
    assert np.abs(np.diff(continuous)).max() < 0.2 and np.abs(np.diff(dec)).max() < 0.2
    return {
        (START + timedelta(days=i)).strftime("%Y %m %d").encode(): (float(a), float(b))
        for i, (a, b) in enumerate(zip(ra[::4], dec[::4], strict=True))
    }


def large_file(spline, grid, filename):
    count = 0
    selected = []
    opener = gzip.open if filename.endswith(".gz") else open
    with opener(CACHE / filename, "rb") as fp:
        for x in fp:
            # Exclude continuation records containing observer vectors.
            if x[14:15] not in (b"C", b"S", b"B", b" ", b"V", b"c") or x[44:45] not in (
                b"+",
                b"-",
            ):
                continue
            center = grid.get(x[15:25])
            if center is None:
                continue
            count += 1
            dec = int(x[45:47]) * (-1 if x[44:45] == b"-" else 1)
            if abs(dec - center[1]) > 3:
                continue
            ra = int(x[32:34]) * 15 + int(x[35:37]) / 4
            if abs((ra - center[0] + 180) % 360 - 180) <= 3:
                selected.append(x[:80].decode("latin1"))
    return {"screened": count, **screen(spline, selected)}


def run():
    spline = path()
    with gzip.open(CACHE / "sat.gz", "rt") as fp:
        sat = [
            x[:80]
            for x in fp
            if (x[0] == "J" or x[8] == "J") and x[14] != "s" and x[15:19] >= "1997"
        ]
    labels = {x[:5] if x[0] == "J" else x[:12] for x in sat}
    circ = [x for _, _, lines in mpec_rows() for x in lines]
    results = {
        "satobs": {"objects": len(labels), **screen(spline, sat)},
        "circulars": screen(spline, circ),
    }
    daily = []
    for n in DAILY:
        page = re.sub("<[^>]*>", "", (CACHE / f"dou{n}").read_text(encoding="latin1"))
        lines = [
            r
            for r in page.splitlines()
            if re.match(r"^.{14}[CBV](?:19|20)\d\d \d\d \d\d\.", r)
        ]
        assert lines
        daily.extend(lines)
    results["february_daily_updates"] = screen(spline, daily)
    grid = daily_positions(spline)
    for name in ["delete.dat", "removed.dat", "itf.gz"]:
        results[name] = large_file(spline, grid, name)
        print(
            name,
            results[name]["screened"],
            len(results[name]["within_10_arcsec"]),
            flush=True,
        )
    save("positions.json", results)


if __name__ == "__main__":
    run()
