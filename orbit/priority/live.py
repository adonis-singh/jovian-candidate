"""Cross-check a publication snapshot with current MPC API astrometry for the same moons."""

import gzip
import sys
import time
from collections import Counter

from records import CACHE, api, read, save


def label(x):
    if x[0] == "J":
        return f"Jupiter {int(x[1:4])}"
    return f"S/20{x[6:8]} J {int(x[9:11])}"


def file_name(k):
    return "live-" + k.replace("/", "_").replace(" ", "_")


def snapshot():
    with gzip.open(CACHE / "sat.gz", "rt") as fp:
        return [
            r[:80]
            for r in fp
            if (r[0] == "J" or r[8] == "J") and r[14] != "s" and r[15:19] >= "1997"
        ]


def download():
    for k in sorted({label(x) for x in snapshot()}):
        name = file_name(k)
        api(name, {"desigs": [k], "output_format": ["OBS_DF"]}, "get-obs")
        time.sleep(0.45)


def run():
    from positions import same_exposures, screen
    from predict import path

    original = snapshot()
    counts = Counter(map(label, original))
    merged = []
    by_moon = {}
    for k, n in sorted(counts.items()):
        data = read(file_name(k))[0]["OBS_DF"]
        rows = [
            x["obs80"][:80]
            for x in data
            if x["obs80"][14] != "s" and x["obs80"][15:19] >= "1997"
        ]
        assert rows and all(label(r) == k for r in rows)
        merged.extend(rows)
        by_moon[k] = {"snapshot": n, "live": len(rows)}
    same_exposures(merged)
    extra = Counter(merged) - Counter(original)
    missing = Counter(original) - Counter(merged)
    save(
        "live.json",
        {
            "objects": len(counts),
            "new_or_changed": extra.total(),
            "absent_or_changed": missing.total(),
            "latest": max(x[15:32] for x in merged),
            **screen(path(), merged),
            "by_moon": by_moon,
        },
    )


if __name__ == "__main__":
    if sys.argv[1:] == ["--download"]:
        download()
    run()
