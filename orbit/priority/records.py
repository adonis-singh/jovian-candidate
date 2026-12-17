"""Public MPC records and original submission context. Run from repository root."""

import csv
import hashlib
import json
import re
import shutil
import sys
import time
from collections import Counter
from pathlib import Path
from urllib.request import Request, urlopen

HERE = Path(__file__).parent
CACHE = Path("cache/priority")
A = (HERE.parent / "A.mpc").read_text().splitlines()
CONTROL = (HERE.parent / "control.mpc").read_text().splitlines()
BASE = "https://minorplanetcenter.net"
DAILY = ("05", "09", "13", "16", "27")
SOURCES = {
    **{f"dou{n}": f"/mpec/K26/K26C{n}.html" for n in DAILY},
    "programs": "/iau/lists/ProgramCodes.txt",
    "sat.gz": "/iau/ECS/MPCAT-OBS/SatObs.txt.gz",
    "itf.gz": "/iau/ITF/itf.txt.gz",
    "removed.dat": "/iau/obsalt/removed_obs.dat",
    "delete.dat": "/iau/obsalt/todelete.dat",
}


def read(name):
    return json.loads((CACHE / name).read_text())


def save(name, value):
    (HERE / name).write_text(json.dumps(value, indent=2) + "\n")


def api(name, payload, endpoint="wamo"):
    req = Request(
        "https://data.minorplanetcenter.net/api/" + endpoint,
        method="GET",
        headers={"Content-Type": "application/json"},
        data=json.dumps(payload).encode(),
    )
    with urlopen(req, timeout=100) as response:
        (CACHE / name).write_bytes(response.read())


def observations(name):
    d = read(name)
    assert not d["malformed"] and not d["not_found"]
    return [x for item in d["found"] for group in item.values() for x in group]


def circulars():
    results = read("mpec")["results"]
    return results["%JUPITER%"] + results["S/% J %"]


def duplicates():
    # Use published J 10 directions from the same night as a positive control.
    published = [
        x["obs80"]
        for x in observations("alt")
        if x["status"] == "P" and x["obs80"][15:25] == "2003 02 06"
    ]
    assert len(published) == 2
    api(
        "cnd",
        {
            "obs": A + CONTROL + published,
            "time_separation_s": 60,
            "angle_separation_arcsec": 10,
        },
        "cnd",
    )


def download():
    CACHE.mkdir(parents=True, exist_ok=True)
    for name, url in SOURCES.items():
        with urlopen(BASE + url, timeout=240) as src, (CACHE / name).open("wb") as out:
            shutil.copyfileobj(src, out)
    api("exact", A)
    api("ctrl", CONTROL)
    api("blocks", sorted({x["submission_block_id"] for x in observations("exact")}))
    api("alt", ["S85294 568", "S85294b 568"])
    duplicates()
    api(
        "mpec",
        {
            "terms": [
                "S/% J %",
                "%JUPITER%",
                "%JOVIAN%",
                *sorted({x[:12].strip() for x in A}),
            ]
        },
        "mpecs",
    )
    for item in circulars():
        if item["fullname"] == "2000-Y16":  # HTTP 403, predates all input epochs
            continue
        url = item["link"].replace("www.minorplanetcenter", "minorplanetcenter")
        with urlopen(url, timeout=45) as src:
            (CACHE / (item["fullname"] + ".html")).write_bytes(src.read())
        time.sleep(0.5)


def mpec_rows():
    for item in circulars():
        name = item["fullname"]
        if name == "2000-Y16":
            yield item, None, []
            continue
        raw = (CACHE / (name + ".html")).read_bytes()
        page = re.sub("<[^>]*>", "", raw.decode("latin1"))
        lines = [
            x
            for x in page.splitlines()
            if re.match(r"^.{14}[CSB ](?:19|20)\d\d \d\d \d\d\.", x)
        ]
        assert lines and all(len(x) == 80 for x in lines), name
        yield item, page, lines


def record():
    queries = {}
    for name, expected in [("exact", A), ("ctrl", CONTROL)]:
        rows = observations(name)
        assert Counter(x["obs80"] for x in rows) == Counter(expected)
        queries[name] = rows
    queries["aliases"] = {
        k: [x for x in v if x["status"] in {"P", "I"}]
        for r in read("alt")["found"]
        for k, v in r.items()
        if k in {"S85294 568", "S85294b 568"}
    }
    save("wamo.json", queries)
    save("duplicates.json", read("cnd"))
    blocks = {}
    for d in read("blocks")["found"]:
        for block, rows in d.items():
            blocks[block] = {
                "candidate_count": sum(x["obs80"] in A for x in rows),
                "statuses": Counter(x["status"] for x in rows),
                "published_designations": Counter(
                    x["iau_desig"] for x in rows if x["status"] == "P"
                ),
            }
    save("submissions.json", blocks)
    used = {x[77:80] + " " + x[13] for x in A if x[13] != " "}
    programs = {
        row[:5]: row[6:]
        for row in (CACHE / "programs").read_text(encoding="latin1").splitlines()
        if row[:5] in used
    }
    assert used == programs.keys()
    save("programs.json", programs)
    with (HERE / "circulars.csv").open("w") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(
            ["id", "title", "url", "astrometric_rows", "literal_track_names"]
        )
        for item, page, lines in mpec_rows():
            tags = sorted({x[:12].strip() for x in A})
            hits = [tag for tag in tags if tag.lower() in page.lower()] if page else []
            writer.writerow(
                [
                    item["fullname"],
                    item["title"],
                    item["link"],
                    len(lines) if page else "HTTP 403",
                    " ".join(hits),
                ]
            )
    hashes = {}
    for name, url in SOURCES.items():
        with (CACHE / name).open("rb") as fp:
            hashes[name] = {
                "url": BASE + url,
                "sha256": hashlib.file_digest(fp, "sha256").hexdigest(),
            }
    save("inputs.json", hashes)


if __name__ == "__main__":
    if sys.argv[1:] == ["--download"]:
        download()
    record()
