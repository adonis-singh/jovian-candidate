"""Public CFHT Elixir CCD downloads from CADC."""

import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

HERE = Path(__file__).parent


def grab(r):
    n, ext = r["exposure"], r["ext"]
    path = Path(f"cache/{n}_{ext}.fits")
    if path.exists():
        return
    url = (
        f"https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/data/pub/CFHT/{n}p.fits.fz?"
        + urlencode({"cutout": f"[{ext}]"})
    )
    with urlopen(url, timeout=140) as f:
        raw = f.read()
    path.write_bytes(raw)
    print(n, ext, len(raw), flush=True)


if __name__ == "__main__":
    Path("cache").mkdir(exist_ok=True)
    rows = [
        r
        for f in ("targets.csv", "spring.csv", "summer.csv")
        for r in csv.DictReader((HERE / f).open())
    ]
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(grab, rows))

    # Separate Chile selection. Use only one processing version of each exposure.
    import hashlib
    from shutil import copyfileobj

    fields = list(csv.DictReader((HERE / "chile.csv").open()))
    for i in [1, 2, 3, 6, 11, 12]:
        key = fields[i - 1]["md5"]
        path = Path(f"cache/de{i}.fz")
        if not path.exists():
            with (
                urlopen(
                    f"https://astroarchive.noirlab.edu/api/retrieve/{key}/", timeout=600
                ) as src,
                path.open("xb") as f,
            ):
                copyfileobj(src, f)
        with path.open("rb") as f:
            if hashlib.file_digest(f, "md5").hexdigest() != key:
                raise ValueError(path)
