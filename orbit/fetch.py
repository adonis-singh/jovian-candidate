"""Download JPL ephemerides and check each file against the original digest."""

import hashlib
import shutil
import sys
import tempfile
from pathlib import Path
from urllib.request import urlopen

root = Path(__file__).parent
checks = {
    f: sha
    for sha, f in (
        ln.split() for ln in (root / "sources.sha256").read_text().splitlines()
    )
}


def fetch(url, name):
    path = Path("cache") / name
    path.parent.mkdir(exist_ok=True)
    if path.exists():
        with path.open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != checks[name]:
                raise ValueError(f"File mismatch for {path}")
        return
    print(name, flush=True)
    with tempfile.TemporaryFile(dir=path.parent) as temp:
        with urlopen(url, timeout=120) as src:
            shutil.copyfileobj(src, temp)
        temp.seek(0)
        if hashlib.file_digest(temp, "sha256").hexdigest() != checks[name]:
            raise ValueError(f"Upstream data changed at {url}")
        temp.seek(0)
        with path.open("xb") as f:
            shutil.copyfileobj(temp, f)


def planets():
    fetch("https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp", "de440s.bsp")


if __name__ == "__main__":
    planets()
    for group in sys.argv[1:]:
        if group == "moons":
            for n in ("jup347.bsp", "jup348.bsp", "jup349.bsp"):
                fetch("https://ssd.jpl.nasa.gov/ftp/eph/satellites/bsp/" + n, n)
        else:
            raise ValueError(group)
