"""Was A in the 2003 CFHT triplet used to recover S/2003 J 24?"""

import sys
from urllib.request import Request, urlopen

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io.fits import Header
from positions import epochs, sky
from predict import path, predict
from records import CACHE, mpec_rows, save


def run(download):
    rows = next(
        lines for item, _, lines in mpec_rows() if item["fullname"] == "2021-V333"
    )
    published = [x for x in rows if x[15:25] == "2003 02 24"]
    results = []
    spline = path()
    for n, line, t in zip(
        (691381, 691385, 691391), published, epochs(published), strict=True
    ):
        url = f"https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/data/pub/CFHT/{n}p.fits.fz"
        file = CACHE / f"{n}.hdr"
        if download:
            with urlopen(
                Request(url, headers={"Range": "bytes=0-28799"}), timeout=45
            ) as src:
                file.write_bytes(src.read(28800))
        h = Header.fromstring(file.read_bytes())
        center = SkyCoord(h["RA"], h["DEC"], unit=("hourangle", "deg"))
        mjd = h["MJDATE"] + h["EXPTIME"] / 172800
        a = SkyCoord(*predict(spline, np.array([mjd]), "T14")[0], unit="deg")
        j24 = sky([line])[0]
        results.append(
            {
                "url": url,
                "run": h["RUNID"],
                "field": h["OBJECT"],
                "center_deg": [center.ra.deg, center.dec.deg],
                "mid_mjd": mjd,
                "seconds_from_J24_observation": float((mjd - t) * 86400),
                "J24_from_center_deg": j24.separation(center).deg,
                "A_from_center_deg": a.separation(center).deg,
                "A_from_J24_deg": a.separation(j24).deg,
            }
        )
    save("field.json", results)


if __name__ == "__main__":
    run(sys.argv[1:] == ["--download"])
