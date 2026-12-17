"""Pack the astrometry and unlabelled exposure IDs, with no calculated sky positions."""

import csv
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

HERE = Path(__file__).parent
note = """Independent review of a proposed Jovian satellite linkage

The attached astrometry is public MPC data collected by the original observing
teams. This is a question about linking their detections. No new designation
is implied. Please retain all four original submission names.

1. Fit viable Jupiter-relative orbits to the 16 positions in input.mpc.
   Include topocentric parallax, light time, solar perturbations and your own
   choice of weighting. Test other revolution counts and known satellites.
2. Before looking at any pixels, record UTC mid-exposure predictions with
   uncertainties and choose a detection statistic and rejection thresholds.
3. Independently download the listed public frames. Use your own astrometric
   reduction and comparison stars. Check moving versus stationary sky,
   detector gaps, chip edges, seeing, nearby sources and time-shuffled controls.
4. Report detections and non-detections, uncertainties, competing solutions and
   any prior designations. Please do not report the original teams' positions
   as new measurements.

The fields were selected using the proposed orbit and overlap the same planet.
The archive references are not a random sample. The expected coordinates and
the first analysis have intentionally been omitted.

MPC source   https://minorplanetcenter.net/iau/ITF/itf.txt.gz  (2026-12-16)
Sites        https://minorplanetcenter.net/iau/lists/ObsCodes.html
CFHT         https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/search/
DECam        https://astroarchive.noirlab.edu/
"""
with ZipFile(HERE / "review.zip", "w", compression=ZIP_DEFLATED) as out:
    out.write(HERE.parent / "A.mpc", "input.mpc")
    out.writestr("review.txt", note)
    ids = [
        r["exposure"] + "p"
        for file in ("spring", "summer", "targets")
        for r in csv.DictReader((HERE / (file + ".csv")).open())
    ]
    out.writestr("CFHT.txt", "\n".join(ids) + "\n")
    fields = list(csv.DictReader((HERE / "chile.csv").open()))
    out.writestr(
        "DECam.txt",
        "\n".join(fields[i - 1]["image"] for i in [1, 2, 3, 6, 11, 12]) + "\n",
    )
