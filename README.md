# A proposed 23-year orbit for JMRD258

**Correction, 17 December 2026.** David J. Alba ([@noemascope](https://x.com/noemascope)) pointed out that Candidate A matches **JMRD258**, a Jovian satellite candidate already reported by Sam Deen and collaborators. I missed their public data in my original search and retract the statement that I found no published match. Credit for the earlier identification belongs to Deen’s team.

Deen [described his search](https://groups.io/g/mpml/message/42481) of archival Subaru images. Maia K [shared the team’s data](https://groups.io/g/mpml/message/42484) on 16 December, before our first orbit fit. The [first public table](https://github.com/thunkii/jovian-moon-hunt/blob/eb61e440e661c0071d424055a27bac0bc2005eb7/README.md) includes ten positions for JMRD258 over 19 days in 2003. The [updated table](https://github.com/thunkii/jovian-moon-hunt/blob/7b146771687be70d3e6ec963a1f33cdf186f87d0/README.md) includes eleven over 29.9 days.

This project proposes that JMRD258 also appears in observations from 2021, 2024 and 2026. I used Codex to search the Minor Planet Center’s Isolated Tracklet File. We linked 16 positions under four IDs before learning about JMRD258. The candidate still needs formal confirmation.

## Comparison with JMRD258

I used the [original orbit](https://github.com/adonis-singh/jovian-candidate/blob/v1.0.0/orbit/fits.json) unchanged to predict the positions at all [eleven observation times](https://github.com/thunkii/jovian-moon-hunt/blob/7b146771687be70d3e6ec963a1f33cdf186f87d0/data/astrometry/jmrd_all_combined.txt#L372-L382). The largest discrepancy was **0.588″** and the radial RMS was **0.425″**.

Three measurements appear to come from the same Subaru exposures as three of the original 16. The other eight agree with the original orbit to a radial RMS of 0.414″. In a separate fit, I replaced our four 2003 positions with the eleven JMRD258 measurements and kept the twelve later positions. The 23 positions fit one retrograde orbit with a radial RMS of **0.211″**.

[Check each position](tables/jmrd258.csv) · [Inspect the separate fit](orbit/jmrd258.json) · [Repeat the comparison](METHODS.md#jmrd258) · [Report an earlier linkage or alternative orbit](https://github.com/adonis-singh/jovian-candidate/issues)

## Original analysis

The original 16-position fit had a radial RMS of 0.336″. We made the figures, ran the blinded review and released the video before comparing our orbit with JMRD258.

[Download the observations](orbit/A.mpc) · [Run a blind check](orbit/recovery/review.zip) · [Watch the 36-second video](https://github.com/adonis-singh/jovian-candidate/releases/download/v1.0.0/launch.mp4)

![Two filtered DECam exposures from Cerro Tololo. Gold marks the predicted sky positions 32 minutes apart.](media/chile.png)

I left these two Chilean exposures out of the fit. For the 32 minutes between them, we predicted 9.39 arcseconds of motion up and to the right. A faint spot appears near each gold mark. The spot in the first image fades into the background at the same coordinates in the second. You can [download the viewer](https://github.com/adonis-singh/jovian-candidate/releases/download/v1.0.0/player.html) to blink between them and turn off the markers.

## Original observations

Each tracklet contains four positions from two nights. The names below are the observers’ submission IDs. I use **A** as a local name for the proposed linkage.

| Submission ID | Dates in UTC | MPC station |
|---|---|---|
| `S85294b` | 5–6 February 2003 | 568 · Maunakea |
| `j4c1111` | 5–6 September 2021 | 568 · Maunakea |
| `j3c023a` | 2–3 December 2024 | T09 · Subaru |
| `j1150c8` | 19–20 January 2026 | 269 · Magellan-Baade |

The MPC [lists Scott Sheppard](https://minorplanetcenter.net/iau/lists/ProgramCodes.txt) for the three later observing programs. The 2003 records omit the program code. Sheppard measured other moons in the same 2003 exposures, as documented in [MPEC 2003-E11](https://minorplanetcenter.net/mpec/K03/K03E11.html) and [MPEC 2003-E29](https://minorplanetcenter.net/mpec/K03/K03E29.html). The observing teams deserve credit for the original measurements.

## Orbit and archival checks

Codex started with the 2024 and 2026 observations and searched earlier tracks. The first position on each September 2021 night was within 2.4″ of the projection. With those measurements included, we predicted the first position on each February 2003 night to within 3.2″. We selected these matches during the search, so they count as part of the fit.

![Model viewed from ecliptic north. Gold dots mark the four seasons used in the fit. Teal dots mark two seasons checked separately.](media/orbit.png)

I gave a fresh Gemini 4 Neon agent the 16 positions and 65 preselected exposure IDs. I withheld the fitted orbit, predicted coordinates and marked images. Neon wrote its own fitting code and recorded predictions before examining the images. The two calculations agreed to within 0.087″ on all 65 exposures. Both used the same observations, the DE440s planetary ephemeris and the IAS15 integrator.

Neon shifted the images to align the predicted positions and averaged them. The strongest signals came from seven CFHT images in 2011 and four DECam images in 2017. The July 2010 signal fell below the review threshold. One March 2017 exposure overlapped a stationary source, so we excluded it.

![CFHT images on 3 and 5 September 2011. The circles mark the predicted positions and the dashed line traces the apparent path from Hawaii. The second spot is weaker.](media/hawaii.png)

Neon searched a small area around each prediction and adjusted the masks after inspecting the images. We have no calibrated false-alarm probability for the full search. See [methods and limitations](METHODS.md) for the rejected images and control tests.

## Check the result

For an independent fit, start with [review.zip](orbit/recovery/review.zip). It contains the MPC records and archive identifiers without the solution. We chose the fields using the original orbit.

For a replay, install [uv](https://docs.astral.sh/uv/) and run these commands from a terminal. The first run downloads the Python dependencies and a 33 MB JPL ephemeris.

```sh
git clone https://github.com/adonis-singh/jovian-candidate.git
cd jovian-candidate
uv run --locked python reproduce.py
```

To run just the image tests from the included cutouts, use `uv run --locked python reproduce.py --images-only`. The [reproduction guide](METHODS.md#reproduction) also covers the search, full telescope files and catalog comparisons.

| File | Contents |
|---|---|
| [Original MPC records](orbit/A.mpc) | All 16 lines in the 80-column format |
| [Observations and residuals](tables/observations.csv) | Times, station codes, sky coordinates, observation IDs and residuals |
| [Orbit fit](orbit/fits.json) | Cartesian state, elements and tests omitting one season at a time |
| [Archive exposures](tables/exposures.csv) | Both predictions, detector coverage and exclusions for all 65 frames |
| [Measured stack centers](tables/stack-centers.csv) | Positions, uncertainties, frame IDs and overlapping subsets |
| [Known-moon comparisons](orbit/crosscheck.csv) | Nearest JPL prediction for each observation and a known control |
| [Review results](orbit/recovery/neon/) | Original predictions, fitted states, image measurements and controls |

Aditya Singh · 17 December 2026
