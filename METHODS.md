# Methods and limitations

## Orbit search

I asked Codex to explore public archives. It downloaded the [MPC Isolated Tracklet File](https://minorplanetcenter.net/iau/ITF/itf.txt.gz) on 16 December 2026 and grouped measurements by submission name, observatory and time. The file contained 8,935,754 lines. The [reader](orbit/read.cpp) kept 8,835,047 observations from 1990 onward under its observation-type selection and grouped them into 2,493,979 short tracks. The [Jupiter subset](orbit/pool.mpc.gz) contains 3,098 positions in 1,193 tracks near Jupiter with plausible angular speeds.

Codex compared 164 groups from December 2024 with 30 from January 2026. For each starting track it sampled distance and radial velocity, propagated bound trial states under Jupiter, solar and Saturn gravity, then optimized promising pairs. We inspected earlier matches and chose the extra IDs in [seeds.json](orbit/seeds.json). The [extension results](orbit/extensions.json) include the nearest alternatives at each step. The search also covered other dates. We selected A after looking at several candidates.

For a check on accidental matches, we compared 14 two-season fits below 0.32″ RMS with 657 earlier tracks. Both matches within 3″ belonged to A. We then rotated the earlier sky offsets about Jupiter in one-degree increments. We found no matches within 3″ at any of the [359 other angles](orbit/controls.json). Rotating the offsets also changes the coverage of the survey fields, which limits the usefulness of this comparison for estimating chance matches.

## Final fit

We refit the 16 positions with equal weight in the two sky coordinates using [REBOUND](https://rebound.readthedocs.io/) and IAS15. We initialized the Sun and nine planetary systems, including Pluto, from [JPL DE440s](https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/). This point-mass model uses the Jupiter system barycenter. It accounts for the telescope’s position and light travel time. It omits Jupiter’s oblateness and the individual Galilean moons.

The [state vector](orbit/fits.json) is relative to the Jupiter system barycenter at JD 2460647.5581223257 TDB, in ICRF axes. The first three components are in au and the last three in au/day. At this epoch the osculating semimajor axis is 24.29 million km, eccentricity 0.283 and inclination 164.22° to the J2000 ecliptic. Solar perturbations change those elements over time.

The [residuals](tables/observations.csv) are calculated minus observed, with the right ascension difference multiplied by cos(dec). The largest radial residual is 0.579″. For each omitted season we started the optimizer from the full solution. We obtained 3.55″ RMS for 2003, 0.31″ for 2021, 0.52″ for 2024 and 0.27″ for 2026. Initializing this way favors the selected solution. We have yet to exclude every competing revolution count or fit the full range of heliocentric alternatives.

## Archive selection

The [65 exposures](tables/exposures.csv) cover selected times and fields around Jupiter. We initially chose July 2010 and August–September 2011 as the primary CFHT tests. We added the 2003 and 2007 sets after looking at the primary results. Two large CFHT queries reached a row limit. Of the 32 DECam pointings in [chile.csv](orbit/recovery/chile.csv), we examined six. The first three influenced the choice of later fields. The observing station codes for Cerro Tololo differ between the original calculation (807) and the review (W84).

The sky position in CFHT 934982p fell on bias columns, outside the active detector. The DECam exposure on 25 March 2017 fell in a gap. Of the 63 remaining frames, one on 24 March contained a stationary source at the expected location. We excluded it from the Chile stack. The [background checks](orbit/recovery/neon/forensic_check.json) also flag potential contamination in July 2010 and August 2011.

## Image measurements

For the first reduction we registered each CCD against Gaia DR3, propagated stellar proper motions, subtracted the background and applied a difference of two Gaussian filters. We evaluated [local contrast](orbit/recovery/scores.csv) at the predicted position. We kept the original coordinates fixed throughout that test.

In [the 2011 date test](orbit/recovery/diagnostics.json), we paired five nights with five predicted positions in all 120 possible orders. We gave each night the same weight. The actual dates scored 2.697 and the next highest pairing scored 2.570. An additional [test across 16 nights](orbit/recovery/persistence.json) used overlapping pixel offsets. Both checks were exploratory.

On 23 March 2017, the two positions in [the DECam images](orbit/recovery/chile-check.json) scored 3.39 and −0.41 in the first exposure, then 0.13 and 2.68 in the second. These numbers measure contrast against nearby pixels. Background stars can produce much higher values.

## Blinded review

Gemini 4 Neon received [the four original tracklets and exposure lists](orbit/recovery/review.zip). It performed a separate orbit search, using a Jupiter quadrupole approximation that includes the Galilean moons and assumed errors of 0.40″ for the older measurements and 0.15″ for the later ones. The [review fit](orbit/recovery/neon/orbit_search.json) has 0.241″ RMS per coordinate, equivalent to 0.341″ radial RMS. The median angular difference between the two [prediction sets](orbit/recovery/neon/comparison.json) was 0.046″.

Neon saved its predictions and decision rules locally before examining the pixels. The [original records](https://github.com/adonis-singh/jovian-candidate/releases/download/v1.0.0/protocols.zip) include those files and their SHA-256 digests. The digests allow byte comparisons. The dates come from local records. The review and the initial analysis shared the input observations, the choice of fields, IAS15 and DE440s.

For the review, Neon resampled the images onto tangent planes and masked stars, cosmic rays and stationary sources. It combined images using weights based on the sky noise, seeing and photometric zero point. It applied a Gaussian matched filter and searched a region with a minimum radius of 1.5″ around each prediction. It measured a center for the combined image at a reference time near the middle of the run. The [stack centers](tables/stack-centers.csv) are correlated estimates from overlapping sets. Use only one row per run for an orbit fit.

| Frames combined | Local peak S/N | Highest of 100 controls | Added to review refit |
|---|---:|---:|---|
| 25 CFHT images in July 2010 | 3.74 | 2.47 | No |
| 7 CFHT images in 2011 | 6.36 | 4.86 | Yes |
| 4 DECam images in 2017 | 7.08 | 6.57 | Yes |

Neon set a minimum stack S/N of 5.5 and checked source width, motion, split halves, the largest single-frame flux contribution and controls. The 2011 and 2017 controls used other motion rates. The 2010 controls shuffled times within nights. Neon adjusted masks and selected cleaner subsets after inspecting the fields. In the [review output](orbit/recovery/neon/clean_confirm_and_refit.json), the word `CONFIRMED` refers only to the reviewer’s image criteria. Formal satellite identification remains open.

Excluding 31 August reduces the 2011 S/N to 5.90. March 23 alone gives 5.92 and March 24 alone gives 2.94. We inspected July 2010 before fitting the two stronger epochs. The 2010 feature falls below the threshold even though it lies close to the updated orbit. We left it out of that refit. The original 16-position orbit excludes all archival images.

## Catalog checks

We compared each of the 16 positions with nominal trajectories in JPL’s JUP347, JUP348 and JUP349 kernels. The [closest prediction](orbit/crosscheck.csv) was about 313″ away. The 108 kernel targets include an additional trajectory identified as 55524 in [JUP347](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/satellites/jup347.cmt). The [Horizons comparison](orbit/recovery/neon/comparison.json) used geocentric positions at four dates. We received no positions for 11 targets on the first attempt. We [retrieved those separately](orbit/recovery/neon/horizons-recheck.json). The nearest nominal position among the 115 satellites was about 315″ away.

We also checked [23,270 published directions](orbit/priority/live.json) for the 107 irregular Jovian satellites in the MPC archive from 1997 onward. The closest recorded position to the geocentric prediction was 107″ away, for Carme in March 2017. This comparison covers different times from the four-date Horizons check. [All 16 exposure times](orbit/priority/same_times.csv) have other moon measurements at the same observatory. On 6 February 2003 the observers recorded S/2003 J 10 about 365″ from A at both timestamps.

On 17 December 2026, [WAMO](orbit/priority/wamo.json) returned status I for each exact record. We also got status I for the [control tracklet](orbit/control.mpc), which fits S/2017 J 11 within 0.80″. A researcher could already know the orbit of an object that still appears in the isolated file.

We checked [117 circulars](orbit/priority/circulars.csv) by machine. The MPC server refused a request for 2000-Y16. Our initial search missed a public match in the [Jovian Moon Hunt repository](https://github.com/thunkii/jovian-moon-hunt).

## JMRD258

Sam Deen and collaborators had already identified JMRD258 in the 2003 data. They [report submitting their astrometry on 15 December 2026](https://github.com/thunkii/jovian-moon-hunt/blob/eb61e440e661c0071d424055a27bac0bc2005eb7/README.md). Maia K [posted the repository link](https://groups.io/g/mpml/message/42484) on 16 December at 20:46 UTC. We committed the 16-position IAS15 fit locally at 22:55 UTC that evening.

David J. Alba identified the match. I compared the [ten rows available on 16 December](https://github.com/thunkii/jovian-moon-hunt/blob/eb61e440e661c0071d424055a27bac0bc2005eb7/data/astrometry/jmrd_all_combined.txt#L381-L390) with the [eleven available on 17 December](https://github.com/thunkii/jovian-moon-hunt/blob/7b146771687be70d3e6ec963a1f33cdf186f87d0/data/astrometry/jmrd_all_combined.txt#L372-L382). The later file adds a Subaru measurement from 7 March 2003.

Run this from the repository root to reproduce the comparison.

```sh
uv run --locked python orbit/jmrd258.py
```

The [script](orbit/jmrd258.py) verifies the hashes of both upstream files and the original v1.0.0 fit. It propagates the unchanged six-component state to each listed time using the T09 and T14 observatory coordinates and light travel time. The [residual table](tables/jmrd258.csv) gives the source line numbers and calculated minus observed offsets in arcseconds. The east component includes the cosine of declination.

The first three timestamps match rows 1–3 of [A.mpc](orbit/A.mpc) within one second. The original Maunakea records use code 568 and the newer reductions use T09. I treat them as the same exposures. The other eight positions were outside the original orbit fit. We had previously inspected three of those exposures from 24 February as an image check. The comparison therefore does not constitute eleven new independent detections.

For the [separate refit](orbit/jmrd258.json), I used one 2003 reduction throughout. I omitted all four original 2003 measurements, including a fourth observation with a different timestamp. I fit the eleven JMRD258 positions followed by the twelve MPC positions from 2021 onward, starting from the original orbit with equal coordinate weights. The residuals follow that order. The original solution, archival tests and review results remain unchanged.

## Reproduction

Run these commands from the repository root with [uv](https://docs.astral.sh/uv/). We tested with Python 3.12 on Linux. The main command downloads DE440s from JPL, checks its SHA-256 digest and writes it under `cache/`. It leaves the archived results unchanged.

```sh
uv run --locked python reproduce.py
```

This refits the original positions starting from the supplied seed. It recomputes both sets of sky predictions, checks the comparison against the archived tables, repeats the date test and measures the seven review stacks with their original control seeds. It uses [the review propagator](orbit/recovery/neon/engine.py) and saved states for the second orbit. For the second calculation we provide the saved orbit search results and Gaia plate fits. The replay starts from those files.

### Search from the Jupiter subset

With a C++17 compiler and gzip installed, run the following to repeat the two-season sweep and the rotation control. It takes the [saved subset](orbit/pool.mpc.gz) as input. The [full MPC file](https://minorplanetcenter.net/iau/ITF/itf.txt.gz) changes over time. We recorded the [checksums of the original downloads](orbit/sources.sha256). Run the optional commands in a separate clone if you want to keep the archived results intact.

```sh
uv run --locked python orbit/fetch.py
./orbit/replay.sh
```

### Raw images

The included NumPy files contain small sky cutouts. The following optional sequence downloads about 2.5 GB from the telescope archives. It repeats the original calibration against the included Gaia tables. For the review it uses the archived [plate coefficients](orbit/recovery/neon/plates.json) to resample the source pixels, then rebuilds the weighted stacks and the 100 control trials per stack.

```sh
export PYTHONPATH=orbit:orbit/recovery
uv run --locked python orbit/recovery/download.py
uv run --locked python orbit/recovery/measure.py
uv run --locked python orbit/recovery/background.py
uv run --locked python orbit/recovery/chile.py
uv run --locked python orbit/recovery/analysis.py
uv run --locked python orbit/recovery/blink.py
uv run --locked python orbit/recovery/neon/stacks.py --from-fits
uv run --locked python orbit/recovery/neon/compare.py
uv run --locked python orbit/recovery/neon/sky_test.py
uv run --locked python orbit/tables.py
```

Sky coordinates in the tables are in degrees. Times are UTC except for the epochs of the state vectors, which use TDB. The observation table lists east and north residuals in arcseconds. The stack table uses measured minus predicted for `dxi_arcsec` and `deta_arcsec`. The fitted center uncertainty includes a 0.04″ systematic floor. The review used a minimum uncertainty of 0.12″ in its orbit refit. The largest control score is in `ctrl_max`.

### Catalog comparisons

The first pair of commands uses the JPL satellite kernels and the saved observation statuses. The second group queries live MPC services and rewrites the catalog snapshots. New designations and changes to archive files can change those results.

```sh
uv run --locked python orbit/fetch.py moons
uv run --locked python orbit/catalogue.py

export PYTHONPATH=orbit:orbit/recovery
uv run --locked python orbit/priority/records.py --download
uv run --locked python orbit/priority/positions.py
uv run --locked python orbit/priority/live.py --download
uv run --locked python orbit/priority/field.py --download
```

### Video

The [renderer](media/film/movie.py) uses the fitted trajectory and the calibrated cutouts from the first analysis. The left panels show individual exposures. On the right, we shift the images to the predicted positions and compute a weighted average. We mask bright sources uniformly across each frame. This display reduction differs from the review photometry. For the fitted centers and control trials, use [stacks.py](orbit/recovery/neon/stacks.py).

On Linux with FFmpeg, Inter and JetBrains Mono Nerd Font at the paths in [scene.py](media/film/scene.py), run the command below. It downloads the Cassini texture and writes the video to `cache/film/launch.mp4`.

```sh
PYTHONPATH=orbit:orbit/recovery uv run --locked python media/film/movie.py
```

## Data and credits

The original observations come from the [IAU Minor Planet Center](https://minorplanetcenter.net/). We used its [observation archive](https://minorplanetcenter.net/iau/ECS/MPCAT-OBS/MPCAT-OBS.html), [WAMO](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/wamo/) and [near-duplicate service](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/cnd/). The [JPL Solar System Dynamics group](https://ssd.jpl.nasa.gov/sats/) provides the ephemerides and discovery catalog.

We obtained Canada-France-Hawaii Telescope MegaPrime/MegaCam observations through the [Canadian Astronomy Data Centre](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/). The sample includes the CFHT Legacy Survey and programs 10AD95 and 11BD92. CFHT is operated by the National Research Council of Canada, the French CNRS and the University of Hawaii. CEA and CFHT developed MegaPrime/MegaCam. See the [CFHT publication credits](https://www.cfht.hawaii.edu/en/science/Publications/).

The [NOIRLab Astro Data Archive](https://astroarchive.noirlab.edu/) provided DECam images from program 2017A-0367 on the Víctor M. Blanco 4-meter Telescope at Cerro Tololo. We calibrated the fields with [Gaia DR3](https://www.cosmos.esa.int/web/gaia/dr3), produced by ESA’s Gaia mission and the Gaia Data Processing and Analysis Consortium. The opening globe in the video uses [Cassini map PIA07782](https://www.jpl.nasa.gov/images/pia07782-cassinis-best-maps-of-jupiter-cylindrical-map/) from NASA, JPL and the Space Science Institute. We used a separate display stretch for each filtered image in the video. Use the numerical measurements to compare brightness.
