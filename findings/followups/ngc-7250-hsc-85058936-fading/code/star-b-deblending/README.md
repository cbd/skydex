# Separating star B from its neighbours in NGC 7250

This is a follow-up to [Tharindu Jayasinghe's comparison field](https://skydex.org/ngc-7250-hsc-85058936-fading#followup-field-census-control) on [Craig Vander Galien's finding](https://skydex.org/ngc-7250-hsc-85058936-fading). The tested location is 334.573752°, +40.567317° (J2000). The other location, 334.583555°, +40.546721°, is the parent object. The two light curves must stay separate.

## Reproduce

Use Python 3.12 in an isolated environment. From the repository root, run the following commands.

```sh
folder=findings/followups/ngc-7250-hsc-85058936-fading/code/star-b-deblending
python3 -m pip install -r "$folder/requirements.txt"
python3 "$folder/run.py"
```

The first run requests about 607 MB in 312 serial, public HTTPS ranges. It retains about 60 MB locally in `ngc7250-cache`. To change the data directory, set `SKYDEX_DATA`. Repeating with `--offline` fails on missing or changed inputs. Do not disable Python assertions. The code checks product identifiers, clipping bounds, FITS header structure, object versions, exact lengths, hashes of the downloaded spans and hashes of the retained rectangles. A 403, changed ETag or mismatch is an acquisition failure. It provides no evidence about a star.

The output directory defaults to `ngc7250-results`. Compare its `results.json` and `selection.json` to the files here. Inspect the plotted `star-b.png` and the intermediate files if values differ. The output table includes the inputs to every reported summary. Quantities near rounding boundaries may vary by platform. The pseudo-random trials use seeded NumPy generators. No model or remote fitting service is required.

For smaller runs select `--stage primary`, `control`, `detector`, `stress`, `selection`, `figure`, or `combine`. Primary creates `references.json` for the detector check and `figure-input.json` for the renderer. Control, selection and stress run independently. Selection writes its own supplementary table. Combine reads the four numerical outputs. The primary stage alone uses the eight HST visit images and one Webb image. Only the detector and stress checks need single-exposure files.

## Data and units

* The Hubble data are WFC3/UVIS F814W from programs 12880 (2013) and 14149 (2015), and ACS/WFC F814W from 17079 (2023). The 2015 reference contains just **one visit, two 390 s exposures**. Use each visit once regardless of exposure count.
* The positions come from the 2022-11-05 JWST/NIRCam F115W mosaic in program 1995. F115W identifies peaks in a different band. It supplies no F814W flux. Data are public NASA/ESA Hubble and NASA/ESA/CSA Webb products from the Mikulski Archive for Space Telescopes (MAST) at STScI and its public cloud archive.
* `archive.json` identifies the eight distortion-corrected visit images, Webb mosaic and all 26 charge-transfer-corrected HST input exposures from the drizzle provenance. The bounds are zero-based with excluded upper edges. Coordinates in the results are east and north relative to B on the first HST visit. One mas is 0.001 arcsec.
* Use header PHOTFLAM and PHOTPLAM for HST. For the individual exposures divide electrons by exposure time. Use the Webb pixel solid angle to convert MJy/sr. All fitted fluxes retain their signs. The nJy scale refers to a 0.12 arcsec radius stellar aperture. It is unsuitable for an exact luminosity or a precise recovered fraction.

## How to read the tables

The rows of `primary.summary.epoch_nJy` are central, south and east. Columns are 2013, 2015 and 2023. The four change columns throughout are 2013 minus 2015, 2023 minus 2015, first two late visits minus 2015, last two minus 2015. A positive value in the first column means the source faded. The second measures light that returned.

### Photometry and controls

1. Register visits to the first frame with nearby stars, excluding the target. Hold out every fourth initial match. In `visits.rows[].shift` the entries are matches, retained fits, holdouts, initial east and north shifts, then median and 90th percentile holdout distances in mas. The first visit defines the frame.
2. At each visit fit unsmoothed pixels inside 0.22 arcsec with three independent stellar amplitudes and a tilted sky. Estimate the effective stellar profile at six samples per detector pixel from isolated stars in that visit. The broad aperture throughput correction and the fitted-profile correction are distinct. Select 165 profile standards from 2013, interleave by sky position, estimate gains on 83 and evaluate the correction on 82. Bootstrap the training set 1,000 times.
3. Apply the same measurement to 889 well-exposed grid locations spaced 0.55 arcsec apart. Rank them by 2015 sky, scatter and aperture flux. The first 200 are the matched sample. Also test 294 positions of stars selected by 2013 brightness. Selection on the low season and real variability in the field limit interpretation of tail counts.
4. Inject a fading component (270 nJy to zero) plus two neighbours (100 and 125 nJy) on each matched background. Compare no return, a 120 nJy return at each position in turn, and a constant central source. Add Poisson noise and positional jitter. Alternate profile stars by brightness, train on one half and inject with the other, then reverse. Each direction uses two noise draws per background. Compare against that direction's measured amplitude. The two directions reuse the same backgrounds.
5. `sigma_scale` combines the larger no-return sample SD and the gain bootstrap SD in quadrature. `relative_to_null` subtracts the larger null median first. This describes a specified three-source fit. It excludes alternative sky choices, catalogue selection and physical source confusion. It is not a Gaussian discovery significance. In particular, the injections recover about 107 nJy for a 120 nJy central input and can yield a negative change for a constant, bright central input.
6. `sensitivity` starts with scene, profile group (0 uses all stars), radius and sky polynomial degree. Eight fluxes and four changes follow. The primary geometry is `webb`. Alternative positions and the additional western component are exploratory. `positions.shifted` moves one source at a time. The model selection and these checks followed inspection of the field.

### Did matching on a faint year matter?

The original controls were chosen before adding the simulated neighbours. I repeated the no-return simulation over all 889 locations with one noise draw per position per profile split (seeds 17251 and 17252), holding the injected pixels fixed across nine fits. In each split I measured B with the same profile and background model used on the simulations. I used no late flux to choose the 200 closest matches.

The `selection.json` groups are the full grid, the original 200, sky and scatter alone, those two plus the 2015 aperture **after** injection, and finally those three plus the mean 2013 and single 2015 central amplitudes. All fits use the matches chosen with the 0.22 arcsec plane. The last two match terms have scales 50 and 30 nJy. The matched apertures after injection still have medians near 70 nJy versus B's 41 nJy. This does not recreate visual selection exactly.

For the post-injection aperture matches, the nominal rises in the two profile splits were 88.7 and 97.0 nJy. The no-return SDs were 27.0 and 26.2 nJy with no exceedances. With a quadratic background and 0.18 arcsec radius, the rises fell to 49.2 and 61.9 nJy and 10 and 11 trials matched or exceeded them. Adding the two early central flux terms gave 7 and 9 exceedances in that smaller fit. This is a sensitivity check on the same data. `scaled` uses the sample SD alone. Neither this diagnostic nor the nominal ratio has a calibrated probability interpretation.

### Position, detector and reference checks

* Resample only for the displayed images and location test. Match each difference by convolving the first image with the other image's stellar profile and vice versa. Fit the strongest positive peak within about 0.2 arcsec of B, free of the three fixed positions. The artificial-source position test uses 200 backgrounds per split and the same low-state frame for both differences. The 32 mas separation is compatible with the central-source simulations. A closer unrelated component remains possible.
* `detector.data` includes each original CCD exposure, including failures of the core quality cut. Align the simplified SIP coordinates to local reference stars. Pool profile samples on the same chip within each ACS visit and across the WFC3 visits. Ignore flagged pixels and clip strong positive outliers. Accept an exposure only if all pixel centres within 0.08 arcsec of B survive masking, over 85% of fitted pixels remain, at least eight visit standards are available, and the gain lies between 0.5 and 1.8. A median held-out registration error above 25 mas stops the check. The CCDs test processing of the same visits. They add no epochs.
* After seeing the negative feature north of B, repeat the fit with a fourth free amplitude there, then exclude pixels above +0.10 or +0.15 arcsec instead. The northern feature has flagged pixels in one 2015 exposure. Do not classify it as a source. `stress.reference.mixed` swaps the two 2015 exposures between the two differences. Each single-CCD matching kernel uses only four or five stars. Treat it as a sensitivity check.
* `control` lists signed 0.08, 0.12 and 0.16 arcsec aperture measurements at HSC 85058936. They recover its known decline. The 2015 registration there is less precise, so use this only as a positive control.

The figure uses identical display stretches within the first row and within the pair of signed differences. The Webb panel has a separate stretch. Two October 23 measurements are separate visits. Dates are in UTC.

Analysis code and text were prepared with OpenAI Codex. The reported reductions were run on Cowboy's hosted Python environment.
