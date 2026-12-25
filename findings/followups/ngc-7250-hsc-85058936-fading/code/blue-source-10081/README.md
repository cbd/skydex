# A fixed-position measurement of field source 10081

[Tharindu Jayasinghe](https://skydex.org/ngc-7250-hsc-85058936-fading#followup-field-census-control) identified this blue variable in a comparison field for [Craig Vander Galien's HSC 85058936](https://skydex.org/ngc-7250-hsc-85058936-fading). The position in this folder is **334.572660°, +40.563863°**. The object was selected for fading before these measurements. It is neither the HSC target nor the nearby comparison source called B. The letter `B` in the cache filenames is a historical rectangle label. All measurements here use the 10081 coordinate system.

## Run the analysis

Use Python 3.12 with the versions in `requirements.txt`. From this directory, the following commands build the tables from public data and then check the cache by repeating the analysis without network access.

```sh
python3 -m pip install -r requirements.txt
python3 run.py
python3 run.py --offline --output replay
```

The first command that runs the analysis requests two small public Skydex tables and the recorded byte ranges of the 52 Hubble and Webb products in `archive.json`. The manifest covers 24 mosaics and 28 individual exposures. With an empty cache the two tables and the image ranges add up to 378 requests and 700,449,444 response bytes. Allow at least 1 GB for transfers and 150 MB for files. The script retains headers and cropped rectangles in `ngc7250-cache`. Set `SKYDEX_DATA` to change that directory. The default output directory is `ngc7250-10081-results`. Run with assertions enabled. No archive login is needed. Requests are serial. A redirect, a changed version, an incorrect range or a hash mismatch stops the run. The cache can be reused across stages. An incomplete cache fails in offline mode.

The complete analysis can be split into six stages with `python3 run.py --stage NAME`. In each case the inputs include the original reference image and the two field tables. Individual stages can use separate caches if space is tight.

| Stage | Question | Results |
| --- | --- | --- |
| `red` | How can the late aperture and compact fit differ? | `visits.csv`, `field.csv`, `injections.csv`, `blue.png` |
| `detectors` | Does the signal repeat before Hubble combines the exposures? | `detectors.csv` |
| `colors` | Do the shorter-wavelength visits also fade? | `colors.csv` |
| `visible` | Is the added 2015 point present in both contributing detectors? | `visible.csv` |
| `infrared` | Is there a convincing counterpart at the early position? | `infrared.csv` |
| `cadence` | Can an offset at a change in camera angle explain the 2013 decline? | `cadence.csv` |

Each stage also writes a detailed JSON report. Numerical arrays in the output `.npz` files give the individual trials, positions and intermediate measurements. The attachments contain only code, checksums, derived tables and a display image. Compare the CSVs with a numerical tolerance appropriate to the six decimal places printed. Different linear algebra libraries or different choices among nearly tied stars may shift values slightly. Extra digits permit cross-checking and do not represent measurement precision.

## Data and reference frame

* The first three F814W images are 2013 WFC3/UVIS observations from HST programme 12880, the fourth is from programme 14149 in 2015, and the last four are ACS/WFC observations from programme 17079 in 2023. The F555W visits are from 12880 and 14149. The 11 F350LP visits are from 12880. The two NIRCam mosaics are from JWST programme 1995. These are public NASA/ESA Hubble and NASA/ESA/CSA Webb observations obtained through MAST at STScI and the STScI public archive on AWS. The two CSV inputs are the [inspected list](https://github.com/macrogrants/skydex/blob/main/findings/followups/ngc-7250-hsc-85058936-fading/code/field-census-control/inspected.csv) and [light curves](https://github.com/macrogrants/skydex/blob/main/findings/followups/ngc-7250-hsc-85058936-fading/code/field-census-control/lightcurves.csv) from Jayasinghe's follow-up.
* The Hubble visit mosaics here are direct `drc` products. Jayasinghe's census used Hubble Advanced Products. The two reductions share photons. The bounds in each `boxes` or `box` entry are zero-based x and y limits, with the upper limits excluded. The transfer checks cover intervening bytes along the full detector rows and the retained rectangles. Hubble fluxes use the header PHOTFLAM and PHOTPLAM, with individual FLC exposures divided by exposure time. Webb fluxes use the pixel solid angle.
* Start in the tangent plane of 10081 on the 5 October 2013 F814W mosaic. Reject matches inside 0.9″ and hold out every fourth match. Require seven matches, at least two held out and median held-out residual under 50 mas on the mosaics. The first row has no external registration error. Use the three early images to locate the peak with 8 and 1 mas steps. Its offset (+16, −6) mas east and north is fixed in the remaining measurements. The position check can be repeated by inspecting `optical.positions` in `red.json`. No later image sets the measurement position.
* The profile fits are local contrasts on an empirical aperture scale in nJy. A nonzero fit need not come from one object. No encircled-energy correction, extinction correction, source classification or distance estimate is used. Fluxes can be negative.

## How to interpret the F814W measurements

Fit one locally measured stellar profile plus a plane in a 0.22″ radius. The profile uses stars outside 1″, a grid sampled six times more finely than the pixels and a fixed 0.12″ normalization. Repeat with three radii (0.16″, 0.22″, 0.28″) and a constant, plane and quadratic. Changing the background changes how structure is assigned to the source. The model range is a sensitivity check. In the figure, image cutouts use a common 0.016″ display grid. Fitting uses the original image samples. The calibration of 2023 ACS to early WFC3 is empirical and depends on the colour and crowding of the field stars.

`visits.csv` gives the measured light in the signed 0.12″ aperture with a three-pass clipped median sky from 0.35″ to 0.60″. Separately sum the fitted point component, the fitted plane minus that median, and the residuals over the same fractional pixels. Their sum must recover the signed aperture, even if the source is extended. The profile amplitude and the amount of that profile actually inside the sampled disk differ slightly. The alternative sky rings are 0.15″–0.25″, 0.24″–0.34″ and 0.61″–1.00″. The masked trial excludes pixels within 0.115″ of detected neighbours. Varying the sky demonstrates sensitivity to the local field. It cannot choose the correct background by itself.

In `field.csv` row 0 is the early centre and 879 other sites form a 0.55″ grid with good coverage. The `sky_sample` flag selects the nearest 200 by robust-scaled annular level, log scatter and inner-to-outer background difference. Only pixels at least 0.24″ away enter these features. A secondary selection also uses the aperture. The sites sample a real field, including stars and structure. They are not independent noise draws. The published source was selected using its light curve, so the field ranks do not give discovery probabilities.

`injections.csv` contains two swaps of disjoint sets of profile stars. At each of the 200 sites, add 0, 85 or 170 nJy with source Poisson noise and 6 mas per-axis jitter common to all four visits plus 6 mas per visit. The gated count uses the 95th percentile of the unmodified sky sample for that estimator and split. At 170 nJy the fitted increment has a median close to 166 nJy, while only about one third exceed the field threshold. A reliable incremental response does not make the source identification secure.

The late position search covers ±80 mas on a 5 mas grid with a separate background in each visit. The two halves use disjoint visits. The 273 comparison stars require a match on every date and an interior optimum. They measure registration and profile repeatability. Of 200 surrounding-light controls, 163 peak at the search boundary, so positional coincidences in this group cannot give a trustworthy chance-alignment probability.

## Other checks

* `detectors.csv` lists all 26 F814W FLC exposures. WCS and header distortion locate the correct CCD, then local stellar matches refine the registration. Use zero data-quality flags, positive error and finite pixels. Remove positive outliers above six times the larger of the supplied error and the local noise. Require an entirely usable 0.08″ core and at least 75% of fitting pixels. Reject flagged rows for the primary means. The formal propagated errors omit the uncertainty in the sky, profiles, calibration and crowding. The late scatter measures repeatability with the same underlying sky.
* `colors.csv` pairs each F555W date with the nearest F814W visit. The first two pairs are a week apart and the 2015 pair is simultaneous at the date level. The red and visible calibrations use different reference-star sets. In particular the three red rows here are renormalized for the colour check and can differ slightly from `visits.csv`. No transformation to a standard colour system is implied.
* `visible.csv` uses the two contributing 2015 F555W frames and compares their profiles to the mosaic at the same position. Both have one flagged pixel partly inside the aperture. Their partial sums omit that area. There is no imputation or correction by the surviving fraction.
* `infrared.csv` uses empirical radial profiles specific to F115W and F444W. The longer-wavelength image is registered both to F814W and through F115W. Its profile is normalized at 0.16″, compared with 0.12″ for the shorter band. `grid_high` counts positions at least as bright among 200 matched by median sky and scatter. The registration paths share data. A negative estimate does not exclude a faint counterpart.
* `cadence.csv` records the camera position angle, start time, scale factor, fitted and aperture fluxes and published F350LP values. Separate consecutive visits when the position angle changes by more than five degrees across the circular scale. Include both an angle-dependent intercept and a common slope. Also fit separate slopes and compare out-of-sample errors after omitting each visit. Use the other half of the comparison stars for their calibration. Select on coverage and brightness before measuring slopes. Within 193 stars, select 50 comparisons by median brightness and local sky features. Compute fractional slopes only for median fitted light above 100 nJy. The angle-corrected slopes span −3.27 to −2.29 nJy per day over the nine profile and sky settings. The resulting slopes describe these dates only.
