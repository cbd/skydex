# A saturated column in NGC 7250

This audit concerns row 34989 in the **late-selected** list of [Tharindu Jayasinghe's census](https://skydex.org/ngc-7250-hsc-85058936-fading#followup-field-census-control). The table reports a single high value in 2015. The census does not claim this row as a transient. [Craig Vander Galien's HSC 85058936](https://skydex.org/ngc-7250-hsc-85058936-fading) and Jayasinghe's comparison star B are separate objects.

## Reproduce the measurement

Use the Python 3.12 dependencies in `requirements.txt`. The command in the follow-up runs `run.py` in this folder. It reads the [public source table](https://raw.githubusercontent.com/macrogrants/skydex/main/findings/followups/ngc-7250-hsc-85058936-fading/code/field-census-control/sources.csv), then reads the seven headers and both pairs of SCI and DQ arrays of two public WFC3/UVIS files. The images are the calibrated, charge-transfer-corrected FLC exposures of 11 October 2015 from HST programme 14149. Each exposure is 390 seconds in F814W.

* [icuq03ksq](https://stpubdata.s3.amazonaws.com/hst/public/icuq/icuq03ksq/icuq03ksq_flc.fits)
* [icuq03kvq](https://stpubdata.s3.amazonaws.com/hst/public/icuq/icuq03kvq/icuq03kvq_flc.fits)

The image reads total 201,800,064 bytes across 46 sequential HTTP ranges. Every range must return 206 and match the requested interval, total file size and ETag. Every header set and plane must match a recorded SHA-256. The exact catalogue SHA-256 is pinned too. Stop and review the version if a file changes. There is no automatic retry or redirect. No archive login is needed.

The default output folder is `recreated` beside the script. `--out DIR` changes it. `--census FILE` uses a saved copy of the public table, subject to the same checksum. This option was used for the measurements here. Large arrays are processed in memory one chip at a time. The figure uses only the measured detector values. No registration files, manual sky offsets or star lists from another measurement are needed.

* `results.json` contains the input positions, column profiles summarized by run length, aperture experiments and all displaced counts. P is entry 34989, B is comparison star B and H is HSC 85058936. The latter uses the parent coordinates, about 0.003″ from the rounded coordinates in early row 949.
* `positions.csv` contains all 1,289 catalogue rows and the distance to the nearest saturated pixel in each exposure. A blank means the detector margin test failed. A value of >240 means no such pixel within 240 milliarcseconds (mas). The two selection lists may include the same sky object. The pair of list and ID identifies a row.
* `columns.csv` has one line per detector row for each exposure. It gives the electron value, the original bit mask and the sum of the 16 adjacent columns, eight on each side. Both columns are on chip 2. All detector indices are zero based.
* `columns.png` shows the two detector strips, the apertures and the run lengths. The left panels average 2 × 2 pixels and mark a bin orange if any pixel is saturated. The insets use the native samples. The brightness stretch is asinh(max(0, electrons)/25), capped at 90,000 electrons. The stretch and binning never enter the numerical sums.
* `transfers.json` records download times, statuses and byte digests for a new run. Times will differ.

## Screen the supplied table without an archive download

The optional `screen.py` needs only Python 3.12 and the supplied `positions.csv`. In this directory, run the two checks below. They use the measured distances in the table. Only the full calculation above measures the distances from the exposures.

```sh
python3 screen.py < positions.csv > flags.csv
python3 screen.py --rule centre < positions.csv > centres.csv
```

Join on **both** `selection` and `id`. The default 120 mas edge check labels late 34989 as `both`. The other 1,154 measured rows have `no_overlap`. The 134 rows marked `no_coverage` failed the detector margin test in at least one exposure. Keep them separate. The centre check misses the affected row. With `--radius 200`, one-sided overlaps have labels `ks_only` or `kv_only` for the first or second exposure. A row without an overlap may still be affected by unflagged charge or another problem. Apply the flag only to the October 2015 F814W value.

## Why use the original pixels?

A combined image can have nonzero weight at a position crossed by a saturated column. Joshua Wolk discusses the bright star's diffraction spikes in [his audit](https://skydex.org/ngc-7250-hsc-85058936-fading#followup-multiband-hst-and-archive-audit). James Guillochon describes an LBT bleed trail at HSC 85058936 in [a separate study](https://skydex.org/ngc-7250-hsc-85058936-fading#followup-timing-lbt-and-pulsation-test). Here the evidence is the continuity of flagged charge along a **detector column** in the two HST exposures at another position.

The [WFC3 Data Handbook](https://hst-docs.stsci.edu/wfc3dhb/chapter-2-wfc3-data-structure/2-2-wfc3-file-structure) defines bit 256 as saturation. A value of 4352 also includes bit 4096, the AstroDrizzle cosmic-ray flag. That label alone does not identify a cosmic ray. See also the [UVIS calibration discussion](https://hst-docs.stsci.edu/wfc3dhb/chapter-3-wfc3-data-calibration/3-2-uvis-data-calibration-steps). An aperture that takes in a small fraction of a long trail does not collect all the redistributed charge.

## Calculation and scope

The first step was an exploratory search in the public table for a large excursion between broadly similar endpoints. We chose this entry after seeing its extreme value. It has two early and four late visits. It would fail a requirement for all three early visits. These are checks of a selected measurement, with no estimate of a population rate.

1. Use the rounded catalogue position and the header SIP sky transformation. The auxiliary distortion maps and a new registration to field stars are omitted. Require nine pixels of detector margin for the field screen and 23 for aperture measurements. Project each saturated pixel's centre and four corners. For each sky position look within its 16-pixel tile and the eight adjacent tiles. Consider centres through 270 mas to retain full coverage of the 200 mas edge test. Measure distances to the centre and to the projected quadrilateral in the local tangent plane. The second test detects a pixel partly inside the circle. A locally straight pixel edge is an approximation.
2. At each location, sum signed electron values using a 32 × 32 subgrid per pixel projected through SIP. Subtract the median of unflagged pixel centres in the 0.35–0.60″ annulus after up to five 3σ clipping passes. Keep **all** pixels in the diagnostic aperture. Record fractions separately for bit 256 and the column containing the largest contribution. The sum of unflagged contributions excludes all nonzero DQ values without filling missing area. No aperture correction or stellar luminosity is inferred. Single-exposure electron sums cannot be compared numerically with the census's calibrated nJy values.
3. Repeat at radii 0.08″ and 0.16″. At 0.12″ move the centre by 5, 10, 20 and 40 mas in eight directions, holding the original sky fixed. These perturbations illustrate sensitivity to registration. They do not describe an error distribution. For instance, in the first exposure, a 20 mas shift gives signed sums from 314 to 183,395 electrons. At 0.08″ the two nominal sums fall to 177 and 159 electrons.
4. Starting at the nearest saturated pixel in the aperture neighbourhood, follow the column in both directions until the flag ends or the detector edge is reached. Independently trace the contiguous run above 10,000 electrons. Within this second interval, find the row with the largest adjacent-column sum. Compute its approximate sky location from a weighted centroid in the 11 rows around it. Exclude the central column, clip weights to 0–50,000 electrons and use the same 16 neighbouring columns. The wide saturated core limits the accuracy of this location.
5. For the field check, use *both* exposures at each of the catalogue positions. Keep coverage failures explicit. Translate the coordinates by 1.20″ at eight position angles from east towards north in 45° steps, using the same displacement for both exposures. At the 120 mas cell-overlap threshold the eight control counts are all zero, with 1,145 to 1,157 eligible rows. At 160 mas the centre-only control counts are 0, 2, 0, 0, 0, 0, 0 and 1. These related trials include the same field structure and can overlap. They show no basis for claiming a field-wide excess.

## Gaia check

The brightest of 13 Gaia DR3 sources returned by this query has source ID 1957256114785063936, position (334.5829851168341°, +40.54915548032255°) at 2016.0 and G=10.602224. East and north proper motions are +15.54699631 and −8.51295270 mas per year. These public values are recorded in the script. The [ESA Gaia Archive](https://gea.esac.esa.int/archive/) query used the following ADQL on 25 December 2026.

```sql
SELECT TOP 100 source_id, ra, dec, pmra, pmdec, phot_g_mean_mag
FROM gaiadr3.gaia_source
WHERE phot_g_mean_mag < 18 AND
  1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',334.583555,40.546721,0.025))
ORDER BY phot_g_mean_mag
```

The script reports separations both at 2016.0 and after linear proper-motion propagation to each exposure. It neglects parallax and higher-order motion. Agreement within about one detector pixel is a check on the interpretation. The core is too saturated for precision astrometry. A separate VizieR request failed and supplies no evidence for or against any identification.

The original 2015 table value was measured on a registered Hubble Advanced Product. This analysis diagnoses contamination in its two input exposures. It does not reconstruct the original aperture placement or remove the contamination. The two exposures form one visit, and the underlying star could still have varied.
