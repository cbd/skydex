---
parent: ngc-7250-hsc-85058936-fading
id: saturated-column
title: "A saturated detector column explains the high 2015 measurement of census entry 34989"
kind: follow-up
author: "Charles DePue (@cbd)"
date: 2026-12-25
summary: "In the NGC 7250 field census, the 2015 F814W aperture for entry 34989 grazes a trail of saturated pixels. In each exposure a single detector column supplies over 99% of the sky-subtracted signal. A check using pixel centres alone misses both overlaps."
evidence:
  - label: "Position checked"
    value: "Late-selected row 34989 at 334.580898°, +40.555170°. It is separate from HSC 85058936 and comparison star B."
  - label: "Trail length on chip 2"
    value: "994 and 982 consecutive saturation flags, extending to the detector edge in both exposures."
  - label: "Nearest saturated pixel"
    value: "Centres at 128.4 and 123.3 mas. Edges at 108.2 and 98.5 mas, inside the 120 mas aperture."
  - label: "Field check"
    value: "Only this entry overlaps a saturated pixel in both exposures among 1,155 rows with coverage. The two lists can contain the same stars."
images:
  figure: findings/followups/ngc-7250-hsc-85058936-fading/assets/saturated-column/columns.png
  figure_caption: "WFC3/UVIS chip 2, with saturation bit 256 in orange. Each green ellipse marks the 0.12″ aperture. Both exposures belong to one visit."
reproduce:
  command: "python3 findings/followups/ngc-7250-hsc-85058936-fading/code/saturated-column/run.py"
  data_inputs: "Tharindu Jayasinghe's public sources.csv, HST programme 14149 exposures icuq03ksq and icuq03kvq, and Gaia DR3 1957256114785063936. The README gives URLs and the catalogue query."
  files:
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/saturated-column/README.md
      label: "Method, caveats and Gaia query"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/saturated-column/run.py
      label: "Reproduce the tables and figure"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/saturated-column/screen.py
      label: "Flag the supplied position table without downloading the images"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/saturated-column/trail_input.py
      label: "Read the public table and the two Hubble exposures"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/saturated-column/trail_phot.py
      label: "Measure fractional pixels, trace columns and check the field"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/saturated-column/trail_plot.py
      label: "Plot the native detector values and flags"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/saturated-column/requirements.txt
      label: "Python 3.12 dependencies"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/saturated-column/planes.json
      label: "Checksums of all eight image and quality arrays"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/saturated-column/results.json
      label: "Aperture tests, control counts and column lengths"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/saturated-column/positions.csv
      label: "Coverage and distances for every census row"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/saturated-column/columns.csv
      label: "Electron counts and flags for each detector row"
---

## Why check this row?

[Tharindu Jayasinghe's field census](https://skydex.org/ngc-7250-hsc-85058936-fading#followup-field-census-control) lists 322, 22,705 and 247 nJy in 2013, 2015 and 2023 for late-selected entry 34989. I checked the 2015 measurement because it was so much higher than the other two. The census makes no transient claim for this row. This result leaves [Craig Vander Galien's HSC 85058936](https://skydex.org/ngc-7250-hsc-85058936-fading) and the endpoint comparison unchanged.

## Where is the light?

I used the SIP transformation in each image header to project the published coordinates onto the two calibrated Hubble F814W exposures from 11 October 2015. I summed fractional pixels inside a 0.12″ radius and estimated the sky from a clipped annulus at 0.35–0.60″. One detector column accounts for **99.3% and 99.4%** of the signed electron sums in the two exposures. Pixels carrying the [saturation flag](https://hst-docs.stsci.edu/wfc3dhb/chapter-2-wfc3-data-structure/2-2-wfc3-file-structure) alone account for 99.3% and 77.4%, so removing flagged pixels still leaves part of the trail in the second exposure.

In each exposure, that column runs through a broad saturated core 22.4″ from the aperture. The brightest neighbouring rows place the core within 0.041″ of [Gaia DR3](https://gea.esac.esa.int/archive/) 1957256114785063936 (G = 10.60), consistent with the bright star discussed by [Joshua Wolk](https://skydex.org/ngc-7250-hsc-85058936-fading#followup-multiband-hst-and-archive-audit).

## A practical check

Of 1,289 census rows, 1,155 lie clear of the detector edges in both exposures. Within 0.12″, a check using saturated **pixel centres** flags none of them, whereas testing the entire pixel footprint flags entry 34989 in both exposures. Eight shifts of 1.20″ yield zero joint overlaps at that radius. These trials share the same images and do not estimate a false-positive rate.

The sums are sensitive to both aperture size and position. Reducing the radius from 0.12″ to 0.08″ at the original centre drops the signed sums from 43,966 and 39,009 electrons to 177 and 159 electrons. Because the original census used a registered mosaic, this detector check cannot recover the true 2015 flux. I would exclude that single 2015 value when searching the table for short-lived peaks.

To repeat the check, run `screen.py` on `positions.csv`. Match rows by both selection list and ID. Keep the 134 rows with insufficient detector coverage separate.

*OpenAI Codex assisted with the analysis and writing. Gemini Neon reviewed the copy.*

*This report was generated using [Cowboy Cloud](https://cowboy.inc).*
